#!/usr/bin/env python3
"""Reproduce the 26-position CKB0801 solution and historical subset tests.

Read nine ADES 2022 files, fit a topocentric Sun + eight-planet orbit,
evaluate omitted data, and write results_ckb0801_orbit.json.
"""
from __future__ import annotations

import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np
from astropy.coordinates import SkyCoord
from astropy.time import Time
from astropy.utils import iers

# Use the packaged Earth orientation table. The planning dates require
# a recent astropy-iers-data release. Historical fits use observed values.
iers.conf.auto_download = False
iers.conf.auto_max_age = None

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from orbit_de440_8planet import (
    DE440EphemerisTable,
    fit_8planet_de440,
    obs_bary_pos_de440,
    predict_obs_8planet,
    state_to_kepler,
)


def parse_ades_psv(path: Path) -> list[dict]:
    obs = []
    cols = None
    for raw in path.read_text(encoding="utf-8-sig").splitlines():
        line = raw.strip()
        if not line or line.startswith(("#", "!")):
            continue
        if cols is None:
            cols = [c.strip() for c in line.split("|")]
            continue
        vals = [v.strip() for v in line.split("|")]
        row = dict(zip(cols, vals))
        t = Time(row["obsTime"], format="isot", scale="utc")
        obs.append({
            "trkSub": row["trkSub"],
            "obs_code": row["stn"],
            "obsTime": row["obsTime"],
            "night": row["obsTime"][:10],
            "jd_utc": float(t.jd),
            "jd_tdb": float(t.tdb.jd),
            "ra_deg": float(row["ra"]),
            "dec_deg": float(row["dec"]),
            "rms_ra": float(row["rmsRA"]),
            "rms_dec": float(row["rmsDec"]),
            "source_file": path.name,
        })
    return obs


def element_sigmas(fit: dict) -> dict:
    rb0, vb0, t0 = fit["rb0"], fit["vb0"], fit["epoch_jd_tdb"]
    cov = fit["cov_cartesian_unscaled"]
    y0 = np.concatenate([rb0, vb0])
    steps = np.array([1e-5, 1e-5, 1e-5, 1e-8, 1e-8, 1e-8])
    out = {}
    for frame in ("barycentric", "heliocentric"):
        keys = ("a", "e", "q", "Q", "i", "Om", "om", "M", "P_yr", "r_au")
        jac = {k: np.zeros(6) for k in keys}
        for j in range(6):
            dy = np.zeros(6)
            dy[j] = steps[j]
            ep = state_to_kepler((y0 + dy)[:3], (y0 + dy)[3:], t0)[frame]
            em = state_to_kepler((y0 - dy)[:3], (y0 - dy)[3:], t0)[frame]
            for k in keys:
                diff = ep[k] - em[k]
                if k in ("Om", "om", "M"):
                    diff = (diff + 180.0) % 360.0 - 180.0
                jac[k][j] = diff / (2.0 * steps[j])
        out[frame] = {k: float(math.sqrt(max(0.0, float(jac[k] @ cov @ jac[k])))) for k in keys}
    return out


def predict_with_ellipse(fit: dict, utc_iso: str, site: str, ephem: DE440EphemerisTable) -> dict:
    t = Time(utc_iso, format="isot", scale="utc")
    jd_utc, jd_tdb = float(t.jd), float(t.tdb.jd)
    ob = np.array([obs_bary_pos_de440(jd_utc, site)], dtype=np.float64)
    rb0, vb0, t0 = fit["rb0"], fit["vb0"], fit["epoch_jd_tdb"]
    rp, dp, dist = predict_obs_8planet(rb0, vb0, t0, np.array([jd_tdb]), ob, ephem)
    ra0, dec0, delta_au = float(rp[0]), float(dp[0]), float(dist[0])

    # Instantaneous rate of motion ("/hr) via +/- 15 min
    t_m = Time(jd_utc - 15.0 / 1440.0, format="jd", scale="utc")
    t_p = Time(jd_utc + 15.0 / 1440.0, format="jd", scale="utc")
    ob2 = np.array([obs_bary_pos_de440(float(t_m.jd), site), obs_bary_pos_de440(float(t_p.jd), site)])
    rp2, dp2, _ = predict_obs_8planet(rb0, vb0, t0, np.array([float(t_m.tdb.jd), float(t_p.tdb.jd)]), ob2, ephem)
    dra_hr = ((float(rp2[1]) - float(rp2[0]) + 180.0) % 360.0 - 180.0) * math.cos(math.radians(dec0)) * 3600.0 / 0.5
    ddec_hr = (float(dp2[1]) - float(dp2[0])) * 3600.0 / 0.5
    rate_as_hr = math.hypot(dra_hr, ddec_hr)
    motion_pa = math.degrees(math.atan2(dra_hr, ddec_hr)) % 360.0

    y0 = np.concatenate([rb0, vb0])
    steps = np.array([1e-5, 1e-5, 1e-5, 1e-8, 1e-8, 1e-8])
    J = np.zeros((2, 6), dtype=np.float64)
    for k in range(6):
        dy = np.zeros(6)
        dy[k] = steps[k]
        r_p, d_p, _ = predict_obs_8planet((y0 + dy)[:3], (y0 + dy)[3:], t0, np.array([jd_tdb]), ob, ephem)
        r_m, d_m, _ = predict_obs_8planet((y0 - dy)[:3], (y0 - dy)[3:], t0, np.array([jd_tdb]), ob, ephem)
        dra = ((float(r_p[0]) - float(r_m[0]) + 180.0) % 360.0 - 180.0) * math.cos(math.radians(dec0)) * 3600.0
        ddec = (float(d_p[0]) - float(d_m[0])) * 3600.0
        J[0, k] = dra / (2.0 * steps[k])
        J[1, k] = ddec / (2.0 * steps[k])

    C = J @ fit["cov_cartesian_unscaled"] @ J.T
    evals, evecs = np.linalg.eigh(C)
    idx = np.argsort(evals)[::-1]
    maj = float(math.sqrt(max(0.0, float(evals[idx[0]]))))
    min_ = float(math.sqrt(max(0.0, float(evals[idx[1]]))))
    v = evecs[:, idx[0]]
    pa_deg = float(math.degrees(math.atan2(v[0], v[1])) % 180.0)
    return {
        "utc": utc_iso,
        "site": site,
        "ra_deg": ra0,
        "dec_deg": dec0,
        "delta_au": delta_au,
        "rate_as_hr": round(rate_as_hr, 3),
        "motion_pa_deg": round(motion_pa, 1),
        "sigma_maj_arcsec": maj,
        "sigma_min_arcsec": min_,
        "pa_deg": pa_deg,
    }


def eval_withheld(fit: dict, withheld: list[dict], ephem: DE440EphemerisTable) -> dict:
    """The historical along_track and perp keys refer to the prediction ellipse
    axes, not the instantaneous direction of motion. The denominator for each
    ratio is the formal prediction error alone, excluding measurement noise.
    """
    jds_tdb = np.array([o["jd_tdb"] for o in withheld], dtype=np.float64)
    ob = np.array([obs_bary_pos_de440(o["jd_utc"], o["obs_code"]) for o in withheld], dtype=np.float64)
    rp, dp, _ = predict_obs_8planet(fit["rb0"], fit["vb0"], fit["epoch_jd_tdb"], jds_tdb, ob, ephem)
    seps, des, dns = [], [], []
    for k, o in enumerate(withheld):
        de = ((o["ra_deg"] - float(rp[k]) + 180.0) % 360.0 - 180.0) * math.cos(math.radians(o["dec_deg"])) * 3600.0
        dn = (o["dec_deg"] - float(dp[k])) * 3600.0
        des.append(de)
        dns.append(dn)
        seps.append(math.hypot(de, dn))
    mid_idx = len(withheld) // 2
    mid_obs = withheld[mid_idx]
    ell = predict_with_ellipse(fit, mid_obs["obsTime"], mid_obs["obs_code"], ephem)
    pa = math.radians(ell["pa_deg"])
    up = np.array([math.sin(pa), math.cos(pa)])
    uq = np.array([-up[1], up[0]])
    de_m, dn_m = float(np.mean(des)), float(np.mean(dns))
    along_as = float(de_m * up[0] + dn_m * up[1])
    perp_as = float(de_m * uq[0] + dn_m * uq[1])

    out = {
        "n_withheld": len(withheld),
        "utc": [o["obsTime"] for o in withheld],
        "separations_arcsec": seps,
        "rms_arcsec": float(math.sqrt(np.mean(np.square(seps)))),
        "max_arcsec": float(np.max(seps)),
        "mean_dE_arcsec": de_m,
        "mean_dN_arcsec": dn_m,
        "along_track_arcsec": along_as,
        "along_track_sigma": float(along_as / ell["sigma_maj_arcsec"]) if ell["sigma_maj_arcsec"] > 0 else 0.0,
        "perp_arcsec": perp_as,
        "perp_sigma": float(perp_as / ell["sigma_min_arcsec"]) if ell["sigma_min_arcsec"] > 0 else 0.0,
        "formal_1sigma_maj_arcsec": ell["sigma_maj_arcsec"],
        "formal_1sigma_min_arcsec": ell["sigma_min_arcsec"],
        "ellipse_pa_deg": ell["pa_deg"],
        "pred_ra_deg": [float(x) for x in rp],
        "pred_dec_deg": [float(x) for x in dp],
        "omc_ra_arcsec": [round(float(x), 4) for x in des],
        "omc_dec_arcsec": [round(float(x), 4) for x in dns],
    }
    if len(withheld) == 1:
        # Project the prediction ellipse back into E,N and add the
        # measurement variances, assumed diagonal in these same axes.
        C = np.outer(up, up) * ell["sigma_maj_arcsec"]**2 + np.outer(uq, uq) * ell["sigma_min_arcsec"]**2
        C += np.diag([mid_obs["rms_ra"]**2, mid_obs["rms_dec"]**2])
        r = np.array([de_m, dn_m])
        out["combined_covariance_en_arcsec2"] = C.tolist()
        out["mahalanobis_distance_2d"] = float(np.sqrt(r @ np.linalg.solve(C, r)))
    if len(withheld) >= 2:
        # Great-circle spans matter over the 17 days between the 2021 nights.
        xy = SkyCoord([o["ra_deg"] for o in withheld], [o["dec_deg"] for o in withheld], unit="deg")
        pq = SkyCoord(rp, dp, unit="deg")
        out["measured_span_motion_arcsec"] = float(xy[0].separation(xy[-1]).arcsec)
        out["predicted_span_motion_arcsec"] = float(pq[0].separation(pq[-1]).arcsec)
        out["span_minutes"] = float((withheld[-1]["jd_utc"] - withheld[0]["jd_utc"]) * 1440.0)
    return out


def summarize_fit(name: str, fit: dict, obs: list[dict]) -> dict:
    rms_2d = float(math.sqrt(np.mean(fit["omc_ra_as"] ** 2 + fit["omc_dec_as"] ** 2)))
    max_2d = float(np.max(np.hypot(fit["omc_ra_as"], fit["omc_dec_as"])))
    sigs = element_sigmas(fit)
    return {
        "name": name,
        "n_obs": len(obs),
        "n_nights": len({o["night"] for o in obs}),
        "span_days": float(max(o["jd_utc"] for o in obs) - min(o["jd_utc"] for o in obs)),
        "epoch_jd_tdb": fit["epoch_jd_tdb"],
        "chi2": fit["chi2"],
        "dof": fit["dof"],
        "red_chi2": fit["red_chi2"],
        "rms_2d_arcsec": rms_2d,
        "rms_ra_arcsec": float(math.sqrt(np.mean(fit["omc_ra_as"] ** 2))),
        "rms_dec_arcsec": float(math.sqrt(np.mean(fit["omc_dec_as"] ** 2))),
        "max_2d_arcsec": max_2d,
        "state_vector_ssb_icrf": {
            "epoch_jd_tdb": fit["epoch_jd_tdb"],
            "r_au": [float(x) for x in fit["rb0"]],
            "v_au_day": [float(x) for x in fit["vb0"]],
        },
        "barycentric_elements": fit["elements"]["barycentric"],
        "barycentric_1sigma": sigs["barycentric"],
        "heliocentric_elements": fit["elements"]["heliocentric"],
        "heliocentric_1sigma": sigs["heliocentric"],
    }


def main():
    if iers.IERS_Auto.open()["MJD"][-1].value < Time("2027-03-16").mjd:
        raise RuntimeError("Update astropy-iers-data for the X05 planning dates (see requirements.txt).")
    psv_names = [
        "astrometry_568_08BC04.psv",
        "astrometry_568_09BC09.psv",
        "astrometry_568_10AC11.psv",
        "astrometry_T09_o18227.psv",
        "astrometry_W84_2018B-0122.psv",
        "astrometry_W84_2019B-0323.psv",
        "astrometry_W84_2020A-0399.psv",
        "astrometry_W84_2020B-0241.psv",
        "astrometry_W84_2021A-0149.psv",
    ]
    obs_all = []
    input_hashes = {}
    for name in psv_names:
        p = HERE / name
        input_hashes[name] = hashlib.sha256(p.read_bytes()).hexdigest()
        obs_all.extend(parse_ades_psv(p))
    obs_all.sort(key=lambda o: o["jd_utc"])

    obs_cfht = [o for o in obs_all if o["obs_code"] == "568"]
    obs_sub = [o for o in obs_all if o["obs_code"] == "T09"]
    obs_decam = [o for o in obs_all if o["obs_code"] == "W84"]
    obs_17 = [o for o in obs_all if o["obs_code"] in ("568", "T09")]
    dec = [o for o in obs_decam if o["night"].startswith("2019-12")]
    jan20 = [o for o in obs_decam if o["night"] == "2020-01-04"]
    march = [o for o in obs_decam if o["night"].startswith("2020-03")]
    jan21 = [o for o in obs_decam if o["night"] == "2021-01-21"]
    pair = [o for o in obs_decam if o["night"] == "2021-02-07"]
    assert [len(x) for x in (obs_cfht, obs_sub, dec, jan20, march, jan21, pair)] == [16, 1, 2, 1, 3, 1, 2]
    assert len(obs_all) == len({o["obsTime"] for o in obs_all}) == 26
    assert len({o["night"] for o in obs_all}) == 12
    assert pair[0]["obsTime"] == "2021-02-07T02:39:04.787Z"
    feb = pair[:1]  # 964158, the only 2021 observation in the original 20
    winter21 = jan21 + pair

    print(
        f"Loaded {len(obs_all)} observations "
        f"({len(obs_cfht)} CFHT 568 + {len(obs_sub)} Subaru T09 + {len(obs_decam)} DECam W84) "
        f"across {len(psv_names)} PSV files."
    )
    ephem = DE440EphemerisTable(jd_min=2454600.0, jd_max=2461800.0, step_d=2.0)

    t0_ref = float(np.median([o["jd_tdb"] for o in obs_all if o["night"] == "2009-12-13"]))

    # Primary five-opposition fit. The March 14 uncertainty is already in the PSV.
    fit_primary = fit_8planet_de440(obs_all, ephem, d_init=48.7, vr_init_aud=0.0, t0_tdb_fixed=t0_ref, ref_site="568")
    prim_sum = summarize_fit("five_opp_26_primary", fit_primary, obs_all)

    # Full-fit predicted 2008-11-02 23.2-min displacement
    opp1 = [o for o in obs_all if o["night"] == "2008-11-02"]
    jds_1 = np.array([o["jd_tdb"] for o in opp1])
    ob_1 = np.array([obs_bary_pos_de440(o["jd_utc"], "568") for o in opp1])
    rp1, dp1, _ = predict_obs_8planet(fit_primary["rb0"], fit_primary["vb0"], fit_primary["epoch_jd_tdb"], jds_1, ob_1, ephem)
    cosd1 = math.cos(math.radians(opp1[0]["dec_deg"]))
    full_2008_shift = math.hypot(
        ((float(rp1[-1]) - float(rp1[0]) + 180.0) % 360.0 - 180.0) * cosd1 * 3600.0,
        (float(dp1[-1]) - float(dp1[0])) * 3600.0,
    )
    prim_sum["full_fit_2008_11_02_shift_arcsec"] = float(full_2008_shift)

    # Uniform 0.08" weighting check across all positions
    obs_flat = [{**o, "rms_ra": 0.08, "rms_dec": 0.08} for o in obs_all]
    fit_flat = fit_8planet_de440(obs_flat, ephem, d_init=48.7, vr_init_aud=0.0, t0_tdb_fixed=t0_ref, ref_site="568")
    flat_sum = summarize_fit("five_opp_26_flat_0p08", fit_flat, obs_flat)

    # Historical 17-position three-opposition fit (CFHT + Subaru; also used by check_ps1_stack.py)
    fit_17 = fit_8planet_de440(obs_17, ephem, d_init=48.7, vr_init_aud=0.0, t0_tdb_fixed=t0_ref, ref_site="568")
    sum_17 = summarize_fit("three_opp_17_primary", fit_17, obs_17)

    # CFHT-only 16-position fit (evaluated at median CFHT epoch for optimal conditioning)
    t_cfht_med = float(np.median([o["jd_tdb"] for o in obs_cfht]))
    fit_16 = fit_8planet_de440(obs_cfht, ephem, d_init=48.7, vr_init_aud=0.0, t0_tdb_fixed=t_cfht_med, ref_site="568")

    def refit(training):
        return fit_8planet_de440(training, ephem, d_init=48.7, vr_init_aud=0.0, t0_tdb_fixed=t0_ref, ref_site="568")

    train19 = obs_17 + dec
    fit_19 = refit(train19)
    train20 = train19 + feb
    fit_20 = refit(train20)
    train23 = train19 + jan20 + winter21
    fit_23 = refit(train23)
    nominal = [dict(o, rms_ra=0.13, rms_dec=0.13) if o["night"] == "2020-03-14" else o for o in obs_all]
    fit_nominal = refit(nominal)
    withheld_checks = {}

    def test(name, model, training, held):
        assert not {o["obsTime"] for o in training}.intersection(o["obsTime"] for o in held)
        summary = summarize_fit(name, model, training)
        summary["withheld_evaluation"] = eval_withheld(model, held, ephem)
        withheld_checks[name] = summary

    # Keep historical subsets explicit. The January 2020 and March 2020
    # measurements came from a targeted search using the original 20.
    test("historical_19_predict_964158", fit_19, train19, feb)
    test("historical_19_predict_2021", fit_19, train19, winter21)
    test("historical_19_predict_feb_pair", fit_19, train19, pair)
    test("historical_20_predict_2020", fit_20, train20, jan20 + march)
    test("historical_20_predict_march_ri", fit_20, train20, march[:2])
    test("historical_20_predict_march_rr", fit_20, train20, march[::2])
    test("historical_20_predict_march_17", fit_20, train20, march[1:])
    test("omit_march_2020", fit_23, train23, march)
    for key, held in [("omit_2019_20_opposition", dec + jan20 + march),
                      ("omit_2021_opposition", winter21), ("omit_2019_12_decam", dec)]:
        training = [o for o in obs_all if o not in held]
        test(key, refit(training), training, held)
    test("historical_17_predict_2021_02", fit_17, obs_17, feb)
    test("historical_17_predict_2019_12", fit_17, obs_17, dec)
    fit_18 = refit(obs_cfht + dec)
    test("historical_18_predict_2019_01", fit_18, obs_cfht + dec, obs_sub)
    test("historical_18_predict_2021_02", fit_18, obs_cfht + dec, feb)
    test("omit_2019_01_06_subaru", refit(obs_cfht + obs_decam), obs_cfht + obs_decam, obs_sub)
    cf = obs_cfht + feb
    fit_cf = refit(cf)
    test("cfht_feb_predict_2019_01", fit_cf, cf, obs_sub)
    test("cfht_feb_predict_2019_12", fit_cf, cf, dec)
    test("cfht_only_16_predict_2019_01_06", fit_16, obs_cfht, obs_sub)
    test("cfht_only_16_predict_2019_12_decam", fit_16, obs_cfht, dec)
    test("cfht_only_16_predict_2021_02", fit_16, obs_cfht, feb)

    # Each individual night, excluding Subaru which was tested above.
    for nt in sorted({o["night"] for o in obs_cfht + obs_decam}):
        key = "omit_" + nt.replace("-", "_")
        tr = [o for o in obs_all if o["night"] != nt]
        hd = [o for o in obs_all if o["night"] == nt]
        test(key, refit(tr), tr, hd)

    # 5. Pure 2009-2010 CFHT-only (8 obs) predicting 2008-11-02
    tr_0910 = [o for o in obs_all if o["night"] in ("2009-11-14", "2009-12-13", "2010-01-09")]
    ftr_0910 = fit_8planet_de440(tr_0910, ephem, d_init=48.7, vr_init_aud=0.0, t0_tdb_fixed=t0_ref, ref_site="568")
    s_0910 = summarize_fit("cfht_2009_2010_only_predict_2008", ftr_0910, tr_0910)
    s_0910["withheld_evaluation"] = eval_withheld(ftr_0910, opp1, ephem)
    withheld_checks["cfht_2009_2010_only_predict_2008"] = s_0910

    # Opposition follow-up predictions for winter 2026-2027 (Rubin X05 & CFHT 568)
    follow_up = {
        "rubin_X05_2027_01_10": predict_with_ellipse(fit_primary, "2027-01-10T06:00:00Z", "X05", ephem),
        "cfht_568_2027_01_10": predict_with_ellipse(fit_primary, "2027-01-10T10:00:00Z", "568", ephem),
        "rubin_X05_2026_12_28": predict_with_ellipse(fit_primary, "2026-12-28T06:00:00Z", "X05", ephem),
        "four_opp_19_rubin_X05_2027_01_10": predict_with_ellipse(fit_19, "2027-01-10T06:00:00Z", "X05", ephem),
        "historical_20_rubin_X05_2027_01_10": predict_with_ellipse(fit_20, "2027-01-10T06:00:00Z", "X05", ephem),
        "no_march_23_rubin_X05_2027_01_10": predict_with_ellipse(fit_23, "2027-01-10T06:00:00Z", "X05", ephem),
        "nominal_26_rubin_X05_2027_01_10": predict_with_ellipse(fit_nominal, "2027-01-10T06:00:00Z", "X05", ephem),
        "flat_rubin_X05_2027_01_10": predict_with_ellipse(fit_flat, "2027-01-10T06:00:00Z", "X05", ephem),
        "three_opp_17_rubin_X05_2027_01_10": predict_with_ellipse(fit_17, "2027-01-10T06:00:00Z", "X05", ephem),
        "cfht_only_16_rubin_X05_2027_01_10": predict_with_ellipse(fit_16, "2027-01-10T06:00:00Z", "X05", ephem),
    }

    # Per-observation residuals table, in chronological order
    residuals = []
    for o, dra, ddec in zip(obs_all, fit_primary["omc_ra_as"], fit_primary["omc_dec_as"]):
        residuals.append({
            "obsTime": o["obsTime"],
            "stn": o["obs_code"],
            "source_file": o["source_file"],
            "ra_deg": o["ra_deg"],
            "dec_deg": o["dec_deg"],
            "rms_ra": o["rms_ra"],
            "rms_dec": o["rms_dec"],
            "omc_ra_arcsec": round(float(dra), 4),
            "omc_dec_arcsec": round(float(ddec), 4),
            "omc_2d_arcsec": round(float(math.hypot(dra, ddec)), 4),
        })

    out = {
        "candidate": "CKB0801",
        "ephemeris": "JPL DE440s (Sun + 8 planets, DOP853 rtol=1e-12)",
        "input_files_sha256": input_hashes,
        "five_opp_26_primary": prim_sum,
        "five_opp_26_flat_0p08": flat_sum,
        "five_opp_26_march14_0p13": summarize_fit("five_opp_26_march14_0p13", fit_nominal, nominal),
        "five_opp_23_no_march": summarize_fit("five_opp_23_no_march", fit_23, train23),
        "five_opp_20_primary": summarize_fit("five_opp_20_primary", fit_20, train20),
        "four_opp_19_primary": summarize_fit("four_opp_19_primary", fit_19, train19),
        "three_opp_17_primary": sum_17,
        "withheld_checks": withheld_checks,
        "follow_up_2026_2027": follow_up,
        "per_observation_residuals": residuals,
    }
    out_path = HERE / "results_ckb0801_orbit.json"
    out_path.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n", encoding="utf-8", newline="\n")

    b = prim_sum["barycentric_elements"]
    bs = prim_sum["barycentric_1sigma"]
    print(
        f"Primary 26-pos fit ({prim_sum['span_days']:.2f} d = {prim_sum['span_days']/365.25:.2f} yr): "
        f"2D RMS = {prim_sum['rms_2d_arcsec']:.4f}\" (max {prim_sum['max_2d_arcsec']:.4f}\"), "
        f"chi2/dof = {prim_sum['chi2']:.2f}/{prim_sum['dof']} ({prim_sum['red_chi2']:.4f})"
    )
    print(
        f"Barycentric (JD {prim_sum['epoch_jd_tdb']:.6f} TDB): "
        f"a = {b['a']:.5f} +/- {bs['a']:.5f} AU, e = {b['e']:.6f} +/- {bs['e']:.6f}, "
        f"q = {b['q']:.4f} +/- {bs['q']:.4f} AU, Q = {b['Q']:.4f} +/- {bs['Q']:.4f} AU, "
        f"i = {b['i']:.5f} +/- {bs['i']:.5f} deg, P = {b['P_yr']:.3f} +/- {bs['P_yr']:.3f} yr"
    )
    for k, v in withheld_checks.items():
        we = v["withheld_evaluation"]
        line = f"  {k}  withheld RMS {we['rms_arcsec']:.4f} arcsec"
        if 'mahalanobis_distance_2d' in we:
            line += f"  combined 2D Mahalanobis distance {we['mahalanobis_distance_2d']:.2f}"
        print(line)
    r27 = follow_up["rubin_X05_2027_01_10"]
    print(
        f"Rubin (X05) 2027-01-10T06:00Z: RA={r27['ra_deg']:.6f}, Dec={r27['dec_deg']:+.6f}, "
        f"1sig={r27['sigma_maj_arcsec']:.3f}\" x {r27['sigma_min_arcsec']:.4f}\" PA={r27['pa_deg']:.1f} deg, "
        f"rate={r27['rate_as_hr']:.3f}\"/hr"
    )
    # Rebuild the observing table from this same state and covariance.
    import csv
    from datetime import date, timedelta
    first = date(2026, 11, 15)
    days = {first + timedelta(days=k) for k in range(0, 121, 5)}
    days.add(date(2027, 1, 10))
    with (HERE / 'ephemeris_2026_2027.csv').open('w', encoding='utf-8', newline='') as stream:
        writer = csv.writer(stream, lineterminator='\n')
        writer.writerow(['utc', 'site', 'ra_deg', 'dec_deg', 'delta_au', 'gal_b_deg', 'rate_arcsec_hr',
                         'motion_pa_deg', 'sigma_maj_arcsec', 'sigma_min_arcsec', 'pa_deg', 'est_r_mag', 'est_g_mag'])
        for day in sorted(days):
            utc = day.isoformat() + 'T06:00:00Z'
            s = predict_with_ellipse(fit_primary, utc, 'X05', ephem)
            b = SkyCoord(s['ra_deg'], s['dec_deg'], unit='deg').galactic.b.deg
            writer.writerow([utc, 'X05', f"{s['ra_deg']:.6f}", f"{s['dec_deg']:+.6f}", f"{s['delta_au']:.3f}",
                             f"{b:+.2f}", f"{s['rate_as_hr']:.3f}", f"{s['motion_pa_deg']:.1f}",
                             f"{s['sigma_maj_arcsec']:.3f}", f"{s['sigma_min_arcsec']:.3f}", f"{s['pa_deg']:.1f}",
                             '23.1', '24.0'])
    print(f"Wrote {out_path}")


if __name__ == "__main__":
    main()
