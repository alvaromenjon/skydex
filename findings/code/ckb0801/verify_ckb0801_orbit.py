#!/usr/bin/env python3
"""Standalone 8-planet JPL DE440s orbit verification for CKB0801.

Reads the four validated ADES 2022 single-exposure PSV files:
  - `astrometry_568_08BC04.psv` (CFHT MegaPrime, 8 positions, 2 Nov 2008)
  - `astrometry_568_09BC09.psv` (CFHT MegaPrime, 2 positions, 14 Nov 2009)
  - `astrometry_568_10AC11.psv` (CFHT MegaPrime, 6 positions, 13 Dec 2009 & 9 Jan 2010)
  - `astrometry_T09_o18227.psv` (Subaru HSC, 1 position, 6 Jan 2019)

Refits the primary 17-position three-opposition (10.18-year) orbit, runs a uniform
0.08" weighting check, evaluates all five omitted-night / omitted-opposition
retrospective tests (including the 9.0-year CFHT-only forward prediction to
6 January 2019 and the CFHT-only 2008 intranight motion check), computes formal
1-sigma barycentric and heliocentric elements plus winter 2026-2027 opposition
ephemerides (Rubin X05 & CFHT 568), and writes `results_ckb0801_orbit.json`.
"""
from __future__ import annotations

import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np
from astropy.time import Time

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
        "rms_arcsec": float(math.sqrt(np.mean(np.square(seps)))),
        "max_arcsec": float(np.max(seps)),
        "along_track_arcsec": along_as,
        "along_track_sigma": float(along_as / ell["sigma_maj_arcsec"]) if ell["sigma_maj_arcsec"] > 0 else 0.0,
        "perp_arcsec": perp_as,
        "perp_sigma": float(perp_as / ell["sigma_min_arcsec"]) if ell["sigma_min_arcsec"] > 0 else 0.0,
        "formal_1sigma_maj_arcsec": ell["sigma_maj_arcsec"],
        "formal_1sigma_min_arcsec": ell["sigma_min_arcsec"],
        "ellipse_pa_deg": ell["pa_deg"],
        "pred_ra_deg": [float(x) for x in rp],
        "pred_dec_deg": [float(x) for x in dp],
    }
    if len(withheld) >= 2:
        cosd = math.cos(math.radians(withheld[0]["dec_deg"]))
        meas_dra = ((withheld[-1]["ra_deg"] - withheld[0]["ra_deg"] + 180.0) % 360.0 - 180.0) * cosd * 3600.0
        meas_ddec = (withheld[-1]["dec_deg"] - withheld[0]["dec_deg"]) * 3600.0
        pred_dra = ((float(rp[-1]) - float(rp[0]) + 180.0) % 360.0 - 180.0) * cosd * 3600.0
        pred_ddec = (float(dp[-1]) - float(dp[0])) * 3600.0
        out["measured_intranight_arcsec"] = float(math.hypot(meas_dra, meas_ddec))
        out["predicted_intranight_arcsec"] = float(math.hypot(pred_dra, pred_ddec))
        out["span_minutes"] = float((withheld[-1]["jd_utc"] - withheld[0]["jd_utc"]) * 1440.0)
    return out


def summarize_fit(name: str, fit: dict, obs: list[dict]) -> dict:
    rms_2d = float(math.sqrt(np.mean(fit["omc_ra_as"] ** 2 + fit["omc_dec_as"] ** 2)))
    max_2d = float(np.max(np.hypot(fit["omc_ra_as"], fit["omc_dec_as"])))
    sigs = element_sigmas(fit)
    return {
        "name": name,
        "n_obs": len(obs),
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
    psv_names = [
        "astrometry_568_08BC04.psv",
        "astrometry_568_09BC09.psv",
        "astrometry_568_10AC11.psv",
        "astrometry_T09_o18227.psv",
    ]
    obs_all = []
    input_hashes = {}
    for name in psv_names:
        p = HERE / name
        input_hashes[name] = hashlib.sha256(p.read_bytes()).hexdigest()
        obs_all.extend(parse_ades_psv(p))
    obs_all.sort(key=lambda o: o["jd_utc"])

    print(f"Loaded {len(obs_all)} observations (16 CFHT 568 + 1 Subaru T09) across {len(psv_names)} PSV files.")
    ephem = DE440EphemerisTable(jd_min=2454600.0, jd_max=2461800.0, step_d=2.0)

    t0_ref = float(np.median([o["jd_tdb"] for o in obs_all if o["night"] == "2009-12-13"]))
    fit_primary = fit_8planet_de440(obs_all, ephem, d_init=48.7, vr_init_aud=0.0, t0_tdb_fixed=t0_ref, ref_site="568")
    prim_sum = summarize_fit("three_opp_17_primary", fit_primary, obs_all)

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

    # Uniform 0.08" weighting check across all 17 positions
    obs_flat = [{**o, "rms_ra": 0.08, "rms_dec": 0.08} for o in obs_all]
    fit_flat = fit_8planet_de440(obs_flat, ephem, d_init=48.7, vr_init_aud=0.0, t0_tdb_fixed=t0_ref, ref_site="568")
    flat_sum = summarize_fit("three_opp_17_flat_0p08", fit_flat, obs_flat)

    # Withheld-night & withheld-opposition retrospective checks (from 17-obs primary)
    withheld_checks = {}
    for nt in ["2019-01-06", "2008-11-02", "2009-11-14", "2009-12-13", "2010-01-09"]:
        key = "omit_" + nt.replace("-", "_")
        tr = [o for o in obs_all if o["night"] != nt]
        hd = [o for o in obs_all if o["night"] == nt]
        t_tr = float(np.median([o["jd_tdb"] for o in tr if o["obs_code"] == "568"]))
        ftr = fit_8planet_de440(tr, ephem, d_init=48.7, vr_init_aud=0.0, t0_tdb_fixed=t_tr, ref_site="568")
        s = summarize_fit(key, ftr, tr)
        s["withheld_evaluation"] = eval_withheld(ftr, hd, ephem)
        withheld_checks[key] = s

    # Also evaluate 2009-2010 CFHT-only (8 obs) predicting 2008-11-02 (pure 2-opp CFHT baseline check)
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
        "cfht_only_16_rubin_X05_2027_01_10": predict_with_ellipse(
            fit_8planet_de440([o for o in obs_all if o["obs_code"] == "568"], ephem, d_init=48.7, vr_init_aud=0.0, t0_tdb_fixed=t0_ref, ref_site="568"),
            "2027-01-10T06:00:00Z",
            "X05",
            ephem,
        ),
    }

    # Per-observation residuals table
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
        "three_opp_17_primary": prim_sum,
        "three_opp_17_flat_0p08": flat_sum,
        "withheld_checks": withheld_checks,
        "follow_up_2026_2027": follow_up,
        "per_observation_residuals": residuals,
    }
    out_path = HERE / "results_ckb0801_orbit.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")

    b = prim_sum["barycentric_elements"]
    bs = prim_sum["barycentric_1sigma"]
    print(
        f"Primary 17-pos fit ({prim_sum['span_days']:.2f} d = {prim_sum['span_days']/365.25:.2f} yr): "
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
        print(
            f"  {k}: RMS={we['rms_arcsec']:.4f}\" "
            f"(along={we['along_track_arcsec']:+.3f}\" [{we['along_track_sigma']:+.2f}s], "
            f"perp={we['perp_arcsec']:+.4f}\" [{we['perp_sigma']:+.2f}s], "
            f"1sig={we['formal_1sigma_maj_arcsec']:.3f}\" x {we['formal_1sigma_min_arcsec']:.4f}\")"
        )
    r27 = follow_up["rubin_X05_2027_01_10"]
    print(
        f"Rubin (X05) 2027-01-10T06:00Z: RA={r27['ra_deg']:.6f}, Dec={r27['dec_deg']:+.6f}, "
        f"1sig={r27['sigma_maj_arcsec']:.3f}\" x {r27['sigma_min_arcsec']:.4f}\" PA={r27['pa_deg']:.1f} deg, "
        f"rate={r27['rate_as_hr']:.3f}\"/hr"
    )
    print(f"Wrote {out_path}")


if __name__ == "__main__":
    main()
