#!/usr/bin/env python3
"""Standalone 8-planet JPL DE440s orbit verification for SKB1601.

Reads the two validated ADES 2022 Subaru HSC (T09) single-exposure PSV files
(`astrometry_T09_o16310.psv` and `astrometry_T09_o19426.psv`), refits the
primary 17-position two-opposition orbit, runs withheld-epoch and weighting
sensitivity checks, computes formal 1-sigma barycentric and heliocentric
elements plus 2027 spring opposition ephemerides (X05 Rubin & W84 CTIO), and
writes/checks `results_skb1601_orbit.json`.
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
        keys = ("a", "e", "q", "Q", "i", "Om", "om", "M", "P_yr")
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
        "sigma_maj_arcsec": maj,
        "sigma_min_arcsec": min_,
        "pa_deg": pa_deg,
    }


def eval_withheld(fit: dict, withheld: list[dict], ephem: DE440EphemerisTable) -> dict:
    jds_tdb = np.array([o["jd_tdb"] for o in withheld], dtype=np.float64)
    ob = np.array([obs_bary_pos_de440(o["jd_utc"], o["obs_code"]) for o in withheld], dtype=np.float64)
    rp, dp, _ = predict_obs_8planet(fit["rb0"], fit["vb0"], fit["epoch_jd_tdb"], jds_tdb, ob, ephem)
    seps = []
    for k, o in enumerate(withheld):
        de = ((o["ra_deg"] - float(rp[k]) + 180.0) % 360.0 - 180.0) * math.cos(math.radians(o["dec_deg"])) * 3600.0
        dn = (o["dec_deg"] - float(dp[k])) * 3600.0
        seps.append(math.hypot(de, dn))
    # Also compute formal 1-sigma major axis at median withheld epoch
    mid_obs = withheld[len(withheld) // 2]
    ell = predict_with_ellipse(fit, mid_obs["obsTime"], mid_obs["obs_code"], ephem)
    return {
        "n_withheld": len(withheld),
        "rms_arcsec": float(math.sqrt(np.mean(np.square(seps)))),
        "max_arcsec": float(np.max(seps)),
        "formal_1sigma_maj_arcsec": ell["sigma_maj_arcsec"],
    }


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
        "max_2d_arcsec": max_2d,
        "state_vector_ssb_icrf": {
            "r_au": [float(v) for v in fit["rb0"]],
            "v_aud": [float(v) for v in fit["vb0"]],
        },
        "elements_barycentric": fit["elements"]["barycentric"],
        "formal_sigma_barycentric": sigs["barycentric"],
        "elements_heliocentric": fit["elements"]["heliocentric"],
        "formal_sigma_heliocentric": sigs["heliocentric"],
    }


def main():
    p1 = HERE / "astrometry_T09_o16310.psv"
    p2 = HERE / "astrometry_T09_o19426.psv"
    obs = sorted(parse_ades_psv(p1) + parse_ades_psv(p2), key=lambda o: o["jd_tdb"])
    assert len(obs) == 17, f"Expected 17 observations, got {len(obs)}"

    ephem = DE440EphemerisTable(jd_min=2457200.0, jd_max=2461700.0, step_d=2.0)
    t0_ref = float(np.median([o["jd_tdb"] for o in obs if o["obsTime"].startswith("2020-")]))

    # 1. Primary 17-position fit (calibrated per-exposure uncertainties)
    f_primary = fit_8planet_de440(obs, ephem, d_init=30.0, vr_init_aud=-0.0005, t0_tdb_fixed=t0_ref)
    s_primary = summarize_fit("subaru_17_primary", f_primary, obs)

    # 2. Flat 0.08" weight sensitivity fit
    obs_flat = [dict(o, rms_ra=0.08, rms_dec=0.08) for o in obs]
    f_flat = fit_8planet_de440(obs_flat, ephem, d_init=30.0, vr_init_aud=-0.0005, t0_tdb_fixed=t0_ref)
    s_flat = summarize_fit("subaru_17_flat_0p08", f_flat, obs_flat)

    # 3. Withheld-epoch tests: omit Nov 2019, omit Jan 30 2020, omit Feb 2016
    withheld_tests = {}
    for tag, pred in [
        ("omit_2019_11_05", lambda o: o["obsTime"].startswith("2019-11-05")),
        ("omit_2020_01_30", lambda o: o["obsTime"].startswith("2020-01-30")),
        ("omit_2016_02_04", lambda o: o["obsTime"].startswith("2016-02-04")),
    ]:
        keep = [o for o in obs if not pred(o)]
        drop = [o for o in obs if pred(o)]
        fk = fit_8planet_de440(keep, ephem, d_init=30.0, vr_init_aud=-0.0005, t0_tdb_fixed=t0_ref)
        sk = summarize_fit(tag, fk, keep)
        sk["withheld_prediction"] = eval_withheld(fk, drop, ephem)
        withheld_tests[tag] = sk

    # 4. 2027 Spring Opposition Ephemerides (Rubin X05 & CTIO W84)
    ephem_2027 = {
        "X05_2027_03_20": predict_with_ellipse(f_primary, "2027-03-20T06:00:00Z", "X05", ephem),
        "W84_2027_03_20": predict_with_ellipse(f_primary, "2027-03-20T06:00:00Z", "W84", ephem),
    }

    report = {
        "object": "SKB1601",
        "model": "JPL DE440s 8-planet + Sun DOP853 (SSB ICRF TDB, topocentric light-time)",
        "inputs": {
            p1.name: hashlib.sha256(p1.read_bytes()).hexdigest(),
            p2.name: hashlib.sha256(p2.read_bytes()).hexdigest(),
        },
        "fits": {
            "subaru_17_primary": s_primary,
            "subaru_17_flat_0p08": s_flat,
        },
        "withheld_tests": withheld_tests,
        "follow_up_2027": ephem_2027,
        "residuals_primary": [
            {
                "obsTime": o["obsTime"],
                "stn": o["obs_code"],
                "omc_ra_arcsec": float(f_primary["omc_ra_as"][k]),
                "omc_dec_arcsec": float(f_primary["omc_dec_as"][k]),
                "sep_arcsec": float(math.hypot(f_primary["omc_ra_as"][k], f_primary["omc_dec_as"][k])),
                "rms_ra_arcsec": o["rms_ra"],
                "rms_dec_arcsec": o["rms_dec"],
            }
            for k, o in enumerate(obs)
        ],
    }

    out = HERE / "results_skb1601_orbit.json"
    out.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")

    # Sanity assertions
    assert s_primary["rms_2d_arcsec"] < 0.055, s_primary["rms_2d_arcsec"]
    assert 0.5 < s_primary["red_chi2"] < 1.2, s_primary["red_chi2"]
    assert s_primary["elements_barycentric"]["bound"] is True

    el = s_primary["elements_barycentric"]
    sg = s_primary["formal_sigma_barycentric"]
    eh = s_primary["elements_heliocentric"]
    x05 = ephem_2027["X05_2027_03_20"]
    print(f"SKB1601 primary 17-pos DE440s fit verified:")
    print(f"  n=17, span={s_primary['span_days']:.2f} d, RMS={s_primary['rms_2d_arcsec']:.4f}\", max={s_primary['max_2d_arcsec']:.4f}\", chi2/dof={s_primary['chi2']:.2f}/{s_primary['dof']} ({s_primary['red_chi2']:.3f})")
    print(f"  Barycentric: a={el['a']:.5f}+/-{sg['a']:.5f} AU, e={el['e']:.6f}+/-{sg['e']:.6f}, q={el['q']:.5f}+/-{sg['q']:.5f} AU, Q={el['Q']:.3f} AU, i={el['i']:.5f}+/-{sg['i']:.5f} deg, P={el['P_yr']:.2f} yr")
    print(f"  Heliocentric (viewer): a={eh['a']:.6f}, e={eh['e']:.6f}, i={eh['i']:.6f}, Om={eh['Om']:.6f}, om={eh['om']:.6f}, M={eh['M']:.6f}, epoch={s_primary['epoch_jd_tdb']:.6f}")
    print(f"  Withheld Nov 2019: {withheld_tests['omit_2019_11_05']['withheld_prediction']}")
    print(f"  Withheld Jan 30:   {withheld_tests['omit_2020_01_30']['withheld_prediction']}")
    print(f"  Withheld Feb 2016: {withheld_tests['omit_2016_02_04']['withheld_prediction']}")
    print(f"  Rubin X05 2027-03-20 06:00 UTC: RA={x05['ra_deg']:.6f}, Dec={x05['dec_deg']:+.6f}, 1sig={x05['sigma_maj_arcsec']:.2f}\" x {x05['sigma_min_arcsec']:.3f}\" (PA {x05['pa_deg']:.1f} deg)")


if __name__ == "__main__":
    main()
