"""Replay a targeted PS1 stack on the 19 selected pairs of 480-pixel FITS cutouts.

Run python check_ps1_stack.py DIRECTORY. See README.md for data retrieval.
This checks the scores conditional on the supplied data and trial orbits.
It does not search for images, select bands, or estimate a false-alarm probability.
"""
import argparse
import csv
import hashlib
import json
import warnings
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS, FITSFixedWarning
from scipy.ndimage import gaussian_filter, shift
from orbit_de440_8planet import DE440EphemerisTable, obs_bary_pos_de440, predict_obs_8planet

HERE = Path(__file__).resolve().parent


def read_table(name):
    with (HERE / name).open(encoding="utf-8-sig") as file:
        return list(csv.DictReader(file))


def read_cutout(path):
    with fits.open(path) as hdus:
        h = hdus[0].header
        data = hdus[0].data.astype(float)
    if data.shape != (480, 480):
        raise ValueError(f"{path} has unexpected dimensions {data.shape}")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", FITSFixedWarning)
        return data, WCS(h), h


def subtract_static(warp, stack, ra, dec, band):
    w, ww, wh = warp
    s, sw, sh = stack
    wxy = np.array(ww.wcs_world2pix(ra, dec, 0), dtype=float)
    sxy = np.array(sw.wcs_world2pix(ra, dec, 0), dtype=float)
    delta = (np.rint(sxy) - np.rint(wxy)).astype(int)
    start, alt = np.maximum(0, -delta), np.maximum(0, delta)
    nx, ny = w.shape[::-1] - np.abs(delta)
    x, y = start
    w = w[y:y+ny, x:x+nx]
    x, y = alt
    s = s[y:y+ny, x:x+nx]
    residual = sxy - wxy - delta
    if np.max(np.abs(residual)) > 0.02:
        s = shift(np.nan_to_num(s), -residual[::-1], order=3, mode="nearest")
    ok = np.isfinite(w) & np.isfinite(s)
    w, s = w - np.median(w[ok]), s - np.median(s[ok])
    noise = 1.4826 * np.median(np.abs(s[ok]))
    bright = ok & (s > 8 * noise) & (s < 40000) & (w < 40000)
    scale = (np.median(w[bright] / s[bright]) if bright.sum() >= 30
             else wh["EXPTIME"] / sh["EXPTIME"])
    diff = w - scale * s
    diff[s > 20 * noise] = np.nan
    diff -= np.nanmedian(diff)
    rms = 1.4826 * np.nanmedian(np.abs(diff))
    diff[np.abs(diff) >= 5.5 * rms] = np.nan
    expected_mag = {"r": 23.12, "i": 22.77}[band]
    flux = sh["EXPTIME"] * scale * 10**((25.0 - expected_mag) / 2.5)
    return diff, flux, (flux / rms)**2, wxy - start, start


def score(frames, centers, *, return_indices=False):
    numerator = np.zeros((37, 37))
    denominator = np.zeros_like(numerator)
    indices = set()
    for i, ((diff, flux, weight), xy) in enumerate(zip(frames, centers, strict=True)):
        x, y = np.rint(xy).astype(int)
        if x < 21 or y < 21 or x+21 >= diff.shape[1] or y+21 >= diff.shape[0]:
            continue
        sub = diff[y-21:y+22, x-21:x+22]
        valid = np.isfinite(sub)
        if valid[19:24, 19:24].mean() < 0.55:
            continue
        offset = (y - xy[1], x - xy[0])
        arr = shift(np.nan_to_num(sub), offset, order=3, mode="nearest")[3:-3, 3:-3]
        mask = shift(valid.astype(float), offset, order=1, mode="constant")[3:-3, 3:-3] > 0.8
        numerator[mask] += arr[mask] * (weight / flux)
        denominator[mask] += weight
        if mask[18, 18]:
            indices.add(i)
    if return_indices:
        return indices
    count = len(indices)
    if not count:
        raise ValueError("No contributing images at the center")
    smooth = gaussian_filter(numerator / np.maximum(denominator, 1e-30), 1.9)
    radius = np.hypot(*np.mgrid[-18:19, -18:19])
    bg = smooth[(radius >= 8) & (radius <= 16)]
    med = np.median(bg)
    return (smooth[18, 18] - med) / (1.4826 * np.median(np.abs(bg - med))), count


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    folder = parser.parse_args().directory
    rows = read_table("ps1_warps.csv")
    # Prefer the exact cached FITS bytes. Regenerated cutouts can have new DATE cards.
    paths = {hashlib.sha256(p.read_bytes()).hexdigest(): p for p in folder.glob("*.fits")}
    pairs, mid = [], []
    for i, row in enumerate(rows, 1):
        pair = []
        for kind in ("warp", "static"):
            path = paths.get(row[f"sha256_{kind}_cutout"])
            if path is None:
                path = folder / f"{kind}{i:02d}.fits"
                warnings.warn(f"Using {path.name} by row number. Check product and cutout headers.")
            pair.append(read_cutout(path))
        pairs.append(pair)
        h = pair[0][2]
        if h["TIMESYS"].strip().upper() != "TAI":
            raise ValueError(f"Check time scale in row {i}")
        mid.append(h["MJD-OBS"] + h["EXPTIME"] / 172800)
    t = Time(mid, format="mjd", scale="tai")
    for row, when in zip(rows, t.utc, strict=True):
        if abs((when - Time(row["mid_utc_to_second"])).sec) > 1:
            raise ValueError(f"Warp midpoint disagrees with {row['warp_product']}")
    sites = np.array([obs_bary_pos_de440(jd, "F51") for jd in t.utc.jd])
    eph = DE440EphemerisTable(jd_min=2454700, jd_max=2458600)

    def predict(state, epoch):
        v = np.asarray(state)
        return predict_obs_8planet(v[:3], v[3:], epoch, t.tdb.jd, sites, eph)[:2]

    result = json.loads((HERE / "results_ckb0801_orbit.json").read_text())
    state = result["three_opp_17_primary"]["state_vector_ssb_icrf"]
    ra, dec = predict(state["r_au"] + state["v_au_day"], state["epoch_jd_tdb"])
    trials = json.loads((HERE / "ps1_trials.json").read_text())
    z = [a["z"] for a in trials["trials"]]
    sky = np.array([predict(a["state"], trials["epoch_jd_tdb"]) for a in trials["trials"]])
    frames, fixed, tracks = [], [], []
    for k, (warp, static) in enumerate(pairs):
        diff, flux, weight, xy, start = subtract_static(warp, static, ra[k], dec[k], rows[k]["filter"])
        frames.append((diff, flux, weight))
        fixed.append(xy)
        tracks.append(warp[1].wcs_world2pix(sky[:, :, k], 0) - start)
    print("Fixed orbit (score, central count)", *score(frames, fixed))
    errors = []
    for i, row in enumerate(rows):
        single = score([frames[i]], [fixed[i]])[0]
        omit = score(frames[:i] + frames[i+1:], fixed[:i] + fixed[i+1:])[0]
        errors.extend([single - float(row["central_score"]), omit - float(row["score_omitting_warp"])])
    for season in sorted({r["season"] for r in rows}):
        idx = [i for i, row in enumerate(rows) if row["season"] == season]
        print(season, *score([frames[i] for i in idx], [fixed[i] for i in idx]))

    def compare(row, xy):
        value, n = score(frames, xy)
        if n != int(row["n_center"]):
            raise ValueError(f"Different contributing image count for {row}")
        errors.append(value - float(row["score"]))
        return value

    def trial_centers(key):
        return [np.array([np.interp(key, z, axis) for axis in track.T]) for track in tracks]

    scores = []
    for row in read_table("ps1_scan.csv"):
        key = float(row["z"])
        scores.append((compare(row, trial_centers(key)), key))
    print("Highest sampled score and trial z", *max(scores))
    # Retrospective sensitivity test. Keep only the exposures with a valid
    # central pixel at both the nominal track and the highest sampled point.
    pair = [trial_centers(key) for key in (0.0, max(scores)[1])]
    common = sorted(set.intersection(*(score(frames, xy, return_indices=True) for xy in pair)))
    for xy in pair:
        print("Common subset (score, count)", *score([frames[i] for i in common],
                                                     [xy[i] for i in common]))
    for row in read_table("ps1_offsets.csv"):
        compare(row, np.array(fixed) + [float(row["dx_pixel"]), float(row["dy_pixel"])])
    print("Maximum absolute score difference", np.max(np.abs(errors)))
    # Allows small differences from direct integration vs interpolation of the saved states.
    if not np.all(np.abs(errors) < 0.01):
        raise ValueError("Check FITS versions, time scales, and the orbit inputs")


if __name__ == "__main__":
    main()
