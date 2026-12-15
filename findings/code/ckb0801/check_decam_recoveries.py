"""Replay eight DECam recoveries (Dec 2019 and 2020–2021) and the optional 2 Feb 2020 control.

Give one or more directories of NOIRLab InstCal products. Read only.
The accepted Gaia DR3 samples are frozen, but all plates, stellar profiles
and target centroids are remeasured from native pixels.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from scipy.ndimage import map_coordinates, shift
from scipy.optimize import least_squares

from check_decam_2021 import (PIX, R, X, Y, build_psf, fit, inject, local_test,
                              mad, read_table, stamp, stars, translate)

HERE = Path(__file__).resolve().parent


def read_detector(record, kind, directories):
    filename = record["input_names"][kind]
    stem = filename.removeprefix("c4d_").rsplit("_", 2)[0]
    options = (filename, stem + ".fits.fz", stem + ".fz")
    file = next((p / f for p in directories for f in options if (p / f).is_file()), None)
    if file is None:
        raise FileNotFoundError(f"{filename} from {record['archive_urls'][kind]}")
    with fits.open(file, memmap=False) as hd:
        if len(hd) == 2:
            # 2020 archive extracts retain the original compressed detector HDU.
            extension = 1
            algorithm = "sha256"
            expected = record["detector_hashes"][kind]
        else:
            extension = record["hdu"]
            algorithm = "md5"
            expected = record["archive_urls"][kind].strip("/").split("/")[-1]
        with file.open("rb") as stream:
            if hashlib.file_digest(stream, algorithm).hexdigest() != expected:
                raise ValueError(f"{filename} checksum mismatch")
        pri = hd[0].header
        ext = hd[extension]
        assert pri["EXPNUM"] == record["expnum"] and pri["PROPID"] == record["program"]
        assert pri["PRODTYPE"] == {"ooi": "image", "ood": "dqmask", "oow": "wtmap"}[kind]
        assert ext.header["EXTNAME"] == record["ccd"]
        assert pri["EXPTIME"] == record["seconds"] and pri["FILTER"].split()[0] == record["filter"]
        return pri.copy(), ext.header.copy(), ext.data.copy()


def neighbor_subtraction(image, reference, bright):
    """Estimate the wings of the 4-arcsec neighbor in exposure 958285."""
    distance = np.linalg.norm(bright[:, 3:5] - reference, axis=1)
    neighbor = bright[np.argmin(distance), 3:5]
    assert 13 < distance.min() < 17
    other = bright[distance > 40]
    psf = build_psf(image, other)
    patch = stamp(image, neighbor)
    weights = np.full_like(patch, 1 / mad(image)**2)
    q, _, _ = fit(patch, weights, psf, neighbor - np.rint(neighbor))
    offset = np.rint(neighbor) + q[:2] - np.rint(reference)

    profile = wide_profile(image, other, 32)
    wing = stellar_wing(profile, patch, q, offset)
    return stamp(image, reference) - wing, psf, len(other)


def wide_profile(image, other, size):
    """Median stellar profile with an outer annulus wider than the target separation."""
    y, x = np.mgrid[-size:size+1, -size:size+1]
    radius = np.hypot(x, y)
    samples = []
    for a, b in other[:, 3:5]:
        if min(a, b, image.shape[1]-1-a, image.shape[0]-1-b) < size+3:
            continue
        tile = shift(stamp(image, [a, b], size), (round(b)-b, round(a)-a), order=3)
        tile -= np.median(tile[(radius > size-9) & (radius < size-2)])
        flux = tile[radius <= 8].sum()
        if flux > 0:
            samples.append(tile / flux)
    profile = np.median(samples, axis=0)
    return profile / profile[radius <= 8].sum()


def stellar_wing(profile, patch, q, offset):
    size = len(profile)//2
    assert np.abs(offset).max() + 10 < size
    core = map_coordinates(profile, [Y-q[1]+size, X-q[0]+size], order=3)
    use = R <= 6
    design = np.column_stack([core[use], np.ones(use.sum()), X[use], Y[use]])
    amplitude = np.linalg.lstsq(design, patch[use], rcond=None)[0][0]
    return amplitude * map_coordinates(profile, [Y-offset[1]+size, X-offset[0]+size], order=3)


def check_march(image, pred, bright, psf, weight, to_sky, adopted, record):
    """Repeat the neighbor perturbations. None replaces the measured direct position."""
    around = stamp(image, pred, 34)
    y, x = np.unravel_index(around.argmax(), around.shape)
    pixel = np.rint(pred)
    peak = pixel + [x-34, y-34]
    box = stamp(image, peak)
    q, _, _ = fit(box, np.full_like(box, 1/mad(image)**2), psf, np.zeros(2))
    offset = peak + q[:2] - pixel
    distance = np.linalg.norm(offset)
    size = 48 if distance > 21 else 32
    patch = stamp(image, pred)
    shifts = []
    for label, sample in [("full", bright), ("half_A", bright[::2]), ("half_B", bright[1::2]), ("mask", None)]:
        if sample is None:
            trial = patch
            wt = weight * (np.hypot(X-offset[0], Y-offset[1]) >= distance-4.5)
        else:
            trial = patch - stellar_wing(wide_profile(image, sample, size), box, q, offset)
            wt = weight
        pos, err, _ = fit(trial, wt, psf, pred-pixel)
        change = adopted.separation(to_sky(pos)).arcsec
        expected = record["neighbor"]["variants"][label]
        np.testing.assert_allclose(change, expected["change_as"], atol=.002)
        np.testing.assert_allclose(pos[2]/err[2], expected["snr"], atol=.02)
        shifts.append(f"{label} {change:.3f}")
    print("  Neighbor shifts (arcsec)", ", ".join(shifts))


def check_january_bias(image, pred, bright, maps, flux, expected):
    """Inject companions at the measured separation around comparable stars."""
    distances = np.linalg.norm(bright[:, 3:5] - pred, axis=1)
    host = bright[np.argmin(distances)]
    relative = pred - host[3:5]
    stars_far = bright[distances > 50]
    ratio = stars_far[:, 8]/host[8]
    test = (.6 <= ratio) & (ratio <= 1.6)
    # Hosts, PSF training images and injection templates are disjoint.
    training = stars_far[~test]
    psf = build_psf(image, training[::2])
    profile = wide_profile(image, training[::2], 32)
    fake = build_psf(image, training[1::2])
    sigma = mad(image)
    trials = []
    for ctr in stars_far[test, 3:5]:
        if min(*ctr, image.shape[1]-ctr[0], image.shape[0]-ctr[1]) < 36:
            continue
        box = stamp(image, ctr)
        q, _, _ = fit(box, np.full_like(box, 1/sigma**2), psf, ctr-np.rint(ctr))
        pivot = np.rint(ctr) + q[:2]
        for angle in np.arange(8)*np.pi/4:
            c, s = np.cos(angle), np.sin(angle)
            delta = np.array([[c, -s], [s, c]]) @ relative
            point = pivot + delta
            frac = point - np.rint(point)
            raw = stamp(image, point)
            mask = stamp(maps["ood"], point)
            weight = stamp(maps["oow"], point)
            if (mask[R <= 8] != 0).any() or not (weight[R <= 8] > 0).all() or not np.isfinite(raw).all():
                continue
            clean = raw - stellar_wing(profile, box, q, pivot-np.rint(point))
            quiet = np.max(np.abs((clean-np.median(clean))[R <= 8])) < 6*sigma
            signal = flux * translate(fake, frac)
            for mode, patch in (("direct", raw), ("corrected", clean)):
                pos, _, _ = fit(patch+signal, weight, psf, frac)
                drift = (pos[:2] - frac)*PIX
                trials.append((mode, quiet, drift @ delta / np.linalg.norm(delta), np.linalg.norm(drift)))
    for scope in ("all", "clean"):
        for mode in ("direct", "corrected"):
            subset = [(v, r) for m, quiet, v, r in trials if m == mode and (scope == "all" or quiet)]
            assert len(subset) == expected[scope]["n"]
            bias, radii = np.array(subset).T
            check = expected[scope][mode]
            np.testing.assert_allclose(np.median(bias), check["median_away_as"], atol=.002)
            np.testing.assert_allclose(np.percentile(radii, [50, 68, 95]), check["radial_p50_68_95_as"], atol=.003)
            print(f"  N28 {scope} {mode} N={len(subset)} median outward error {np.median(bias):+.3f} arcsec")


def _gauss2d_2019(data, cx0, cy0, fwhm_init, rbox=6, bg_in=8.0, bg_out=14.0):
    ny, nx = data.shape
    ix0, iy0 = int(round(cx0)), int(round(cy0))
    ya, xa = np.mgrid[max(0, iy0 - int(bg_out) - 2):min(ny, iy0 + int(bg_out) + 3),
                      max(0, ix0 - int(bg_out) - 2):min(nx, ix0 + int(bg_out) + 3)]
    rr = np.hypot(xa - cx0, ya - cy0)
    ann = data[ya[(rr >= bg_in) & (rr <= bg_out)], xa[(rr >= bg_in) & (rr <= bg_out)]]
    med0 = np.median(ann)
    mad0 = 1.4826 * np.median(np.abs(ann - med0))
    clean = ann[np.abs(ann - med0) < 3.5 * max(mad0, 1e-3)]
    sky_med = float(np.median(clean))
    sky_std = float(1.4826 * np.median(np.abs(clean - sky_med)))
    yy, xx = np.mgrid[iy0 - rbox:iy0 + rbox + 1, ix0 - rbox:ix0 + rbox + 1]
    patch = data[iy0 - rbox:iy0 + rbox + 1, ix0 - rbox:ix0 + rbox + 1]

    def res(par):
        amp, x, y, sig, c0 = par
        mod = c0 + amp * np.exp(-0.5 * ((xx - x)**2 + (yy - y)**2) / (sig**2))
        return (patch - mod).ravel()

    p0 = [max(1.0, float(np.max(patch) - sky_med)), float(cx0), float(cy0), fwhm_init / 2.3548, sky_med]
    fg = least_squares(res, p0, bounds=([0.0, cx0 - 3.5, cy0 - 3.5, 0.7, -np.inf],
                                        [np.inf, cx0 + 3.5, cy0 + 3.5, 4.5, np.inf]))
    amp, gx, gy, gsig, _ = fg.x
    return {"amp": float(amp), "x": float(gx), "y": float(gy), "sky_med": sky_med, "sky_std": sky_std}


def _psf_2019(data, star_list, r_half=9):
    stamps = []
    yy, xx = np.mgrid[-r_half:r_half + 1, -r_half:r_half + 1]
    rr = np.hypot(xx, yy)
    for st in star_list:
        ix, iy = int(round(st["x"])), int(round(st["y"]))
        sub = data[iy - r_half - 2:iy + r_half + 3, ix - r_half - 2:ix + r_half + 3] - st["sky_med"]
        shifted = shift(sub, (-(st["y"] - iy), -(st["x"] - ix)), order=3, mode="nearest")
        core = shifted[2:-2, 2:-2]
        norm = float(np.sum(core[rr <= 4.5]))
        if norm > 0:
            stamps.append(core / norm)
    psf = np.median(np.stack(stamps, axis=0), axis=0)
    psf -= np.median(psf[(rr >= 7.0) & (rr <= 9.0)])
    psf /= float(np.sum(psf[rr <= 4.5]))
    return psf, len(stamps)


def _fit_emp_2019(data, psf, cx0, cy0, sky_med, sky_std, r_fit=5):
    r_half = psf.shape[0] // 2
    ix0, iy0 = int(round(cx0)), int(round(cy0))
    patch = data[iy0 - r_fit:iy0 + r_fit + 1, ix0 - r_fit:ix0 + r_fit + 1]
    c_off = r_half - r_fit

    def res(par):
        flux, dx, dy, bg = par
        shifted = shift(psf, (dy, dx), order=3, mode="nearest")
        model = bg + flux * shifted[c_off:c_off + 2 * r_fit + 1, c_off:c_off + 2 * r_fit + 1]
        return (patch - model).ravel()

    p0 = [max(10.0, float(np.sum(patch - sky_med))), float(cx0 - ix0), float(cy0 - iy0), float(sky_med)]
    fg = least_squares(res, p0, bounds=([0.0, -3.0, -3.0, -np.inf], [np.inf, 3.0, 3.0, np.inf]))
    flux, dx, dy, bg = fg.x
    cov = np.linalg.inv(fg.jac.T @ fg.jac) * (sky_std**2)
    eflux = float(math.sqrt(max(0.0, cov[0, 0])))
    shifted = shift(psf, (dy, dx), order=3, mode="nearest")
    mod = bg + flux * shifted[c_off:c_off + 2 * r_fit + 1, c_off:c_off + 2 * r_fit + 1]
    red_chi2 = float(np.sum(((patch - mod) / sky_std)**2) / (patch.size - 4))
    return {"x": float(ix0 + dx), "y": float(iy0 + dy),
            "snr": float(flux / eflux) if eflux > 0 else 0.0, "chi2": red_chi2}


def measure_dec2019(record, directories, catalogue):
    """Replay the December 2019 constant-offset empirical PSF reduction."""
    pri, h, detector = read_detector(record, "ooi", directories)
    t = Time(pri["MJD-OBS"] + pri["EXPTIME"] / 172800, format="mjd", scale="utc")
    assert abs((t - Time(record["utc_mid"])).sec) < .003
    w = WCS(h)
    data = detector.astype(float)
    point = [record["reference_deg"]]
    tx_pred, ty_pred = [float(v) for v in w.all_world2pix(point, 0)[0]]
    ix_t, iy_t = int(round(tx_pred)), int(round(ty_pred))
    r_fit = record["quality"]["fit_box_radius_px"]
    for kind in ("ood", "oow"):
        _, hdr, array = read_detector(record, kind, directories)
        loc = WCS(hdr).all_world2pix(point, 0)[0]
        if array.shape == detector.shape:
            assert abs(loc - np.array([tx_pred, ty_pred])).max() < .02
        ix_m, iy_m = int(round(float(loc[0]))), int(round(float(loc[1])))
        box = array[iy_m - r_fit:iy_m + r_fit + 1, ix_m - r_fit:ix_m + r_fit + 1]
        if kind == "ood":
            assert (box == 0).all()
        else:
            assert np.isfinite(box).all() and (box > 0).all()

    rows = [r for r in catalogue if int(r["expnum"]) == record["expnum"]]
    assert len(rows) == record["plate"]["n_gaia"]
    dt_yr = t.jyear - 2016.0
    measured = []
    for r in rows:
        ra0, dec0 = float(r["ra"]), float(r["dec"])
        pmra, pmdec = float(r["pmra"] or 0.0), float(r["pmdec"] or 0.0)
        ra_ep = ra0 + (pmra * dt_yr / 3.6e6) / math.cos(math.radians(dec0))
        dec_ep = dec0 + (pmdec * dt_yr / 3.6e6)
        px, py = [float(v) for v in w.all_world2pix([[ra_ep, dec_ep]], 0)[0]]
        fg = _gauss2d_2019(data, px, py, h["FWHM"])
        fg.update({"ra_ep": ra_ep, "dec_ep": dec_ep})
        measured.append(fg)

    bright = sorted(measured, key=lambda s: -s["amp"])[:min(18, len(measured))]
    psf, n_psf = _psf_2019(data, bright, r_half=9)
    assert n_psf == record["n_psf"]
    dE, dN = [], []
    for st in measured:
        ep = _fit_emp_2019(data, psf, st["x"], st["y"], st["sky_med"], st["sky_std"], r_fit=r_fit)
        ra_e, dec_e = [float(v) for v in w.all_pix2world([[ep["x"], ep["y"]]], 0)[0]]
        dE.append((ra_e - st["ra_ep"]) * math.cos(math.radians(st["dec_ep"])) * 3600.0)
        dN.append((dec_e - st["dec_ep"]) * 3600.0)

    fg_t = _gauss2d_2019(data, tx_pred, ty_pred, h["FWHM"], rbox=5)
    ep_t = _fit_emp_2019(data, psf, fg_t["x"], fg_t["y"], fg_t["sky_med"], fg_t["sky_std"], r_fit=r_fit)
    ra_raw, dec_raw = [float(v) for v in w.all_pix2world([[ep_t["x"], ep_t["y"]]], 0)[0]]
    ra_cal = ra_raw - float(np.mean(dE)) / (3600.0 * math.cos(math.radians(dec_raw)))
    dec_cal = dec_raw - float(np.mean(dN)) / 3600.0
    sky = SkyCoord(ra_cal, dec_cal, unit="deg")
    expected = SkyCoord(record["ra_deg"], record["dec_deg"], unit="deg")
    assert sky.separation(expected).arcsec < .002
    np.testing.assert_allclose([ep_t["snr"], ep_t["chi2"]], [record["snr"], record["chi2_reduced"]], atol=.01)
    print(f"{record['expnum']} {record['ccd']}  {sky.ra.deg:.8f} {sky.dec.deg:+.8f}"
          f"  S/N {ep_t['snr']:.2f}  {len(measured)} stars  {record['adopted']}")
    return sky


def measure(record, directories, catalogue, injections=False):
    if record["adopted"] == "direct_constant_2019":
        return measure_dec2019(record, directories, catalogue)
    pri, h, detector = read_detector(record, "ooi", directories)
    t = Time(pri["MJD-OBS"] + pri["EXPTIME"]/172800, format="mjd", scale="utc")
    assert abs((t - Time(record["utc_mid"])).sec) < .003
    w = WCS(h)
    point = [record["reference_deg"]]
    center = w.all_world2pix(point, 0)[0]
    is_2021 = record["utc_mid"].startswith("2021")
    half = 780 if is_2021 else 775
    origin = np.maximum(0, np.rint(center).astype(int) - half)
    x, y = origin
    image = detector[y:y+2*half, x:x+2*half].astype(float)
    w.wcs.crpix -= origin
    raw = center - origin

    rows = [r for r in catalogue if int(r["expnum"]) == record["expnum"]]
    width = h["FWHM"]/2.355
    z, coef, plate, _, _ = stars(image, w, t, raw, rows, (.78*width, 1.27*width))
    assert len(z) == len(rows) == record["plate"]["n_gaia"]
    pred = raw + coef[0]
    pixel = np.rint(pred)
    start = pred - pixel
    masks = {}
    maps = {}
    for kind in ("ood", "oow"):
        _, hdr, array = read_detector(record, kind, directories)
        loc = WCS(hdr).all_world2pix(point, 0)[0]
        assert abs(loc - center).max() < .02
        masks[kind] = stamp(array, pixel + origin).astype(float)
        if injections and record["expnum"] == 958285:
            maps[kind] = array[y:y+image.shape[0], x:x+image.shape[1]].astype(float)
    weight = masks["oow"]
    weight[(masks["ood"] != 0) | ~np.isfinite(weight) | (weight < 0)] = 0
    assert (weight[R <= 8] > 0).all()

    eligible = np.ones(len(z), dtype=bool)
    if not is_2021:
        eligible = np.linalg.norm(z[:, 3:5] - raw, axis=1) > 32
    bright = z[eligible & (z[:, 6] > 40*mad(image))]
    if len(bright) < (12 if is_2021 else 14):
        bright = z[eligible]
    bright = bright[np.argsort(-bright[:, 6])]

    def profile(sample):
        p = build_psf(image, sample)
        trail = np.array(record.get("trail_pixels", [0., 0.]))
        if np.linalg.norm(trail) > .20:
            return np.mean([translate(p, trail*j/20) for j in np.arange(-9.5, 10, 1)], axis=0)
        return p

    psf = profile(bright)
    score = local_test(image, pred, psf)["score"]
    np.testing.assert_allclose(score, record["fixed_direct"], atol=.01)
    patch = stamp(image, pred)
    q, err, chi = fit(patch, weight, psf, start)
    if injections:
        halves = [profile(bright[j::2]) for j in (0, 1)]
        stats = inject(image, pred, psf, halves, q[2])
        assert stats["n"] == 240
        np.testing.assert_allclose(stats["radial_p68_as"], record["direct_injections"]["radial_p68_as"], atol=.003)

    count = len(bright)
    if record["expnum"] == 958285:
        patch, psf, count = neighbor_subtraction(image, pred, bright)
        q, err, chi = fit(patch, weight, psf, start)
        if injections:
            check_january_bias(image, pred, bright, maps, q[2], record["wing_injections"])
    assert count == record["n_psf"]

    def to_sky(solution):
        at = raw + np.linalg.solve(np.eye(2) + coef[1:].T/500, pixel + solution[:2] - pred)
        return SkyCoord(*w.all_pix2world([at], 0)[0], unit="deg")

    sky = to_sky(q)
    sn = q[2]/err[2]
    expected = SkyCoord(record["ra_deg"], record["dec_deg"], unit="deg")
    assert sky.separation(expected).arcsec < .002
    np.testing.assert_allclose([sn, chi], [record["snr"], record["chi2_reduced"]], atol=.01)
    print(f"{record['expnum']} {record['ccd']}  {sky.ra.deg:.8f} {sky.dec.deg:+.8f}"
          f"  S/N {sn:.2f}  fixed {score:.2f}  {len(z)} stars  {record['adopted']}")
    if record["utc_mid"].startswith("2020-03"):
        check_march(image, pred, bright, psf, weight, to_sky, sky, record)
    return sky


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directories", type=Path, nargs="+")
    parser.add_argument("--exposure", type=int, help="Check one exposure number")
    parser.add_argument("--support", action="store_true", help="Also test 928882, excluded from the orbit")
    parser.add_argument("--injections", action="store_true", help="Replay noise and N28 neighbor trials")
    args = parser.parse_args()
    records = json.loads((HERE / "decam_recoveries.json").read_text())
    catalogue = read_table(HERE / "decam_gaia.csv")
    orbit = json.loads((HERE / "results_ckb0801_orbit.json").read_text())
    rows = {r["obsTime"]: r for r in orbit["per_observation_residuals"]}
    checked = 0
    for r in records:
        if args.exposure is not None and r["expnum"] != args.exposure:
            continue
        if r["adopted"] == "support_only" and not args.support and not args.exposure:
            continue
        pos = measure(r, args.directories, catalogue, args.injections)
        row = rows.get(r["utc_mid"])
        if r["adopted"] == "support_only":
            assert row is None
        else:
            assert row["stn"] == "W84" and row["rms_ra"] == row["rms_dec"] == r["sigma_axis_as"]
            assert pos.separation(SkyCoord(row["ra_deg"], row["dec_deg"], unit="deg")).arcsec < .002
        checked += 1
    if not checked:
        parser.error("No exposure matched")


if __name__ == "__main__":
    main()
