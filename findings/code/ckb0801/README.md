# Verifying CKB0801

CKB0801 is an internal label for a trans-Neptunian object candidate discovered in two oppositions of archival Canada-France-Hawaii Telescope (CFHT) MegaPrime imaging of the ZwCl 0628 field near the Galactic plane (`l = 188.5°`, `b = +7.1°`; internal pilot label `CAND_22`), recovered 9.0 years later in archival Subaru 8.2-m Hyper Suprime-Cam (HSC) imaging, and independently confirmed across four intermediate oppositions (2011–2015) in blind Pan-STARRS1 `r+i` shift-and-stacks. The fitted orbit has low eccentricity and low inclination beyond Neptune, consistent with the classical Kuiper belt region. A formal [dynamical classification](https://pmc.ncbi.nlm.nih.gov/articles/PMC6677154/) requires long-term integration and is not claimed here.

## Reproduce the primary fit

Use Python 3.11 or later. From the repository root, run

```sh
python3 -m pip install -r findings/code/ckb0801/requirements.txt
python3 findings/code/ckb0801/verify_ckb0801_orbit.py
```

Astropy may need network access to cache the JPL DE440s ephemeris and Earth orientation data. The script writes [results_ckb0801_orbit.json](results_ckb0801_orbit.json) in place. Use a separate copy to compare with the committed output.

The primary fit uses 17 single-exposure positions across four validated ADES 2022 PSV files: eight CFHT MegaPrime (`568`) visits from [08BC04](astrometry_568_08BC04.psv) (2 November 2008), two from [09BC09](astrometry_568_09BC09.psv) (14 November 2009), six from [10AC11](astrometry_568_10AC11.psv) (13 December 2009 and 9 January 2010), and one Subaru HSC (`T09`) visit from [o18227](astrometry_T09_o18227.psv) (6 January 2019). The PSV files are astrometric inputs prepared for review and do not record acceptance by the MPC. The script refits the primary 17-position orbit, tests a uniform 0.08″ weighting, runs all omitted-night and omitted-opposition retrospective predictions, and computes winter 2026–2027 opposition ephemerides for Rubin (`X05`) and CFHT (`568`). It does not repeat the image search, PSF subtraction, blind Pan-STARRS1 stack, or catalogue checks.

| Primary 17-position fit | Result |
| --- | --- |
| Observations | 17 single exposures (16 CFHT `568` + 1 Subaru `T09`) across 5 nights and 3 oppositions over 3,716.70 days (10.18 yr) |
| Angular residuals | 0.0592″ 2D RMS (0.0331″ RA, 0.0491″ Dec), 0.1327″ maximum; Subaru 2019 residual (+0.0003″, +0.0015″) |
| χ² | 28.18 for 28 degrees of freedom (reduced χ² = 1.006) |
| Semimajor axis | 45.31097 ± 0.00093 AU (formal linear 1σ) |
| Eccentricity | 0.076011 ± 0.000017 |
| Perihelion and aphelion | 41.8669 ± 0.0016 AU and 48.7551 ± 0.0003 AU |
| Inclination | 3.24266° ± 0.00005° |
| Period | 305.004 ± 0.009 years |

The orbital elements above are barycentric, referred to the J2000 ecliptic at JD 2455178.650469 TDB. The SkyDex viewer uses heliocentric elements at that epoch. The [integrator](orbit_de440_8planet.py) includes the Sun and eight planets (JPL DE440s), accounts for light travel time, and uses exact topocentric observatory coordinates (`568` and `T09`) for each exposure. Under uniform 0.08″ weighting (`three_opp_17_flat_0p08`), the elements shift by `< 0.0012 AU` (`a = 45.3116 AU`, `e = 0.07600`, `q = 41.868 AU`, 2D RMS = `0.0586″`). Systematic astrometric errors may exceed formal linear 1σ uncertainties.

## Measuring the CFHT and Subaru positions

The [position table](positions_unified.csv) records exposure IDs, program/run IDs, CCDs, FITS headers, local SHA-256 hashes, astrometry, leave-one-out Gaia DR3 plate errors, seeing, and AB photometry for all 17 visits.

### 2008–2010 CFHT MegaPrime (`568`, 16 positions)
Each position comes from a single calibrated Elixir exposure (`120.1 s`, no stacks) measured directly on native un-resampled detector pixels. Open-shutter UTC midpoints were computed from FITS `MJDATE + EXPTIME/2` and verified against `DATE-OBS` and `UTC-OBS`. Per-frame quadratic Gaia DR3 plates used 36–203 unsaturated proper-motion-propagated stars per CCD (leave-one-out RMS 0.004″–0.016″ per axis). Centroids used weighted 2D Gaussian MLE fixed to each CCD's empirical stellar PSF width (323–983 px from detector edges, zero flagged core pixels, reduced χ² 0.82–1.37). Position uncertainties combine centroid covariance, local Gaia plate leverage, and a 0.015″ systematic floor in quadrature (0.019″–0.065″ per axis).

Four additional CFHT exposures on the same nights lacked detector coverage at CKB0801's position and were excluded: `1141462p` and `1141464p` on 14 November 2009 (east of dithered field edge) and `1159036p` and `1159038p` on 9 January 2010 (inside the inter-row CCD gap between `ccd25` and `ccd34`).

### 2019 Subaru HSC (`T09`, 1 position)
Visit `161020` (`HSCA16102000`, `CORR-0161020-096.fits`, CCD 096, `380.0 s HSC-r2`, `PROP-ID o18227`) was located in the public HSCLA `la2020` archive. Its open-shutter UTC midpoint (`2019-01-06T07:12:45.685Z`) was converted from FITS `DATE-AVG` (`TIMESYS = TAI`) to UTC and verified to `0.04 ms` against `(UT-STR + UT-END)/2`.

On this night CKB0801 passed **2.77″** from a bright `r = 17.82` field star (`S0`), causing the automated HSCLA source catalog (`SRC`) to merge it into `S0`'s footprint without deblending. We built an empirical 2D PSF from 25 isolated stars on CCD 096 (`FWHM = 1.15″`) and simultaneously fitted `S0`, CKB0801, and an adjacent `r ≈ 23.0` static neighbor (`S2`), isolating CKB0801 cleanly at **S/N = 36.4** (`r_HSC = 22.97 AB` using `jointcal` ZP `33.735`, consistent with CFHT/PS1 `r ≈ 23.1–23.2` after the −0.23 mag HSC-to-PS1 color/ZP offset). Local PSF-fit reduced χ² is `1.33`, free-Gaussian width ratio is `1.028` relative to the empirical PSF (confirming an unresolved point source), detector-edge distance is `775 px`, and core flagged pixels are `0`. Native-pixel astrometry was tied to 28 Gaia DR3 stars (`RUWE ≤ 1.4`, quadratic LOO RMS `0.0041″ × 0.0027″`), with a conservative `0.025″` wing-subtraction systematic floor folded into the adopted `0.032″` per-axis uncertainty.

Static-sky checks at the exact 2019-01-06 position confirm zero counterpart in Gaia DR3 and zero detection in `S0`-subtracted Pan-STARRS1 static stacks (`g = +0.7σ`, `i = +0.2σ`, `z = 0.0σ`), whereas the equally bright static neighbor `S2` on the opposite side of `S0` is cleanly detected in PS1 `r (+6.8σ)`, `i (+10.8σ)`, and `z (+14.8σ)`.

| Instrument & filter | Exposures | Median AB magnitude | Scatter / note |
| --- | ---: | ---: | --- |
| CFHT `r.MP9601` | 8 | 23.12 | Range 23.02–23.35 (1σ = 0.11); `Hᵣ ≈ 6.3` at `r = 48.7 AU`, `Δ = 47.7 AU` (zero-phase approx.) |
| CFHT `g.MP9401` | 8 | 23.95 | Range 23.86–24.05 (1σ = 0.07); `g − r = +0.83 AB` |
| Subaru `HSC-r2` | 1 | 22.97 | `jointcal` AB ZP 33.735 (−0.23 ± 0.05 mag vs PS1 `r`) |

## Independent blind Pan-STARRS1 multi-opposition confirmation (2011–2015)

Because the 2019-01-06 Subaru recovery is a single exposure, we performed a zero-free-parameter blind verification using public Pan-STARRS1 (`F51`) single-epoch warps and static stacks (`STScI MAST`) with **no Subaru data in the search trajectory**.

After static-stack subtraction and uniform quality cuts across `480×480 px` cutouts, 26 unique clean `r+i` warps overlapped CKB0801 across 2009–2015: 7 control warps in `2009/10` (`r`) and **19 blind post-CFHT warps across four separate oppositions** (`2011/12`: 8 `r+i`; `2012/13`: 2 `r`; `2013/14`: 5 `i`; `2014/15`: 4 `i`).

1. **Blind 1D Line-of-Variation (LOV) scan (`2011–2015`, zero Subaru input):** Scanning the 19 blind warps along the 2008–2010 CFHT-only LOV (`z_LOV = −3.0σ .. +3.0σ`, `+z` = WNW) yields pure noise at the old nominal orbit (`z = 0`: `−0.29σ`) and produces a sharp global peak at **`z = +0.750σ` (`SNR = +5.88σ`)**, matching the 2019-01-06 Subaru HSC position (**`z = +0.747σ`**) to **`|Δz| = 0.003σ`**.
2. **Season-by-season & jackknife stability:** At the locked 17-position orbit, every season is positive (`2009/10` control: `+6.59σ`; `2011/12`: `+3.69σ`; `2012/13`: `+4.33σ`; `2013/14`: `+2.10σ`; `2014/15`: `+0.99σ`; all 26 warps combined: **`+7.20σ`**; 19 blind warps combined: **`+5.75σ`**). Seventeen of 19 individual blind warps have positive central SNR (median `+1.40σ`), leave-one-warp-out SNR stays **`+4.57σ..+6.22σ`**, leave-one-season-out stays **`+3.42σ..+5.67σ`**, and 36 off-position blank-sky null controls give `−0.21 ± 1.05σ` (max `+1.94σ`).

All Pan-STARRS1 shift-and-stack measurements are supporting verification only and excluded from the astrometric fit and ADES files.

## How well do omitted nights and oppositions agree?

| Omitted date | Positions | Prediction error (RMS) | Along-track / perp | Formal 1σ ellipse |
| --- | ---: | ---: | --- | --- |
| 6 January 2019 (9.0-yr blind forward) | 1 | 39.07″ | −39.07″ (−0.75σ) / +0.046″ (+0.26σ) | 52.32″ × 0.176″ |
| 2 November 2008 (whole Opp 1) | 8 | 2.95″ | +2.95″ (+0.68σ) / +0.016″ (+1.36σ) | 4.35″ × 0.012″ |
| 14 November 2009 | 2 | 0.051″ | −0.039″ / −0.015″ | 0.030″ × 0.009″ |
| 13 December 2009 | 4 | 0.032″ | +0.015″ / +0.009″ | 0.019″ × 0.011″ |
| 9 January 2010 | 2 | 0.038″ | −0.031″ / −0.012″ | 0.047″ × 0.011″ |

These retrospective tests use the four published PSV files. In the CFHT-only baseline (`cfht_2009_2010_only_predict_2008`), fitting only the 55.9-day 2009–2010 arc predicts the 2 November 2008 23.2-minute motion as **0.533″** versus **0.562″** measured (the full 17-position fit also gives **0.533″**).

## Archival search scope and winter 2026–2027 follow-up

An archival footprint sweep across 1998–2026 checked CADC (`CFHT`, `Subaru ≤ 2016`, `Gemini`, `HST`, `JWST`), ESO TAP, NERSC Legacy Surveys DR10 (`1,580` DECam CCDs), all public HSCLA releases (`la2014`, `la2016`, `la2020`), Pan-STARRS1 DR2, and MPC ITF (`8.96M` lines):

- **Other public archival hits:** None outside the 2008–2010 CFHT visits, 2009–2015 PS1 warps, and 2019-01-06 Subaru HSC frame.
- **Proprietary May 2026 CFHT hits:** Two MegaPrime `250 s r` exposures (`3319760` on 13 May 2026 and `3319968` on 15 May 2026) intersect the locked orbit and release publicly on **31 August 2027**.
- **Unchecked archives:** SMOKA (`smoka.nao.ac.jp`, holding `HSCA16174800` on 8 January 2019—48 h after `161020`—plus 2020–2021 HSC visits) timed out on 13–14 December 2026 and remains unchecked; non-DR10 NOIRLab DECam `VR` and KPNO Mosaic1.1 exposures in the wider SSOIS corridor also remain unchecked.

Near winter 2026–2027 opposition on **10 January 2027 at 06:00 UTC**, the 17-position fit predicts for Vera C. Rubin Observatory (`X05`): **RA 116.418391°, Dec +21.863012°** (`Δ = 47.72 AU`, `b = +21.3°`, expected motion **2.75″/hr** at PA 279.5°, `r ≈ 23.1`), with a formal 1σ uncertainty ellipse of **0.48″ × 0.06″** at PA 103.5° (down 385× from 184.1″ in the two-opposition fit). The five-day [planning table](ephemeris_2026_2027.csv) covers 15 November 2026 to 15 March 2027.

## Credits and archive references

- Canadian Astronomy Data Centre (CADC) / CFHT MegaPrime archival observations of ZwCl 0628: runs `08BC04`, `09BC09`, and `10AC11` (PI Henk Hoekstra; FITS `OBSERVER: QSO Team`). Based on observations obtained with MegaPrime/MegaCam, a joint project of CFHT and CEA/DAPNIA, at the Canada-France-Hawaii Telescope operated by the National Research Council of Canada, the Institut National des Science de l'Univers of the Centre National de la Recherche Scientifique of France, and the University of Hawaii.
- Subaru Telescope / Hyper Suprime-Cam Legacy Archive (`la2020`): program `o18227` (FITS `OBSERVER: Sheppard,Tholen,Trujillo`), operated by the National Astronomical Observatory of Japan (NAOJ).
- Pan-STARRS1 Surveys (`PS1` DR2, STScI MAST) supplied supporting shift-and-stack warps and static control stacks.
- ESA Gaia DR3 supplied the astrometric reference catalogue.

See [catalogue checks and limitations](catalogue_checks.md) for the scope of the identification search.
