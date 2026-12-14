# Verifying CKB0801

Twenty single-exposure positions on eight nights span **five oppositions and 12.26 years**. The first CFHT position is at Galactic l = 188.34°, b = +6.66°. The three DECam images were located with the earlier CFHT and Subaru orbit. The December pair measures motion between nights. February supplies a single position. Pan-STARRS1 (PS1) contributes no astrometry to the orbit.

## Reproduce the orbit

Use Python 3.11 or later and run these commands from the repository root in a separate copy. Astropy may fetch JPL DE440s. The verifier uses the packaged IERS table for Earth orientation, including predictions for the follow-up dates.

```sh
python3 -m pip install -r findings/code/ckb0801/requirements.txt
python3 findings/code/ckb0801/verify_ckb0801_orbit.py
```

The verifier writes [orbital results](results_ckb0801_orbit.json) and the [planning ephemeris](ephemeris_2026_2027.csv). It starts from the six ADES 2022 files below. The image checks and [catalogue comparisons](catalogue_checks.md) are separate. These are review drafts. Single-position nights, observer credit, program codes, block grouping and photometric reporting remain subject to SARC review.

| Data set | UTC dates | Positions |
|---|---|---:|
| [CFHT 568, 08BC04](astrometry_568_08BC04.psv) | 2 Nov 2008 | 8 |
| [CFHT 568, 09BC09](astrometry_568_09BC09.psv) | 14 Nov 2009 | 2 |
| [CFHT 568, 10AC11](astrometry_568_10AC11.psv) | 13 Dec 2009 and 9 Jan 2010 | 4 + 2 |
| [Subaru T09, o18227](astrometry_T09_o18227.psv) | 6 Jan 2019 | 1 |
| [CTIO DECam W84, 2019B-0323](astrometry_W84_2019B-0323.psv) | 9 and 10 Dec 2019 | 1 + 1 |
| [CTIO DECam W84, 2021A-0149](astrometry_W84_2021A-0149.psv) | 7 Feb 2021 | 1 |

### Orbit and sensitivity

The [integrator](orbit_de440_8planet.py) uses the Sun and eight planets with JPL DE440s, observatory positions and iterative light-time correction. The 20-position arc is 4,479.51 days. The two-dimensional RMS is **0.0614″** (0.0331″ east, 0.0517″ north). The largest residual is 0.1320″. The fit gives χ² = **30.48 for 34 degrees of freedom** (reduced χ² = 0.897).

| Barycentric element | Value and formal 1σ |
|---|---|
| Semimajor axis | 45.31112 ± 0.00089 AU |
| Eccentricity | 0.076007 ± 0.000016 |
| Perihelion | 41.8672 ± 0.0015 AU |
| Aphelion | 48.75509 ± 0.00025 AU |
| Inclination | 3.24264° ± 0.00004° |
| Osculating period | 304.807 ± 0.009 Julian years |

The epoch is JD 2455178.650469 TDB in the J2000 ecliptic frame. The viewer uses heliocentric elements at the same epoch. The period is 2π√(a³/μ) divided by 365.25 for μ in AU³/day², using the same mass parameter as the corresponding elements. The low inclination and eccentricity are consistent with the classical belt region. No formal dynamical classification has been attempted.

The formal covariance assumes a correct linkage and independent astrometric errors. The verifier retains the earlier 17- and 19-position states. The table shows how the result changes with the weights. The last column gives the formal major semiaxis on 10 January 2027 at 06:00 UTC from X05.

| Astrometry and per-axis errors | a (AU) | 2D RMS | Forecast 1σ |
|---|---:|---:|---:|
| 19 through December 2019 | 45.31098 | 0.0591″ | 0.385″ |
| 20 with February at 0.100″ | 45.31112 | 0.0614″ | 0.337″ |
| 20 with February at 0.200″ | 45.31103 | 0.0622″ | 0.371″ |
| 20 with uniform 0.080″ errors | 45.31191 | 0.0601″ | 0.490″ |

### Tests with positions left out

| Fit inputs | Withheld measurements | Radial separation or RMS |
|---|---|---:|
| 16 CFHT + Subaru | December 2019 pair | 0.0608″ |
| 16 CFHT + Subaru | February 2021 | 0.1192″ |
| 16 CFHT + Subaru + December pair | February 2021 | **0.1097″** |
| 16 CFHT + December pair | February 2021 | 0.1044″ |
| 16 CFHT + December pair | Subaru | 0.0138″ |
| 16 CFHT + all three DECam | Subaru | **0.0287″** |
| 16 CFHT + Subaru + February | December pair | 0.0594″ |
| 16 CFHT + February | Subaru, December pair evaluated separately | 0.0746″, 0.0969″ |
| All except 2 November 2008 | 8 CFHT positions | 0.0825″ |
| All except one later CFHT night | 14 Nov, 13 Dec, 9 Jan in turn | 0.0418″, 0.0329″, 0.0384″ |

The original orbit guided the archive search and starting pixels. For each test the withheld astrometry is excluded from that fit. Over 23.95 h in December the 17-position orbit predicts a displacement of 54.760″. The measured displacement is 54.779″. The two individual residuals are 0.064″ and 0.058″. Selection and fitting share the same images, so the tests assess consistency conditional on that selection.

**February before fitting.** At the W84 midpoint the 19-position orbit predicts (109.28918977°, +23.23156916°) with formal semiaxes 0.0638″ × 0.0322″ at PA 101.2°. The measured minus predicted vector is (+0.0739″ east, +0.0811″ north). We add the measurement variance (0.100″)² to both diagonal entries of the prediction covariance in east and north. The resulting two-dimensional Mahalanobis distance is 1.01. This tests consistency under the error model. The chance coincidence rate remains unknown. The in-fit residual is 0.0942″. For historical compatibility, JSON keys `along_track` and `perp` project the mean vector onto prediction ellipse axes, with ratios that omit measurement error.

## How the positions were measured

[positions_unified.csv](positions_unified.csv) lists exposure identifiers, timing, detector, file hash prefixes, plate diagnostics, 20-position residuals and per-frame photometry.

**CFHT MegaPrime (568).** UTC midpoints use `MJDATE` plus half the shutter exposure. Each native Elixir image was measured with a Gaussian centroid at a width inferred from stars. A quadratic plate used 36–203 Gaia DR3 stars per CCD, propagated with proper motion. The leave-one-out RMS is 0.004″–0.016″ per axis and the systematic floor is 0.015″. The first-to-last motion on 2 November 2008 is 0.562″ (0.551″ west, 0.113″ south) in 23.21 minutes. The two displayed exposures are 14.18 minutes apart and differ by 0.422″. On 14 November 2009 exposures `1141462p` and `1141464p` missed the field. On 9 January 2010 the position fell in the gap between ccd25 and ccd34 for `1159036p` and `1159038p`.

**Subaru HSC (T09).** SSOIS lists `HSCA16102000` for visit 161020. The measured detector is CCD 096, HSCLA `la2020` file `CORR-0161020-096.fits`, FITS `FRAMEID=HSCA16102056` and `EXP-ID=HSCE00161020`. For this 380 s HSC-r2 exposure the TAI `DATE-AVG` converts to `2019-01-06T07:12:45.685Z`, within 0.04 ms of the shutter midpoint. A simultaneous three-source empirical PSF fit using 25 PSF stars separates the candidate 2.70″ from an r ≈ 17.8 star. S/N is 36.4, the width ratio is 1.028 and the local mean squared normalized residual is 1.33. A 28-star Gaia DR3 plate gives leave-one-out RMS of 0.0041″ × 0.0027″. The adopted error of 0.032″ includes a 0.025″ bright-star floor. Rebuilding the PSF from 12 disjoint stars shifts the centroid by 0.027″ at S/N 33.6. Static PS1 images show no compelling persistent counterpart.

**CTIO DECam (W84), December 2019.** Two 200 s i-band InstCal exposures (V4.8.2a, 2019B-0323) were retrieved via NOIRLab Astro Data Lab together with their masks and weight maps. Midpoints from `MJD-OBS` plus half the exposure agree with the reported start/end averages to 0.008 ms. The two local Gaia DR3 plates use proper motions and constant offsets. Switching to affine plates shifts the target by 0.009″ and 0.003″. The 9 December detection lies 6.5 pixels from the flagged edge and its Gaussian width is 0.76 times the stellar value. The central 11 × 11 masks are clear. The following night's source is well inside S13.

| Quantity | 9 Dec 2019 | 10 Dec 2019 |
|---|---:|---:|
| InstCal file | `c4d_191209_070445_ooi_i_v1.fits.fz[ext45]` | `c4d_191210_070129_ooi_i_v1.fits.fz[ext24]` |
| Exposure / CCD | 915747 / N14 | 916042 / S13 |
| Gaia DR3 / PSF stars | 14 / 14 | 24 / 18 |
| Leave-one-out RMS east × north | 0.0037″ × 0.0144″ | 0.0058″ × 0.0132″ |
| Adopted per axis including systematic floor | 0.070″ (floor 0.035″) | 0.080″ (floor 0.025″) |
| Empirical PSF S/N | 9.00 | 7.73 |
| PSF reduced χ² using local sky variance and 117 dof | 1.060 | 0.756 |
| PS1 DR2 stars / aperture correction | 14 / −0.153 mag | 24 / −0.168 mag |
| PS1-calibrated i (AB) | 22.51 ± 0.12 | 22.51 ± 0.14 |
| Using header zeropoint | 22.68 | 22.72 |
| Aperture score at same sky position on opposite night | +1.69 | +0.33 |

The opposite-night controls match filter and exposure time. The PS1 calibration matches `raMean`, `decMean`, `iMeanPSFMag` and `iMeanPSFMagErr` to the final plate samples and uses stellar four-to-eight-pixel aperture corrections. A 1 March 2019 stacked VR tile (2018B-0122, tile33) fell in a gap and was excluded.

### DECam on 7 February 2021

An 89 s i exposure (964158, 2021A-0149, S31, InstCal V5.1) began at 02:38:20.287 UTC. Its midpoint is **02:39:04.787 UTC**. The start plus half the exposure and the mean of the MJD endpoints agree within 0.02 ms. The calibrated centroid is **RA 109.2892121°, Dec +23.2315917°** at zero-based S31 (695.78, 3558.38), about 535 pixels from the boundary. All 6,561 local mask pixels are clear and their weights are finite and positive.

The plate uses 82 Gaia DR3 stars propagated with proper motion and parallax. The radial leave-one-out RMS is 0.0178″. Splitting the plate sample gives shifts below 0.003″. The empirical PSF uses 75 stars. Its weighted fit includes a planar background and a free centroid. The fitted S/N is **9.56**, with reduced χ² = 1.22. A filter at the 17-position prediction gives **9.28** using local scaled median absolute deviation (MAD). Background samples overlap. Scores describe the local image and are not search-wide significances.

| Check on the same exposure | Result |
|---|---|
| Disjoint halves of the stellar PSF sample | Centroid moves ≤0.0012″ |
| Uniform weights / column sky subtraction | 0.0028″ / 0.0052″ shifts |
| Remove brightest central pixel | S/N 8.77, shift 0.014″ |
| Fit within 5 instead of 8 pixels | S/N 8.22, shift 0.059″ |
| Free circular Gaussian | FWHM 1.14 ± 0.12″, field stars 1.03″, centroid shift 0.0245″ |
| Nine initial centroids on a 3 × 3 grid | Maximum change 0.00012″ or less |
| Fixed filter using same columns / column sky subtraction | 9.54 / 9.11 |

We injected 240 sources of the fitted brightness on local image patches using alternating half-sample PSFs. Patches containing excursions above six scaled MADs were excluded. The 68th and 95th percentiles of radial error were 0.086″ and 0.144″. The robust detector-axis scatters were 0.053″ and 0.047″. These tests use the same parent PSF sample and estimate centroid repeatability on relatively clear sky. They cannot establish a false-positive rate. We adopt **0.100″ per axis** to allow for the roughly 0.060″ fit error, the 0.059″ change with fitting radius, plate scatter and possible residual systematics. The sensitivity table doubles this error.

With 77 local PS1 DR2 stars the eight-pixel aperture zeropoint is 30.146 (scaled MAD 0.038 mag). The four-pixel correction is −0.172 mag. The adopted **i = 22.53 ± 0.14 AB** includes a 0.05 mag allowance added in quadrature to the larger of the aperture, fixed-filter and injection noise estimates. Three- and five-pixel apertures give 22.51 and 22.71. The fitted PSF flux and the header-calibrated four-pixel aperture each give 22.46. No magnitude enters the orbit.

### Controls at the February coordinates

The nearest PS1 DR2 stack entry is 4.16″ away. The scores below use local empirical PSFs, a planar background and scaled MADs. The comparison frames were registered using local PS1 stars. Approximate 5σ limits are based on those same stars. In particular the static i image has limited depth near the measured brightness. A faint or variable contaminant remains possible.

| Control | Score at February sky position | Approximate depth |
|---|---:|---:|
| PS1 static i | +0.27 | i ≈ 22.49 |
| PS1 static r | −0.69 | r ≈ 23.17 |
| 17 Mar 2020, DECam r, 77 s, S31, exposure 943677 | +0.48 | r ≈ 23.16 |

The March 2020 frame also gives −0.43 at the February **detector pixel**, a different location on the sky. The [comparison figure](../../assets/ckb0801/ckb0801_5opp_checks.webp) pairs February with the static PS1 i stack. The viewer also shows the March 2020 control. Display panels are reprojected, smoothed with a Gaussian of σ = 1.05 pixels and scaled to their local backgrounds. Measurements use the native unsmoothed pixels.

### Replay the February pixels

Use the original files below in one directory, preserving FITS names. NOIRLab links use archive MD5 identifiers. The measurements used the S31 portion of each product. The saved SHA-256 values in [february_2021.json](february_2021.json) refer to the local extracts. Full mosaics will have different hashes.

| NOIRLab product | Extension |
|---|---|
| [c4d_210207_023820_ooi_i_v1.fits.fz](https://astroarchive.noirlab.edu/api/retrieve/0e0def55a4e5bf75ed0fc71ba60a4966/) | S31, HDU 3 |
| [c4d_210207_023820_ood_i_v1.fits.fz](https://astroarchive.noirlab.edu/api/retrieve/a0df5d818373fdae22766e443862fd8e/) | Quality mask |
| [c4d_210207_023820_oow_i_v1.fits.fz](https://astroarchive.noirlab.edu/api/retrieve/d7688628038bae2a7e571b2d954df363/) | Weight map |
| [c4d_200317_022726_ooi_r_v1.fits.fz](https://astroarchive.noirlab.edu/api/retrieve/53f11a446f8e92d57b0fd5f046ef1466/) | S31 off-date control |

Save the [PS1 reference stars](https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv?ra=109.29&dec=23.23&radius=0.085&nDetections.gt=3&iMeanPSFMag.gte=15&iMeanPSFMag.lte=21&columns=%5BobjID%2CraMean%2CdecMean%2CgMeanPSFMag%2CrMeanPSFMag%2CiMeanPSFMag%2CiMeanPSFMagErr%2CiMeanKronMag%5D&pagesize=5000) as `ps1_2021.csv` and the [stack entries](https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/stack.csv?ra=109.289&dec=23.232&radius=0.006&columns=%5BobjID%2CraStack%2CdecStack%2CiPSFMag%2CiPSFMagErr%2CrPSFMag%2CrPSFMagErr%2CprimaryDetection%5D) as `ps1_faint_stack.csv`. Save the [static i](https://ps1images.stsci.edu/cgi-bin/fitscut.cgi?ra=109.29&dec=23.23&red=%2Frings.v3.skycell%2F1790%2F089%2Frings.v3.skycell.1790.089.stk.i.unconv.fits&size=320&format=fits) and [static r](https://ps1images.stsci.edu/cgi-bin/fitscut.cgi?ra=109.29&dec=23.23&red=%2Frings.v3.skycell%2F1790%2F089%2Frings.v3.skycell.1790.089.stk.r.unconv.fits&size=320&format=fits) FITS files as `ps1_2102_i.fits` and `ps1_2102_r.fits`. At the [GAVO TAP service](https://dc.g-vo.org/tap), export the following query as `gaia_2021.csv`.

```sql
SELECT source_id,ra,dec,pmra,pmdec,phot_g_mean_mag,
       phot_bp_mean_mag - phot_rp_mean_mag AS bp_rp,ruwe,parallax
FROM gaia.dr3lite
WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',109.29,23.23,0.085))
  AND phot_g_mean_mag BETWEEN 14.5 AND 21.0
```

```sh
python3 findings/code/ckb0801/check_decam_2021.py DIRECTORY --json measurement.json
python3 findings/code/ckb0801/check_controls_2021.py DIRECTORY
```

The first command reads the three February products and the Gaia and PS1 mean tables. The second uses the March 2020 image, static PS1 images and PS1 tables. The scripts also accept the cropped names recorded in the JSON file. The primary arrays use zero-based NumPy slices `[2843:4094, 0:1412]` for the science image and `[3518:3599, 656:737]` for its mask and weight. The 2020 control uses `[2922:4094, 35:1466]`. Crop origins are subtracted from the WCS reference pixel.

### Brightness and size

CFHT medians are r = 23.12 AB and g = 23.95 AB from eight exposures each (g − r = +0.83 AB). Hᵣ ≈ 6.3 (6.29) uses zero phase at 48.72 AU from the Sun and 47.75 AU from Earth. Using CFHT MegaCam solar AB magnitudes from [Willmer (2018)](https://mips.as.arizona.edu/~cnaw/sun.html) (m_☉,r = −26.94 AB, solar g − r ≈ 0.40), the illustrative effective diameter D = 2 AU · 10^[0.2(m_☉,r − Hᵣ)] / √pᵣ is 338, 195 and 151 km for r-band geometric albedos pᵣ = 0.04, 0.12 and 0.20, respectively. Albedo and size remain unconstrained without thermal or occultation measurements. Subaru `HSC-r2` gives 22.97 AB (adopted zero point 33.735).

## Targeted Pan-STARRS1 check

The earlier three-opposition version ([ckb0801_link_checks.webp](../../assets/ckb0801/ckb0801_link_checks.webp)) evaluated a targeted shift-and-stack of 19 Pan-STARRS1 r and i warps from **11 September 2011 to 3 December 2014** (guided by the 17-position orbit, with all stacks excluded from the astrometry). Using corrected TAI midpoints at the 17-position state gives a **local central score of 5.78** (17 of 19 positive). Omitting a warp gives 4.45–6.33 and omitting a season gives 3.38–5.58. On the common subset of 14 warps, z = 0 gives −0.34 and z = +0.75 gives +6.36. The 36 local offsets have a mean of −0.15 (standard deviation 0.93, maximum +1.50). [results_ckb0801_orbit.json](results_ckb0801_orbit.json) preserves the `three_opp_17_primary` state so [check_ps1_stack.py](check_ps1_stack.py) replays the tabulated [ps1_warps.csv](ps1_warps.csv), [ps1_scan.csv](ps1_scan.csv) and [ps1_offsets.csv](ps1_offsets.csv) checks directly.

### Replay the PS1 scores

1. Obtain the 19 warp and static FITS cutouts from [MAST PS1](https://ps1images.stsci.edu/cgi-bin/ps1cutouts) using [ps1_warps.csv](ps1_warps.csv) (`https://ps1images.stsci.edu/cgi-bin/fitscut.cgi`, `size=480`, `format=fits`, saved as `warp01.fits`/`static01.fits` through `warp19.fits`/`static19.fits`).
2. Run `python3 findings/code/ckb0801/check_ps1_stack.py DIRECTORY`.


## Further checks and follow-up

Archive footprints suggest two useful checks on the February recovery. The 61 s i exposure `c4d_210207_024017` is 103 s later with only about 0.067″ of expected motion. The 135 s exposure `c4d_210121_042402` would provide a much longer baseline. Neither has a verified source measurement. The 8 January 2019 Subaru visit `HSCA16174800` still needs a detector-coverage check. Two May 2026 CFHT pointings (3319760 and 3319968) may also merit review upon release.

The [planning table](ephemeris_2026_2027.csv) spans 15 November 2026 to 15 March 2027 at five-day intervals with 10 January added. On **10 January 2027 at 06:00 UTC** from X05 the prediction is RA 116.418437°, Dec +21.863007° with formal 1σ semiaxes 0.337″ × 0.047″ at PA 103.5°. Its use assumes the linkage and error model hold.

## Credits and archive references

- Canadian Astronomy Data Centre (CADC) / CFHT MegaPrime archival observations of ZwCl 0628 from runs `08BC04`, `09BC09` and `10AC11` (PI Henk Hoekstra, FITS `OBSERVER: QSO Team`). Based on observations obtained with MegaPrime/MegaCam, a joint project of CFHT and CEA/DAPNIA, at the Canada-France-Hawaii Telescope operated by the National Research Council of Canada, the Institut National des Sciences de l'Univers of the Centre National de la Recherche Scientifique of France, and the University of Hawaii.
- Subaru Telescope / Hyper Suprime-Cam Legacy Archive (`la2020`), program `o18227` (FITS `OBSERVER: Sheppard,Tholen,Trujillo`), operated by the National Astronomical Observatory of Japan (NAOJ).
- Cerro Tololo Inter-American Observatory (CTIO) / Víctor M. Blanco 4-m Telescope Dark Energy Camera (DECam), archival program `2019B-0323` (PI Alfredo Zenteno, FITS `OBSERVER: Alfredo Zenteno` on 9 Dec 2019 and `Agustin Diaz, Zenteno` on 10 Dec 2019), retrieved via the NSF NOIRLab Astro Data Lab SIA and cutout services.
- Blanco DECam program [2021A-0149](https://lss.fnal.gov/archive/2022/pub/fermilab-pub-22-209-ldrd-ppd.pdf#page=16) (PI Alfredo Zenteno, FITS OBSERVER Zenteno) and control program 2020A-0399 (FITS OBSERVER Alfredo Zenteno) via the NOIRLab Astro Data Archive.
- Pan-STARRS1 Surveys (`PS1` DR2, STScI MAST) supplied supporting shift-and-stack warps, static controls and local `i`-band photometric reference stars.
- ESA Gaia DR3 (accessed via CDS/CfA VizieR `I/355/gaiadr3` for December and via GAVO for February) supplied the astrometric reference catalogue.

See [catalogue checks and limitations](catalogue_checks.md) for the scope of the identification search.
