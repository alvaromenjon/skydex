# Verifying CKB0801

**26 single-exposure measurements on 12 nights span five oppositions and 12.26 years.** The primary solution uses 16 CFHT, one Subaru and nine DECam positions. A second fit removes all three March 2020 positions to test how much they affect the orbit. Both fits include the two new 2021 measurements. The original 20-position solution remains available for comparison.

## Reproduce the orbit

Use Python 3.11 or later. Run the following from the repository root in a separate copy. Astropy may fetch JPL DE440s. The packaged IERS table must cover the end of the planning interval in March 2027.

```sh
python3 -m pip install -r findings/code/ckb0801/requirements.txt
python3 findings/code/ckb0801/verify_ckb0801_orbit.py
```

The [verifier](verify_ckb0801_orbit.py) reads nine ADES 2022 files and writes the [orbital results](results_ckb0801_orbit.json) and [planning ephemeris](ephemeris_2026_2027.csv). No image downloads are needed for this step. The image tests and [catalogue comparisons](catalogue_checks.md) are separate. These are review files. Before an MPC submission, confirm archival submitter verification, observer credits, program codes, block grouping, photometry and the treatment of single-position nights with the MPC.

| Program | UTC dates | Positions |
|---|---|---:|
| [CFHT 568, 08BC04](astrometry_568_08BC04.psv) | 2 Nov 2008 | 8 |
| [CFHT 568, 09BC09](astrometry_568_09BC09.psv) | 14 Nov 2009 | 2 |
| [CFHT 568, 10AC11](astrometry_568_10AC11.psv) | 13 Dec 2009 and 9 Jan 2010 | 4 + 2 |
| [Subaru T09, o18227](astrometry_T09_o18227.psv) | 6 Jan 2019 | 1 |
| [DECam W84, 2019B-0323](astrometry_W84_2019B-0323.psv) | 9 and 10 Dec 2019 | 1 + 1 |
| [DECam W84, 2018B-0122](astrometry_W84_2018B-0122.psv) | 4 Jan 2020 | 1 |
| [DECam W84, 2020A-0399](astrometry_W84_2020A-0399.psv) | 14 and 17 Mar 2020 | 1 + 2 |
| [DECam W84, 2020B-0241](astrometry_W84_2020B-0241.psv) | 21 Jan 2021 | 1 |
| [DECam W84, 2021A-0149](astrometry_W84_2021A-0149.psv) | 7 Feb 2021 | 2 |

### Orbit and sensitivity

The [integrator](orbit_de440_8planet.py) uses the Sun and eight planets with JPL DE440s, observatory positions and iterative light-time correction. The 4,479.51-day fit gives **0.0808″** two-dimensional RMS (0.0473″ east, 0.0655″ north) and 0.1590″ maximum residual. The primary χ² is **36.96 for 46 degrees of freedom** (reduced χ² = 0.804).

| Barycentric element | Value and formal 1σ |
|---|---|
| Semimajor axis | 45.31159 ± 0.00084 AU |
| Eccentricity | 0.075998 ± 0.000015 |
| Perihelion | 41.8680 ± 0.0014 AU |
| Aphelion | 48.75517 ± 0.00024 AU |
| Inclination | 3.24265° ± 0.00003° |
| Osculating period | 304.811 ± 0.008 Julian years |

The epoch is 13 December 2009 (JD 2455178.650469 TDB) in the J2000 ecliptic frame. The viewer uses heliocentric elements at the same epoch. The period is 2π√(a³/μ) divided by 365.25 for μ in AU³/day², using the mass parameter for the corresponding frame. The low inclination and eccentricity are consistent with the classical belt region. Dynamical classification would require longer integrations.

**How much does March matter?** The 23-position comparison on ten nights retains 4 January 2020 and all three 2021 detections. Adding March changes the semimajor axis by +0.00018 AU. Giving 14 March its original weight or removing the night altogether changes the primary value by less than 0.00007 AU. In the equal-weight stress test the shift is larger, +0.00194 AU. All formal errors assume the linkage is correct and omit shared calibration errors, including those within a night. The last column is the formal major semiaxis on 10 January 2027 at 06:00 UTC from X05.

| Fit | a (AU) | 2D RMS | χ² / dof | Forecast 1σ |
|---|---:|---:|---:|---:|
| Original 20 | 45.31112 | 0.0614″ | 30.48 / 34 | 0.337″ |
| **23 without March 2020** | **45.31141 ± 0.00086** | **0.0737″** | **34.36 / 40** | **0.299″** |
| 26 with 14 March at 0.130″ | 45.31166 | 0.0800″ | 37.65 / 46 | 0.296″ |
| **26 primary, 14 March at 0.260″** | **45.31159 ± 0.00084** | **0.0808″** | **36.96 / 46** | **0.297″** |
| 26 with uniform 0.080″ errors | 45.31353 | 0.0742″ | 22.39 / 46 | 0.396″ |

Use `five_opp_26_primary` for the viewer and forecast and `five_opp_23_no_march` for the comparison. The earlier keys `three_opp_17_primary`, `four_opp_19_primary` and `five_opp_20_primary` preserve the selection and comparison orbits. These subsets exclude later additions even when the new exposure is chronologically earlier.

### Predictions with data withheld

| Training data | Withheld measurements in UTC order | Separation or group RMS |
|---|---|---:|
| 16 CFHT + Subaru | December 2019 pair | 0.0608″ RMS |
| 16 CFHT + Subaru | 7 Feb 2021, 89 s | 0.1192″ |
| Same 17 + December pair | 21 Jan, 7 Feb 2021 (89 s, 61 s) | 0.177″, 0.110″, 0.204″ |
| Original 20 | 4 Jan, 14 Mar and 17 Mar 2020 (i, r) | 0.067″, 0.153″, 0.188″, 0.080″ |
| 23 excluding March 2020 | 14 Mar r, 17 Mar i and r | **0.135″, 0.168″, 0.083″** |
| 20 excluding Dec 2019–Mar 2020 | All six fourth-opposition exposures | 0.1034″ RMS, 0.158″ maximum |
| 23 excluding 2021 | All three fifth-opposition exposures | 0.1490″ RMS |
| 16 CFHT + December pair | Subaru | 0.0138″ |
| 16 CFHT + all nine DECam | Subaru | **0.0405″** |
| All except 14 Mar 2020 | 14 Mar r | 0.1282″ |
| All except 2 Nov 2008 | Eight CFHT positions | 0.0830″ RMS |
| All except each later CFHT night in turn | 14 Nov, 13 Dec, 9 Jan | 0.0342″, 0.0364″, 0.0540″ RMS |

The search was targeted. The original CFHT and Subaru solution guided field selection for the December and 2021 images. The 20-position solution located the additional 2020 images. Withholding data tests prediction conditional on that selection. It cannot establish a search-wide false-match probability. The JSON gives UTC times, east and north residuals and radial separations for every omitted group. The historical `along_track` and `perp` keys project onto the prediction ellipse axes at the middle exposure. Their ratios exclude measurement error. For single positions the Mahalanobis distance includes both measurement and prediction covariance.

Over 23.95 h in December the 17-position orbit predicts a displacement of 54.760″ and the measured span is 54.779″. For the original 89 s February exposure the 19-position prediction misses by (+0.0739″ east, +0.0811″ north), a combined two-dimensional Mahalanobis distance of 1.01. The in-fit residual for this exposure is now 0.0869″.

## How the positions were measured

[positions_unified.csv](positions_unified.csv) gives exposure identifiers, timing, detector, file hash prefixes, plate diagnostics, 26-position residuals and available photometry. Blank entries indicate unavailable or unadopted diagnostics. For the six new rows the detector-axis errors were projected onto east and north using the local plate Jacobian with diagonal input covariance. Their `edge_px` is the distance from the centroid to the outermost detector pixel center. Hash prefixes refer to the compressed detector extracts for the new 2020 data and the extracted science arrays for the new 2021 data. The astrometry in the PSV files is rounded to seven decimal places in degrees. The extra digits in the replay products are for numerical checks.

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

The opposite-night controls match filter and exposure time. The header and PS1 calibrations differ by 0.17–0.21 mag. The table gives measurement errors and this additional calibration uncertainty should be considered separately. The PS1 calibration matches `raMean`, `decMean`, `iMeanPSFMag` and `iMeanPSFMagErr` to the final plate samples and uses stellar four-to-eight-pixel aperture corrections. A 1 March 2019 stacked VR tile (2018B-0122, tile33) fell in a gap and was excluded.

### Six additional DECam positions

[View all six exposures, comparison fields and differences](../../assets/ckb0801/ckb0801_decam_recoveries.webp). Each triplet is centered on the historical 20-position prediction. The image sequence uses 20″ fields with a display smoothing of 1.05 pixels. The comparison panels show 10.4″ fields after matching the two stellar profiles. All measurements use unsmoothed detector pixels.

| Exposure / CCD | Filter and duration | Gaia stars | Fixed score | Fitted S/N | Same-filter control | Difference score | Adopted σ per axis |
|---|---|---:|---:|---:|---|---:|---:|
| 924445 / N20 | VR 150 s | 59 | 13.36 | 15.87 | 829119 / N20 | 13.16 | 0.080″ |
| 942564 / S15 | r 83 s | 115 | 6.55 | 7.16 | 943673 / S12 | 6.76 | 0.260″ |
| 943667 / S12 | i 124 s | 109 | 6.02 | 6.84 | 916042 / S15 | 4.76 | 0.120″ |
| 943673 / S12 | r 82 s | 120 | 6.61 | 7.46 | 942564 / S15 | 5.00 | 0.120″ |
| 958285 / N28 | i 135 s | 104 | 5.89 | 8.77 after subtraction | 915747 / N20 | 7.14 | 0.150″ |
| 964159 / N16 | i 61 s | 90 | 6.69 | 7.49 | 958285 / N27 | 4.90 | 0.120″ |
| 928882 / S13 | z 60 s | 74 | 4.75 | 5.32 | 942265 / S18 | 3.47 | Excluded |

Fixed scores use the uncorrected science image and the 20-position predictions for 2020 or the 17-position predictions for 2021. The PSF fits allow free centroids and a planar background. For each same-filter comparison, the registered images were convolved with each other's stellar profiles, scaled using field stars and differenced at the 20-position prediction. The tabulated difference score uses a nine-pixel filter radius and the local scaled MAD. These diagnostics share pixels. They are correlated with each other and with the photometry.

**4 January 2020.** The VR source falls about 22 pixels from the detector edge. The 42 flagged pixels of the 21 × 21 stamp lie outside the eight-pixel fit radius. The same sky in the 2 March 2019 VR exposure gives +0.79. In 240 injections the 68th percentile of radial centroid error was 0.063″.

**14–17 March 2020.** A bright star 8.24″ from the 14 March prediction has a poor profile fit. Masking the side toward the star shifts the target by 0.066″. Subtracting stellar wings shifts it by 0.082″ with all comparison stars and up to 0.137″ with subsets. One subset gives S/N 3.82. The difference-image centroid moves about 0.18″ from the direct measurement. We use the direct fit with twice the initial uncertainty, giving one quarter of its original weight. On 17 March the nearby stars are about 5.2″ away, the largest tested shift is 0.063″, and the r source is 0.79 times the stellar width. The 68th-percentile radial errors in the injection tests are 0.158″, 0.128″ and 0.125″ for the three images in time order. Quiet patches do not capture every local stellar residual.

Over 3.051 days, 14 March r to 17 March i gives 54.011″ measured and 54.056″ predicted. The r-to-r span is 54.280″ versus 54.180″. The two 17 March images are 638 s apart and give a 0.319″ displacement against 0.123″ predicted. The evidence for motion comes from the interval between nights.

**21 January 2021.** Gaia DR3 869333030326251136 lies 4.01″ away. The direct fit gives S/N 6.23. Fitting the star's central six-pixel radius with a profile from 94 other stars and subtracting the wings shifts the target by 0.135″. The corrected fixed score is 7.37. The adopted fit has S/N 8.77. Profiles derived from disjoint halves give 8.90 and 8.67. Masking pixels near the star gives 8.12–8.55.

Artificial sources at the same separation around 20 similar stars gave 159 usable trials out of 160. Subtracting stellar wings reduced the median outward bias from +0.095″ to −0.005″. The corrected 68th and 95th percentiles of radial error are 0.129″ and 0.506″, or 0.117″ and 0.212″ in 146 quieter trials. The long tail and shared pixels between trials limit the interpretation of the provisional 0.150″ error.

**7 February 2021.** The 61 s exposure follows the 89 s exposure by 103.057 s between midpoints. The two centroids differ by 0.200″ compared with 0.067″ expected. They confirm a repeat image on another detector. They do not independently resolve motion. The 61 s fit shifts 0.107″ with a smaller fitting radius, its width is 1.26 times the local stellar value and its direct injection error at the 68th percentile is 0.112″. The 21 January to 7 February (61 s) displacement of 1,009.932″ agrees with the 19-position prediction of 1,009.963″. Even the uncorrected January centroid gives 1,009.827″.

**Excluded measurements.** The single 2 February 2020 z signal weakens after subtraction. Its diagnostics are supplied for inspection and its coordinates enter no orbit. The 30 s g exposures on 14 and 17 March give fixed scores of 2.11 and 2.32. The 21 November 2006 SDSS scan gives a combined g, r, i, z score of 4.31 in a crowded field without resolved motion. None of these images adds an opposition.

### Replay the DECam pixels (December 2019 and 2020–2021)

The [measurement records](decam_recoveries.json) list the NOIRLab URLs under `archive_urls` for the science image, quality mask and weights (`ooi`, `ood`, `oow`) of all eight non-964158 DECam exposures (the two December 2019 exposures `915747` and `916042`, the six 2020–2021 recoveries, and the optional excluded exposure `928882`). Combined with [check_decam_2021.py](check_decam_2021.py) for `964158`, all nine DECam astrometric positions have pixel-level replays from public NOIRLab InstCal products. Save each product under its `input_names` filename in a directory outside the repository. The archive URL ends with the original mosaic MD5. To test a single exposure, download only its three products.

```sh
python3 findings/code/ckb0801/check_decam_recoveries.py DIRECTORY --exposure 915747
python3 findings/code/ckb0801/check_decam_recoveries.py DIRECTORY --exposure 916042
python3 findings/code/ckb0801/check_decam_recoveries.py DIRECTORY --exposure 924445
python3 findings/code/ckb0801/check_decam_recoveries.py DIRECTORY --injections
python3 findings/code/ckb0801/check_decam_recoveries.py DIRECTORY --exposure 928882
```

The [pixel verifier](check_decam_recoveries.py) uses the fitting routines in [check_decam_2021.py](check_decam_2021.py) for the 2020–2021 exposures and replays the original constant-offset empirical PSF reduction (`r_fit = 5`, 11 × 11 mask/weight check, `19 × 19` PSF from up to 18 brightest Gaia DR3 stars) for the December 2019 pair (`915747` and `916042`). It verifies the complete mosaic MD5 or the SHA-256 of the saved primary plus compressed detector HDU for the 2020 extracts. It checks the exposure, detector, filter, UTC midpoint and the mask and weights within the fit. It remeasures the plate from the [selected Gaia DR3 stars](decam_gaia.csv) propagated to mid-exposure, constructs the empirical profile, fits the source and compares with the orbit input to 0.002″. The Gaia list fixes star selection for replay. The 2021 direct profiles include predicted trailing above 0.2 pixel. The corrected 21 January fit uses the local stellar profile after removing the neighbor.

The replay also tests the effect of masking and subtracting the March neighbors. The optional `--injections` run tests 240 direct-fit sources per 2020–2021 exposure and repeats the January 2021 bias test with 160 placements around comparable stars. The measurement records also preserve the alternative stellar profiles, control identifiers, subtraction scores and filter and scale variations. These separate diagnostics use the same images and cannot be counted as independent detections. In particular, the 17 March r comparison for 14 March and its reciprocal reuse the same pair.

### Original DECam exposure 964158 on 7 February 2021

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

We injected 240 sources of the fitted brightness on local image patches using alternating half-sample PSFs. Patches containing excursions above six scaled MADs were excluded. The 68th and 95th percentiles of radial error were 0.086″ and 0.144″. The robust detector-axis scatters were 0.053″ and 0.047″. These tests use the same parent PSF sample and estimate centroid repeatability on relatively clear sky. They cannot establish a false-positive rate. We adopt **0.100″ per axis** to allow for the roughly 0.060″ fit error, the 0.059″ change with fitting radius, plate scatter and possible residual systematics. The same-night pair can share astrometric systematics.

With 77 local PS1 DR2 stars the eight-pixel aperture zeropoint is 30.146 (scaled MAD 0.038 mag). The four-pixel correction is −0.172 mag. The adopted **i = 22.53 ± 0.14 AB** includes a 0.05 mag allowance added in quadrature to the larger of the aperture, fixed-filter and injection noise estimates. Three- and five-pixel apertures give 22.51 and 22.71. The fitted PSF flux and the header-calibrated four-pixel aperture each give 22.46. No magnitude enters the orbit.

### Controls for exposure 964158

The nearest PS1 DR2 stack entry is 4.16″ away. The scores below use local empirical PSFs, a planar background and scaled MADs. The comparison frames were registered using local PS1 stars. Approximate 5σ limits are based on those same stars. In particular the static i image has limited depth near the measured brightness. A faint or variable contaminant remains possible.

| Control | Score at February sky position | Approximate depth |
|---|---:|---:|
| PS1 static i | +0.27 | i ≈ 22.49 |
| PS1 static r | −0.69 | r ≈ 23.17 |
| 17 Mar 2020, DECam r, 77 s, S31, exposure 943677 | +0.48 | r ≈ 23.16 |

Exposure 943677 is a distinct 77 s control on S31, separate from the two March measurements on S12. The March 2020 frame also gives −0.43 at the February **detector pixel**, a different location on the sky. The [comparison figure](../../assets/ckb0801/ckb0801_5opp_checks.webp) pairs February with the static PS1 i stack. The viewer also shows the March 2020 control. These original display panels are reprojected, smoothed with a Gaussian of σ = 1.05 pixels and scaled to their local backgrounds. Measurements use the native unsmoothed pixels.

### Replay exposure 964158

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

The new 2021 four-pixel apertures give approximately i = 22.85 ± 0.22 and 22.72 ± 0.17 AB in time order. These direct aperture checks omit some crowding and calibration errors, especially for January. The corrected January centroid and S/N refer to the star-subtracted fit. The added VR, r and i images from 2020 supply astrometry only. No magnitude contributes to the orbit.

CFHT medians are r = 23.12 AB and g = 23.95 AB from eight exposures each (g − r = +0.83 AB). Direct field-star calibration against Pan-STARRS1 DR2 ([ps1_photometry.json](ps1_photometry.json), 14–139 stars per CCD, zeropoint MAD 0.010–0.027 mag) gives medians `Pr = 23.09` (`22.95–23.28`) and `Pg = 23.90` (`23.81–23.98`, `Pg − Pr = +0.81`), plus `Pi = 22.68 ± 0.17` (44 PS1 stars) for the 61 s February 2021 DECam exposure `964159` alongside `964158` (`22.53 ± 0.14`); the 17 March 2020 DECam frames remain astrometry-only (`943667` `i` is noisy at `23.16 ± 0.29`). Hᵣ ≈ 6.3 (6.29) uses zero phase at 48.72 AU from the Sun and 47.75 AU from Earth. Standard g, r to V transformations (e.g., Lupton 2005 V = r + 0.44(g − r) − 0.02 or Jester et al. 2005) imply V-band H ≈ 6.6–6.7 when phase effects are neglected. Using CFHT MegaCam solar AB magnitudes from [Willmer (2018)](https://mips.as.arizona.edu/~cnaw/sun.html) (m_☉,r = −26.94 AB, solar g − r ≈ 0.40), the illustrative effective diameter D = 2 AU · 10^[0.2(m_☉,r − Hᵣ)] / √pᵣ is 338, 195 and 151 km for r-band geometric albedos pᵣ = 0.04, 0.12 and 0.20, respectively. Albedo and size remain unconstrained without thermal or occultation measurements. Subaru `HSC-r2` gives 22.97 AB (adopted zero point 33.735).

## Targeted Pan-STARRS1 check

The earlier three-opposition version ([ckb0801_link_checks.webp](../../assets/ckb0801/ckb0801_link_checks.webp)) evaluated a targeted shift-and-stack of 19 Pan-STARRS1 r and i warps from **11 September 2011 to 3 December 2014** (guided by the 17-position orbit, with all stacks excluded from the astrometry). Using corrected TAI midpoints at the 17-position state gives a **local central score of 5.78** (17 of 19 positive). Omitting a warp gives 4.45–6.33 and omitting a season gives 3.38–5.58. On the common subset of 14 warps, z = 0 gives −0.34 and z = +0.75 gives +6.36. The 36 local offsets have a mean of −0.15 (standard deviation 0.93, maximum +1.50). [results_ckb0801_orbit.json](results_ckb0801_orbit.json) preserves the `three_opp_17_primary` state so [check_ps1_stack.py](check_ps1_stack.py) replays the tabulated [ps1_warps.csv](ps1_warps.csv), [ps1_scan.csv](ps1_scan.csv) and [ps1_offsets.csv](ps1_offsets.csv) checks directly.

### Replay the PS1 scores

1. Obtain the 19 warp and static FITS cutouts from [MAST PS1](https://ps1images.stsci.edu/cgi-bin/ps1cutouts) using [ps1_warps.csv](ps1_warps.csv) (`https://ps1images.stsci.edu/cgi-bin/fitscut.cgi`, `size=480`, `format=fits`, saved as `warp01.fits`/`static01.fits` through `warp19.fits`/`static19.fits`).
2. Run `python3 findings/code/ckb0801/check_ps1_stack.py DIRECTORY`.


## Further checks and follow-up

The 8 January 2019 Subaru visit `HSCA16174800` still needs a detector-coverage check. Two CFHT pointings on 13 and 15 May 2026 (3319760 and 3319968) have a listed release date of 31 August 2027. Their footprints alone do not establish detector coverage.

The [planning table](ephemeris_2026_2027.csv) spans 15 November 2026 to 15 March 2027 in five-day steps with 10 January added. On **10 January 2027 at 06:00 UTC** from X05 the primary prediction is RA 116.418505°, Dec +21.862991° with formal 1σ semiaxes 0.297″ × 0.040″ at PA 103.5°. Its use assumes the linkage and error model hold.

## Credits and archive references

- Canadian Astronomy Data Centre (CADC) / CFHT MegaPrime archival observations of ZwCl 0628 from runs `08BC04`, `09BC09` and `10AC11` (PI Henk Hoekstra, FITS `OBSERVER: QSO Team`). Based on observations obtained with MegaPrime/MegaCam, a joint project of CFHT and CEA/DAPNIA, at the Canada-France-Hawaii Telescope operated by the National Research Council of Canada, the Institut National des Sciences de l'Univers of the Centre National de la Recherche Scientifique of France, and the University of Hawaii.
- Subaru Telescope / Hyper Suprime-Cam Legacy Archive (`la2020`), program `o18227` (FITS `OBSERVER: Sheppard,Tholen,Trujillo`), operated by the National Astronomical Observatory of Japan (NAOJ).
- Cerro Tololo Inter-American Observatory (CTIO) / Víctor M. Blanco 4-m Telescope Dark Energy Camera (DECam), archival program `2019B-0323` (PI Alfredo Zenteno, FITS `OBSERVER: Alfredo Zenteno` on 9 Dec 2019 and `Agustin Diaz, Zenteno` on 10 Dec 2019), retrieved via the NSF NOIRLab Astro Data Lab SIA and cutout services.
- Additional Blanco DECam observations from the NOIRLab Astro Data Archive include 2018B-0122 (DTPI and OBSERVER Rest), 2020A-0399 (OBSERVER Agustin Diaz on 14 March and Alfredo Zenteno on 17 March, DTPI Zenteno in the latter images) and 2020B-0241 (DTPI Zenteno, OBSERVER A. Zenteno).
- Blanco DECam program [2021A-0149](https://lss.fnal.gov/archive/2022/pub/fermilab-pub-22-209-ldrd-ppd.pdf#page=16) (PI Alfredo Zenteno, FITS OBSERVER Zenteno) and the separate control from program 2020A-0399 (FITS OBSERVER Alfredo Zenteno) via the NOIRLab Astro Data Archive.
- Pan-STARRS1 Surveys (`PS1` DR2, STScI MAST) supplied supporting shift-and-stack warps, static controls and local `i`-band photometric reference stars.
- ESA Gaia DR3 (accessed via CDS/CfA VizieR `I/355/gaiadr3` for the December pair and via GAVO for the 2020–21 exposures) supplied the astrometric reference catalogue.

See [catalogue checks and limitations](catalogue_checks.md) for the scope of the identification search.
