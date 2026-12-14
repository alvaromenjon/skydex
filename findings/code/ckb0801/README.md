# Verifying CKB0801

CKB0801 is an internal label for a trans-Neptunian object candidate in the ZwCl 0628 field. The first CFHT position corresponds to Galactic coordinates l = 188.34°, b = +6.66°. The measured arc covers two CFHT oppositions and a proposed Subaru recovery. **One HSC exposure supplies all the 2019 astrometry.** Pan-STARRS1 (PS1) contributes no positions to the fit.

## Reproduce the orbit

Use Python 3.11 or later. Run these commands from the repository root in a separate copy. Astropy may download JPL DE440s and Earth orientation data.

```sh
python3 -m pip install -r findings/code/ckb0801/requirements.txt
python3 findings/code/ckb0801/verify_ckb0801_orbit.py
```

The verifier rewrites [results_ckb0801_orbit.json](results_ckb0801_orbit.json) with input hashes, Cartesian states, orbital elements, formal uncertainties, residuals, tests and selected ephemerides. It starts with the measured positions. It does not repeat the search, image reductions or catalogue checks. The four ADES 2022 files are review drafts. Observer credits, program codes, photometric reporting and acceptance by the MPC are unresolved.

| Data set | UTC dates | Positions |
|---|---|---:|
| [CFHT 568, 08BC04](astrometry_568_08BC04.psv) | 2 Nov 2008 | 8 |
| [CFHT 568, 09BC09](astrometry_568_09BC09.psv) | 14 Nov 2009 | 2 |
| [CFHT 568, 10AC11](astrometry_568_10AC11.psv) | 13 Dec 2009 and 9 Jan 2010 | 4 + 2 |
| [Subaru T09, o18227](astrometry_T09_o18227.psv) | 6 Jan 2019 | 1 |

### Orbit and sensitivity

The [integrator](orbit_de440_8planet.py) uses the Sun and eight planets with JPL DE440s, observatory positions and iterative light-time correction. The fit spans 3,716.70 days. The two-dimensional RMS is 0.0592″ (0.0331″ east, 0.0491″ north), the maximum is 0.1327″ and χ² is 28.18 for 28 degrees of freedom.

| Barycentric element | Value and formal 1σ |
|---|---|
| Semimajor axis | 45.31097 ± 0.00093 AU |
| Eccentricity | 0.076011 ± 0.000017 |
| Perihelion | 41.8669 ± 0.0016 AU |
| Aphelion | 48.7551 ± 0.0003 AU |
| Inclination | 3.24266° ± 0.00005° |
| Osculating period | 304.805 ± 0.009 Julian years |

The epoch is JD 2455178.650469 TDB in the J2000 ecliptic frame. The viewer uses heliocentric elements at the same epoch. The period is 2π√(a³/μ) divided by 365.25 for μ in AU³/day², using the same mass parameter as the corresponding elements. The low inclination and eccentricity are consistent with the classical belt region. No formal dynamical classification has been attempted.

With uniform 0.08″ errors the fit gives a = 45.31159 AU and two-dimensional RMS = 0.0586″. The formal covariance assumes independent errors and a correct linkage. It cannot account for misidentification or shared astrometric systematics. The 0.0015″ Subaru residual in the full fit is expected to be small because that point has strong leverage.

### Retrospective prediction checks

| Withheld night | Positions | RMS separation | Mean offset on major / minor axes | Formal prediction semiaxes |
|---|---:|---:|---:|---:|
| 6 Jan 2019 | 1 | 39.07″ | −39.07″ / +0.046″ | 52.32″ × 0.176″ |
| 2 Nov 2008 | 8 | 2.95″ | +2.95″ / +0.016″ | 4.35″ × 0.012″ |
| 14 Nov 2009 | 2 | 0.051″ | −0.039″ / −0.015″ | 0.030″ × 0.009″ |
| 13 Dec 2009 | 4 | 0.032″ | +0.015″ / +0.009″ | 0.019″ × 0.011″ |
| 9 Jan 2010 | 2 | 0.038″ | −0.031″ / −0.012″ | 0.047″ × 0.011″ |

Only the first row predicts 2019 using CFHT alone. The CFHT orbit guided the search for the HSC source. The JSON keys `along_track` and `perp` refer to the ellipse axes. The major axis has PA 100.25° for the January 2019 prediction. The ratios use only formal prediction uncertainty and omit measurement noise. A single omitted-night ellipse is evaluated at the middle indexed exposure.

## How the positions were measured

[positions_unified.csv](positions_unified.csv) lists exposure identifiers, timing, detector, file hash prefixes, plate diagnostics, residuals and approximate per-frame photometry.

**CFHT MegaPrime.** UTC midpoints use MJDATE plus half the shutter exposure. Each calibrated Elixir image was measured on the native detector grid with a Gaussian centroid at a width inferred from stars. A quadratic plate used 36–203 proper-motion-propagated Gaia DR3 stars per CCD. Leave-one-out RMS was 0.004″–0.016″ per axis. The errors include a 0.015″ floor.

The first-to-last displacement on 2 November 2008 is 0.562″ (0.551″ west, 0.113″ south) in 23.21 minutes. The two displayed exposures are only 14.18 minutes apart and differ by 0.422″. Four exposures missed the position. Frames 1141462p and 1141464p fell off the field on 14 November 2009. Frames 1159036p and 1159038p fell in the gap between ccd25 and ccd34 on 9 January 2010.

**Subaru HSC.** The SSOIS listing `HSCA16102000` and the table’s `obs_id` identify visit 161020. The measured detector is CCD 096, HSCLA la2020 file `CORR-0161020-096.fits`, FITS `FRAMEID=HSCA16102056`, `EXP-ID=HSCE00161020`. Its 380 s HSC-r2 exposure has DATE-AVG in TAI. The converted midpoint 2019-01-06T07:12:45.685Z agrees with the mean of UT-STR and UT-END.

A simultaneous three-source fit used an empirical point-spread function (PSF) from 25 stars, a bright neighbor (r ≈ 17.8), the candidate and a fainter neighbor. The Gaia-calibrated sky separation from the bright star is 2.70″. The candidate has fitted flux S/N 36.4, a free Gaussian width 1.028 times the PSF width and mean squared normalized residual 1.33 within six pixels. The full fit region gives 2.23. The 28-star Gaia DR3 plate has leave-one-out RMS 0.0041″ × 0.0027″. The adopted 0.032″ per axis includes a 0.025″ floor for residual light from the bright star. Using the other 12 eligible PSF stars shifts the centroid by 0.027″ and gives S/N 33.6. Both measurements use the same photons.

In a static-sky check, subtracting an azimuthal profile of the bright star in PS1 g, r, i and z gives no compelling persistent counterpart. At the original HSC header coordinates the r-band aperture score was +2.9. Using Gaia-corrected positions for the target and star reduces it to +0.9. The nearby control source is readily visible in r, i and z. A faint background contribution or transient remains possible.

**Photometry.** The CFHT medians are r = 23.12 AB and g = 23.95 AB, eight exposures each. Their difference is +0.83 mag. Hᵣ ≈ 6.3 (6.29) uses zero phase and distances of 48.72 AU from the Sun and 47.75 AU from Earth. Using CFHT MegaCam solar AB magnitudes from [Willmer (2018)](https://mips.as.arizona.edu/~cnaw/sun.html) (m_☉,r = −26.94 AB, solar g − r ≈ 0.40), the illustrative effective diameter D = 2 AU · 10^[0.2(m_☉,r − Hᵣ)] / √pᵣ is 338, 195, and 151 km for r-band geometric albedos pᵣ = 0.04, 0.12, and 0.20, respectively; albedo and size remain unconstrained without thermal or occultation measurements. The estimated HSC r2 magnitude is 22.97 AB using the adopted zero point 33.735. The comparison between 52 HSC catalogue stars and PS1 r apertures has median HSC minus PS1 of −0.23 mag and scatter 0.05 mag. The different apertures and passbands limit any direct comparison.

## Targeted Pan-STARRS1 check

CFHT alone defined the trial orbits. The 17-position solution including Subaru was already available when the PS1 images were located, cutouts centered and local quality cuts applied. The final stack combines 19 r and i warps from **11 September 2011 to 3 December 2014**. Seven 2009/10 warps were reserved for comparison. No stack enters the astrometry.

Using the published orbit at the correct TAI midpoints gives a **local central score of 5.78**. Seventeen of 19 individual scores are positive. Removing one warp gives 4.45–6.33. Removing one entire season gives 3.38–5.58. These tests reuse images and the static templates.

| Season | Images | Central score | Score without this season |
|---|---:|---:|---:|
| 2011/12 | 8 | 3.61 | 3.38 |
| 2012/13 | 2 | 4.28 | 4.33 |
| 2013/14 | 5 | 2.14 | 5.19 |
| 2014/15 | 4 | 0.97 | 5.58 |

The [scan](ps1_scan.csv) samples 121 paths from z = −3 to +3 in steps of 0.05 along the dominant uncertainty direction of the CFHT fit. Positive z points west-northwest, opposite the signed major-axis direction used in the withholding table. The highest grid score is 5.85 at z = +0.75. The Subaru position corresponds approximately to +0.75 on this scale. The contributing count varies from 9 to 19, with 14 at z = 0 and 19 at the peak. The grid does not measure agreement to 0.003. A post hoc finer grid in the peak region placed its maximum near +0.78.

As a further retrospective check, restricting the comparison to the 14 exposures that contribute at both z = 0 and z = +0.75 gives scores of −0.34 and +6.36, respectively. This addresses the change in contributing images at these two coordinates. The same selection history and local noise limitations apply.

The score is the center of the smoothed stack relative to a local median and 1.4826 times the median absolute deviation in an 8–16 pixel annulus. At the published orbit, [36 offset checks](ps1_offsets.csv) give mean −0.15, standard deviation 0.93 and maximum +1.50. These nearby points sample correlated noise. They do not calibrate the probability of a false peak across the search. Individual seasons have very different strengths.

The original PS1 display cutout illustrates a stack aligned on the 17-position orbit with the largest contribution per pixel removed for display. It retains the original timing convention and file name. The numerical scores here use untrimmed combinations after the per-warp quality cuts and the [PS1 archive timing convention](https://outerspace.stsci.edu/spaces/PANSTARRS/pages/298812205/PS1%2BFAQ%2B-%2BFrequently%2Basked%2Bquestions). The original analysis treated the TAI start times as UTC. Correcting the 34–35 s offsets changes the supporting scores slightly and leaves the fitted positions unchanged.

### Replay the PS1 scores

1. Obtain the warp and static FITS cutouts from [MAST PS1](https://ps1images.stsci.edu/cgi-bin/ps1cutouts) using [the 19-row manifest](ps1_warps.csv). For each product use the endpoint `https://ps1images.stsci.edu/cgi-bin/fitscut.cgi` with `red` set to its product path, `ra` and `dec` from the row, `size=480` and `format=fits`. Save pairs to one directory as `warp01.fits` and `static01.fits` through `warp19.fits` and `static19.fits`. The SHA-256 columns describe the original cutouts. A refreshed FITS creation date can change the file digest.
2. Run `python3 findings/code/ckb0801/check_ps1_stack.py DIRECTORY`. The script uses the published state and [seven CFHT-only trial states](ps1_trials.json), converts TAI to UTC at mid-exposure, propagates to F51, interpolates the trial pixel positions, subtracts scaled static images, masks bright and outlying pixels, shifts and weights the images, and checks the tabulated scores and counts.
3. This replay starts with the selected images and supplied trial states. It cannot establish an unbiased discovery probability. The trials came from displacing the dominant formal covariance direction of the 16-position state after scaling velocities by 1,000 days, then refitting the other five components. The score uses r = 23.12, i = 22.77 for relative weighting and a 1.9-pixel Gaussian smoothing width.

## Further checks

SSOIS lists the same target (`hsc01048b`) on 8 January 2019 in `HSCA16174800`, a 300 s HSC-r2 visit. At the approximate index time 06:52 UTC the joint orbit predicts RA ≈ 107.6351°, Dec ≈ +23.5445°, about 130″ from the 6 January source. Use the actual exposure timing and detector footprint before attempting a measurement. A second night would test the linkage while still leaving one measured position per night.

Two May 2026 CFHT pointings (3319760 and 3319968) merit a coverage check after release. For new observations, the [five-day planning table](ephemeris_2026_2027.csv) spans 15 November 2026 to 15 March 2027 for X05. On 10 January 2027 at 06:00 UTC (Galactic latitude b = +21.31°), the joint fit predicts RA 116.418391°, Dec +21.863012° with formal 1σ semiaxes 0.477″ × 0.058″ at PA 103.5° (compared with 184.12″ from CFHT alone), extending the arc beyond 18 years upon recovery.

## Credits and archive references

- Canadian Astronomy Data Centre (CADC) / CFHT MegaPrime archival observations of ZwCl 0628: runs `08BC04`, `09BC09`, and `10AC11` (PI Henk Hoekstra; FITS `OBSERVER: QSO Team`). Based on observations obtained with MegaPrime/MegaCam, a joint project of CFHT and CEA/DAPNIA, at the Canada-France-Hawaii Telescope operated by the National Research Council of Canada, the Institut National des Sciences de l'Univers of the Centre National de la Recherche Scientifique of France, and the University of Hawaii.
- Subaru Telescope / Hyper Suprime-Cam Legacy Archive (`la2020`): program `o18227` (FITS `OBSERVER: Sheppard,Tholen,Trujillo`), operated by the National Astronomical Observatory of Japan (NAOJ).
- Pan-STARRS1 Surveys (`PS1` DR2, STScI MAST) supplied supporting shift-and-stack warps and static control stacks.
- ESA Gaia DR3 supplied the astrometric reference catalogue.

See [catalogue checks and limitations](catalogue_checks.md) for the scope of the identification search.
