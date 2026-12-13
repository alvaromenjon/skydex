# Verifying SKB1601

SKB1601 is an internal label for a trans-Neptunian object candidate found in two seasons of Subaru Hyper Suprime-Cam observations. The discovery queue used the label `HSC20_KBO_11_3NIGHT`. The fitted orbit reaches perihelion inside Neptune’s heliocentric distance. A [dynamical classification](https://pmc.ncbi.nlm.nih.gov/articles/PMC6677154/) would require following the orbit over much longer timescales. No such classification is made here.

## Reproduce the primary fit

Use Python 3.11 or later. From the repository root, run

```sh
python3 -m pip install -r findings/code/skb1601/requirements.txt
python3 findings/code/skb1601/verify_skb1601_orbit.py
```

Astropy may need network access to cache the JPL DE440s ephemeris and Earth orientation data. The script writes [results_skb1601_orbit.json](results_skb1601_orbit.json) in place. Use a separate copy to compare with the committed output.

The primary fit uses five [2016](astrometry_T09_o16310.psv) and twelve [2019–2020](astrometry_T09_o19426.psv) single-exposure positions from Subaru (T09). The PSV files are astrometric inputs prepared for review. They do not record acceptance by the MPC. The script fits the orbit, tests a uniform weight of 0.08″, refits after excluding three individual dates in turn and computes two site predictions for 20 March 2027. It does not repeat the image search, centroid measurements, catalogue checks or provisional 20-position fit.

| Primary fit | Result |
| --- | --- |
| Observations | 17 positions on 10 nights over 1,456.11 days |
| Angular residuals | 0.0484″ RMS, 0.0923″ maximum |
| χ² | 22.21 for 28 degrees of freedom |
| Semimajor axis | 49.28492 ± 0.01047 AU |
| Eccentricity | 0.419523 ± 0.000193 |
| Perihelion and aphelion | 28.60876 ± 0.00374 AU and 69.961 AU |
| Inclination | 9.88857° ± 0.00004° |
| Period | Approximately 346 years |

The orbital elements are barycentric, referred to the J2000 ecliptic at JD 2458868.783936 TDB. The SkyDex viewer uses heliocentric elements at that epoch. The [integrator](orbit_de440_8planet.py) includes the Sun and eight planets, accounts for light travel time and uses the observing site for each exposure. Formal errors use the unscaled covariance of the fit and may underestimate systematic effects.

## Which numbers go together?

- **Published fit** · `subaru_17_primary` in the JSON uses the rounded ADES coordinates and uncertainties. Use this fit for the page summary, residuals, viewer and Rubin prediction.
- **Reduction checks** · `unified_psf` in [orbit_comparison.csv](orbit_comparison.csv) uses the internal measurements before ADES rounding and reports elements at JD 2458850.890797205 TDB. The residuals in [positions_unified.csv](positions_unified.csv) and the Subaru columns in [ephemeris_2027_spring.csv](ephemeris_2027_spring.csv) refer to that solution. Its angular RMS is 0.04849″. The table includes further reductions and tests omitting every night in turn.
- **Conditional forecast** · `conditional_20pos` includes the same 17 internal Subaru positions plus three provisional DECam positions from 17 April 2023, each assigned 0.17″ per coordinate. Its angular RMS is 0.07273″. Use this only to assess how the tentative link would affect follow-up.

## Measuring the Subaru positions

The [position table](positions_unified.csv) gives filenames, exposure and detector IDs, observer headers, input hashes, astrometry and aperture-corrected AB photometry. Each position comes from a single calibrated `CORR` image. FITS `DATE-AVG` was converted from TAI to UTC. The difference from the midpoint of `MJD-STR` and `MJD-END` was below 0.0005 s for each visit.

The astrometric calibration used 12–37 unsaturated Gaia DR3 stars per detector with proper motions applied. Centroids were fitted with a stellar profile sampled at five points along the expected trail. Visit 203548 required masking the wings of a star 2.99″ away. In visit 204318 a second source 1.33″ away was fitted simultaneously. The detected source on visit 191280 is 30.5 pixels from the edge of detector 31. The [edge checks](edge_and_gaia_audit.csv) give a stellar axis ratio of 0.950 and a 0.0187″ shift under a local linear astrometric calibration.

No core pixels were flagged in the retained images. Reduced χ² for the image fits ranges from 1.009 to 1.202. The largest position scatter across six profile variants was 0.059″. Position uncertainties combine the centroid error, uncertainty in the Gaia calibration and a systematic floor of 0.015″ in quadrature. The adopted values range from 0.021″ to 0.064″ per coordinate. A sixth February 2016 exposure, visit 55070, had an unstable centroid and was excluded.

| Filter | Exposures | Median AB magnitude | Range |
| --- | ---: | ---: | ---: |
| HSC-r | 5 | 24.60 | 24.41–24.87 |
| HSC-g | 1 | 25.49 | One exposure |
| HSC-r2 | 3 | 24.75 | 24.54–24.80 |
| HSC-i2 | 5 | 24.21 | 23.98–24.36 |
| HSC-z | 3 | 23.88 | 23.76–24.25 |

## How well do omitted nights agree?

| Omitted date | Positions | Prediction error | Formal 1σ semimajor axis |
| --- | ---: | ---: | ---: |
| 4 February 2016 | 5 | 95.35″ RMS | 59.13″ |
| 5 November 2019 | 1 | 0.387″ | 0.229″ |
| 30 January 2020 | 2 | 0.051″ RMS | 0.021″ |

These are retrospective tests using the published PSV files. The last column is the long semiaxis of the prediction ellipse at one exposure, before adding measurement error. Dividing a radial offset by this value does not give a two-dimensional significance. The 1.7σ label in the November image panel is that approximate ratio.

The first and last retained positions on 4 February 2016 differ by **14.32″**. Propagating the `omit_2016_02_04` state to those exposure times at T09 gives **14.38″**. The full 17-position solution gives 14.35″. Agreement in relative motion can coexist with a much larger uncertainty in absolute position when extrapolating from an 86-day arc.

## DECam evidence and search history

Three 600-second N708 exposures on 17 April 2023 (1195277–1195279) show a faint source moving 0.99″ along the predicted direction over 21 minutes, compared with 1.03″ expected. An earlier search of these images helped select a path used to recover the Subaru source. The April positions were withheld from the Subaru fit, but the comparison is retrospective.

The three positions differ from the primary fit by about 1.84″ RMS and from `unified_psf` by 1.86″ RMS. Six images on four other dates showed positive differences after subtraction. On 26 March a nearby point source complicates the motion check. No second 2023 night clearly establishes the motion. There is no DECam astrometry in either published PSV file.

At fixed positions in i-band DECam exposures 933602 and 941185 on 14 February and 5 March 2020, the local scores were +2.38 and +2.53. Six of 422 and two of 423 comparison positions scored at least as highly. These checks and weaker signals in other years are diagnostic only. The archive search was limited by available releases, survey footprints, depth and access. Eight February 2020 Subaru visits were unavailable in the PDR3 search. SMOKA could not be reached during that check.

## Follow-up near opposition

On 20 March 2027 at 06:00 UTC, the **primary fit** predicts RA 175.766703°, Dec −4.951524° for Rubin (X05) and, to the same precision, CTIO (W84). The formal 1σ semiaxes are 6.07″ and 0.056″ at position angle 122.1°.

The five-day [planning table](ephemeris_2027_spring.csv) uses W84. Its Subaru-only center is 0.13″ from the corresponding primary prediction. The tentative 20-position solution is about 7.7″ from the table’s Subaru solution and 7.6″ from the primary fit. The table’s distance, phase, motion and brightness columns use the conditional solution. The 20 March row is near maximum elongation and gives an estimated motion of 4.17″ per hour at position angle 291.1°. A 1′ field centered on the primary prediction contains both formal 3σ regions.

The estimates of r ≈ 24.15, i ≈ 23.57 and z ≈ 23.45 assume a linear phase coefficient of 0.25 mag per degree. Each estimate uses the median magnitude corrected for distance and phase in the corresponding band, grouping r with r2. Color terms, rotational variation and the phase law are uncertain.

## Credits and archive references

- [HSC Legacy Archive 2020](https://hscla.mtk.nao.ac.jp/doc/acknowledgement-hscla2020/) · Subaru program o16310, 4 February 2016. FITS observer credit to Jedicke and Weryk.
- [HSC Subaru Strategic Program PDR3](https://hsc-release.mtk.nao.ac.jp/doc/index.php/acknowledging-hsc__pdr3/) · Subaru program o19426, November 2019 and January 2020. S. Miyazaki and the HSC-SSP team. The position table lists the observer for each exposure.
- ESA Gaia DR3 supplied the astrometric reference.
- NOIRLab DECam programs 2020B-0288 (Merian, A. Leauthaud and J. Greene) and 2020A-0399 (A. Zenteno) supplied comparison data.

See [catalogue checks and limitations](catalogue_checks.md) for the scope of the identification search.
