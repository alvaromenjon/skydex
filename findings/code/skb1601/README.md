# Verification Guide — SKB1601 (Leo–Sextans field)

This folder contains the self-contained astrometry, orbit code, and verification tables for **SKB1601** (internal discovery-queue label `HSC20_KBO_11_3NIGHT`), a candidate actively scattering Neptune-crossing trans-Neptunian object (`a = 49.285 ± 0.010 AU`, `e = 0.4195 ± 0.0002`, `q = 28.609 ± 0.004 AU`, `i = 9.889°`) detected in 17 single-exposure Subaru 8.2-m Hyper Suprime-Cam (`T09`) archival images spanning 4 February 2016 to 30 January 2020 (2 oppositions, 10 nights, 1,456.11 days).

## Quick Reproduction

Install Python 3.11+ and the packages in `requirements.txt` (`numpy`, `scipy`, `astropy`, `jplephem`), then run from the repository root:

```sh
python3 findings/code/skb1601/verify_skb1601_orbit.py
```

The script reads `astrometry_T09_o16310.psv` (5 exposures, 2016-02-04) and `astrometry_T09_o19426.psv` (12 exposures, 2019-11-05 to 2020-01-30), fits the 8-planet + Sun JPL DE440s TDB orbit (`orbit_de440_8planet.py`), runs withheld-epoch and flat-weight sensitivity checks, predicts the 2027 March 20 opposition pointing (`X05` Rubin and `W84` CTIO), and writes `results_skb1601_orbit.json`.

Expected primary fit output:
- `n = 17` single exposures across 10 nights (`1,456.11` days)
- 2D astrometric `RMS = 0.0484″`, max residual `0.0923″`
- `χ² = 22.21` for `28` degrees of freedom (`χ²/dof = 0.793`)
- Barycentric elements (JD `2458868.783936` TDB, J2000 ecliptic): `a = 49.28492 ± 0.01047 AU`, `e = 0.419523 ± 0.000193`, `q = 28.60876 ± 0.00374 AU`, `Q = 69.961 AU`, `i = 9.88857° ± 0.00004°`, `P ≈ 346 yr`

## Uniform Image Reduction & Astrometric Calibration

All 17 Subaru HSC positions (`positions_unified.csv`) were measured on calibrated single-visit `CORR-*.fits` pixel images using one uniform pipeline:

1. **Timestamps:** FITS `DATE-AVG` converted from TAI to UTC; cross-checked against `(MJD-STR + MJD-END)/2` to `< 0.0005 s` on every exposure.
2. **Astrometric tie:** Per-CCD median offset to ESA Gaia DR3 stars propagated to the exact epoch using clean unsaturated leaf detections (`12–37` Gaia stars/frame, tie uncertainty `0.0014″–0.0077″`). A local 2D linear Gaia tie sensitivity check (`unified_psf_local` in `orbit_comparison.csv`) agrees within `0.005 AU` in `a` and `0.001 AU` in `q`.
3. **Neighbor-clean trailed-PSF centroiding:** Empirical local PSF width convolved with the exact 5-point sky motion trail (`0.032″` in 30 s 2016 frames; `0.068″–0.188″` in 150–200 s 2019–2020 frames). Distant bright wings (`> 2.2″`, `mag < 22`, resolving a `mag = 20.49` star `2.99″` away on visit `203548`) were masked outside the `1.5″` target core, and close neighbors (`<= 3.2″`, resolving a faint `mag = 24.87` galaxy `1.33″` away on visit `204318`) were fitted simultaneously. Across all 17 frames, `bad_core = 0`, cutout `χ²_red ∈ [1.009, 1.202]`, and all `17 × 6 = 102` profile-box stability tests stay clean (max scatter `0.059″`).
4. **Per-exposure uncertainties:** Quadrature sum of formal trailed-PSF centroid error, Gaia tie uncertainty, and a `0.015″` systematic floor (`0.021″–0.064″` per axis).
5. **Aperture-corrected AB photometry (tabulated in `positions_unified.csv`, withheld from ADES pending SARC guidance):**
   - `HSC-r` (2016-02-04, 5 × 30 s): `24.41–24.87` (median `24.60`)
   - `HSC-g` (2020-01-03, 1 × 150 s): `25.49 ± 0.16`
   - `HSC-r2` (2020-01-02..20, 3 × 150 s): `24.54–24.80` (median `24.75`)
   - `HSC-i2` (2019-11-05..2020-01-26, 5 × 200 s): `23.98–24.36` (median `24.21`)
   - `HSC-z` (2020-01-19..30, 3 × 200 s): `23.76–24.25` (median `23.88`)

## Edge Audit, Withheld-Data Tests & Sensitivity

- **CCD-edge audit on visit `191280` (2019-11-05, `30.5 px` from CCD 31 edge):** `edge_and_gaia_audit.csv` shows a symmetric near-edge PSF (`b/a = 0.950`, `σ = 1.583 px`), a `0.0187″` local linear Gaia WCS shift, and a `0.0794″` difference vs pipeline `SRC` (`< 1σ` of `SRC`'s own untrailed centroid uncertainty along the `0.182″` trail).
- **Withheld-epoch predictions (`verify_skb1601_orbit.py` & `orbit_comparison.csv`):**
  - Omitting `2019-11-05` predicts it to `0.387″` (`1.69σ` of `0.229″` formal `1σ`).
  - Omitting `2020-01-30` (both visits) predicts them to `0.051″` RMS (`max 0.063″`); all January 2020 leave-one-night-out errors lie in `0.012″–0.074″`.
  - Omitting the entire `2016-02-04` opposition still fits a bound SDO orbit (`a = 48.66 AU, e = 0.406, q = 28.90 AU`) predicting 2016-02-04 to `95.35″` (`1.61σ` of `59.13″` formal `1σ`).
- **Exclusions:** Visit `55070` (`HSCA05507000`, 2016-02-04) was excluded from the orbit and ADES because of a low-S/N unstable centroid in pixel-fit checks.

## Provisional Third-Opposition Evidence & 2012–2026 Archive Limits (Withheld from Fit)

- **Provisional 2023 DECam lead (withheld):** Three 600 s `N708` DECam exposures from the Merian survey (`2020B-0288`, `2023-04-17`) show a faint (`S/N ≈ 4.0–4.4`/frame) source moving `0.99″` in 21 minutes along the predicted PA (`1.03″` expected), within `1.86″` (`1.3σ` of `1.43″` formal `1σ`) of the blind 17-position Subaru prediction. Including those three provisional points in a separate planning orbit (`conditional_20pos` in `orbit_comparison.csv`) yields `a = 49.2983 ± 0.0032 AU`, `e = 0.41977 ± 0.00003`, `q = 28.6043 ± 0.0008 AU`, `i = 9.88857°`. Because single-frame S/N is near 4 and other 2023 nights do not independently resolve motion, **2023 DECam is excluded from the primary orbit and ADES submission**.
- **Other DECam epochs (withheld):** Fixed-position checks on cached winter 2020 DECam `i`-band frames (`2020-02-14` `N2` and `2020-03-05` `N15`, `2020A-0399`) score `+2.38` (`6/422` controls) and `+2.53` (`2/423` controls), combined `z ≈ +3.47`. Multi-year DECam checks across 2016, 2017, 2018, 2022, 2025, and 2026 show positive excess flux along the path in most seasons but fall below independent single-season astrometry thresholds.
- **Archive completeness (2012–2026):** Broad-sector privacy-safe screens across HSCLA `la2020` (all 18 filters, 32 overlapping tracts), HSC-SSP PDR3 (Feb 2020 visits remain unavailable pending PDR4), NOIRLab DECam (51,054 records), CFHT MegaPrime (24,380 rows), ESO VLT/VISTA/VST/La Silla (41,697 rows), HST (1,041 rows), JWST (312 rows), and Gemini GMOS 2019–2026 (1,054 rows) found no additional deep archival detections. SMOKA was unreachable during the audit.

## 2027 Spring Opposition Follow-Up (`ephemeris_2027_spring.csv`)

- **Opposition peak:** **20 March 2027** (`r_hel = 29.335 AU`, `Δ = 28.345 AU`, solar elongation `173.7°`, phase `0.21°`). Because `SKB1601` is approaching perihelion (`q = 28.61 AU`), it is ~`0.45 mag` brighter than in 2020: **`g ≈ 24.88`, `r ≈ 24.15`, `i ≈ 23.57`, `z ≈ 23.45`**, moving **`4.17″/hr`** at PA `291.1°`.
- **Rubin (`X05`) 2027-03-20 06:00 UTC (primary 17-pos Subaru orbit):** `RA = 175.766703°`, `Dec = -4.951524°`, formal `1σ = 6.07″ × 0.056″` (PA `122.1°`).
- **CTIO (`W84`) 2027-03-20 06:00 UTC:** Subaru-only `RA = 175.766673°`, `Dec = -4.951504°` (`1σ = 6.05″ × 0.056″`); conditional 20-pos planning orbit `RA = 175.768493°`, `Dec = -4.952637°` (`1σ = 0.59″ × 0.052″`; `7.69″` offset along the ellipse major axis).

## Credits & Data Rights

- **Subaru/HSC (`T09`, 2016-02-04):** HSC Legacy Archive `la2020`, `PROP-ID = o16310`, PIs R. Jedicke & R. Weryk (`OBSERVER = "Jedicke, Weryk"`).
- **Subaru/HSC (`T09`, 2019-11-05 – 2020-01-30):** HSC-SSP PDR3 Wide, `PROP-ID = o19426`, PI S. Miyazaki (`OBSERVER` headers logged per exposure in `positions_unified.csv`).
- **Astrometric reference:** ESA Gaia DR3.
- **Supporting archival checks (withheld from fit):** NOIRLab DECam (`2020B-0288` Merian, A. Leauthaud & J. Greene; `2020A-0399`, A. Zenteno).
