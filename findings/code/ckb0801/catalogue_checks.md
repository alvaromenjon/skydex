# CKB0801 identification checks

14 December 2026 · Internal search label `CAND_22` (CFHT ZwCl 0628 Galactic-plane pilot + 2019 Subaru HSC recovery)

No compatible identification emerged from the records examined. The searches below use nominal catalogue orbits and observed positions. They cannot establish discovery priority, exclude private submissions or rule out an object with a poorly constrained historical orbit.

## Solar System catalogues

All screens below used the published 17-position three-opposition (2008–2019, 10.18-year) DE440s state vector and observation epochs (16 CFHT MegaPrime `568` visits + 1 Subaru HSC `T09` visit).

| Snapshot | Comparison | Result |
| --- | --- | --- |
| MPCORB · 1,599,111 elliptic orbits | Maximum separation over six visits spanning all three oppositions (`2008-11-02` start/end, `2009-11-14`, `2009-12-13`, `2010-01-09`, `2019-01-06`) | The smallest maximum was 7,681″ (2.13°) for `2002 XE91` (separations 5,865″ to 7,681″) |
| JPL SBDB distant objects · 10,018 with complete elliptic elements | Maximum separation over all 17 observation epochs (2008–2019) | The smallest maximum was 7,681″ (2.13°) for `2002 XE91` (min 5,865″). One incomplete/non-elliptic entry was skipped |
| MPC Isolated Tracklet File · 8,960,910 lines (8,912,736 in 2000–2026) | Geocentric DE440s spline propagation from 2000 through 2026 across RA 05h–08h (766,061 lines) | None within 30″ or 60″. Closest tracklet was `P10KXkV` (fast Pan-STARRS1 mover at `F51`, 2019-01-03, `w = 21.6–22.0`) at 207.1″ |

Local SHA-256 digests for the MPCORB and ITF snapshots, respectively:

```text
e90f4b0769b849b9cdb1f3f35d482f48e5ba3683a7fc1ab6e7cf9b19666ed789
e7ec6b356dbb367d2928780950c0451283aa9c7c6a3f332620103f6bd3e5a3e2
```

## SkyDex comparisons

- **Finding checker.** Checked against 998 existing entries in SkyDex revision `4c142322` (identifiers and sky-cone overlap: CLEAR). Live `check_finding.py` external checks on 14 December 2026 returned CLEAR for SIMBAD, AAVSO VSX, ALeRCE/ZTF, and NASA Exoplanet Archive, and for IMCCE SkyBoT at the discovery epoch (MJD 54772.60281) the closest known Solar System body was main-belt asteroid `2019 GP127` at 179.4″ (NED and Gaia TAP returned `UNAVAILABLE` in that run; dedicated Gaia DR3 field queries separately confirmed zero Gaia DR3 counterpart at all 17 measured epochs).
- **Other PSV files.** All 186 PSV files (6,207 time-tagged rows) in `findings/code/` at revision `4c142322` were compared against CKB0801's locked 10.18-year geocentric DE440s ephemeris at each observation UTC. The closest separation was 3.02° for `GCT0004` on 2 March 2019.
- **GCT catalogue (457 orbits).** For each of the 457 orbits in `findings/code/gct-archive-407-tnos/catalog.csv`, we projected the full orbital ellipse from the observing sites (`568` and `T09`) using DE440s across all 17 epochs (2008–2019), allowing orbital phase to vary independently at each epoch. The smallest maximum angular gap over the 17 exposures was 0.248° for `GCT0548`, whose listed elements (`a = 43.63 AU`, `e = 0.096`, `q = 39.42 AU`, `i = 2.17°`) differ substantially from CKB0801 (`a = 45.31 AU`, `e = 0.076`, `q = 41.87 AU`, `i = 3.24°`). This is a geometric comparison using rounded elements without uncertainties.

The public verifier reproduces the three-opposition orbit from the four published PSV files. The catalogue screens are separate checks against dated offline snapshots.
