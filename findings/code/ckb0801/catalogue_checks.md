# CKB0801 identification checks

14 December 2026 · Internal search label `CAND_22` (CFHT ZwCl 0628 Galactic-plane pilot + 2019 Subaru HSC and 2019–2021 CTIO DECam recoveries)

No compatible identification emerged from the records examined. The searches below use nominal catalogue orbits and observed positions. They cannot establish discovery priority, exclude private submissions or rule out an object with a poorly constrained historical orbit.

## Solar System catalogues

The MPCORB and SBDB screens compared approximate two-body catalogue predictions with the measured sky positions. They used DE440s observer positions but did not propagate the catalogue orbits with the full force model, transform their heliocentric origin to the barycenter or correct them for light time. Their angular distances are screening estimates. The ITF and original SkyDex PSV comparisons used the 17-position orbit and a geocentric DE440s ephemeris.

| Snapshot | Comparison | Result |
| --- | --- | --- |
| MPCORB · 1,599,111 elliptic orbits | A 3.5° per-coordinate prefilter on 13 December 2009, then maximum separation over six visits spanning all three oppositions (`2008-11-02` start/end, `2009-11-14`, `2009-12-13`, `2010-01-09`, `2019-01-06`) | The smallest maximum was 7,681″ (2.13°) for `2002 XE91` (separations 5,865″ to 7,681″) |
| JPL SBDB distant objects · 10,018 with complete elliptic elements | Maximum separation over all 17 observation epochs (2008–2019) | The smallest maximum was 7,681″ (2.13°) for `2002 XE91` (min 5,865″). One incomplete/non-elliptic entry was skipped |
| MPC Isolated Tracklet File · 8,960,910 lines (8,912,736 in 2000–2026) | Geocentric DE440s spline propagation from 2000 through 2026 across RA 05h–08h (766,061 lines) | None within 30″ or 60″. Closest tracklet was `P10KXkV` (fast Pan-STARRS1 mover at `F51`, 2019-01-03, `w = 21.6–22.0`) at 207.1″ |

The archived files used here predate the 14 December check. The following SHA-256 digests identify the MPCORB and ITF snapshots, respectively.

```text
e90f4b0769b849b9cdb1f3f35d482f48e5ba3683a7fc1ab6e7cf9b19666ed789
e7ec6b356dbb367d2928780950c0451283aa9c7c6a3f332620103f6bd3e5a3e2
```

## SkyDex comparisons

- **Finding checker.** The checker at `4c142322` found no duplicate among 998 existing findings. External results on 14 December 2026 were clear for SIMBAD, AAVSO VSX, ALeRCE/ZTF and the NASA Exoplanet Archive. SkyBoT returned `MATCH_FOUND` in the search cone. The nearest body, main-belt asteroid `2019 GP127`, was 179.4″ away at the first CFHT epoch. NED and the automated Gaia queries were unavailable. Separate Gaia DR3 samples were used to calibrate the measured images.
- **Other PSV files.** All 186 PSV files (6,207 time-tagged rows) in `findings/code/` at revision `4c142322` were compared against CKB0801's locked 10.18-year geocentric DE440s ephemeris at each observation UTC. The closest separation was 3.02° for `GCT0004` on 2 March 2019.
- **GCT catalogue (457 orbits).** Using the barycentric elements in `findings/code/gct-archive-407-tnos/catalog.csv` at `4c142322`, we allowed the orbital phase to vary independently at each of the 17 epochs. At each epoch we projected each ellipse from the observing site and minimized angular separation, then ranked orbits by the largest of the 17 minima. A 0.5° eccentric-anomaly grid gave 0.248° for `GCT0548`. Refining around each grid minimum gave **0.151°** for the same object. Its rounded elements (a = 43.626 AU, e = 0.0964, i = 2.167°) differ from the fitted elements of CKB0801. This geometric comparison lacks orbital uncertainties, epochs and phase constraints.

## Fifth-opposition checks

- **7 February 2021 at W84.** A [SkyBoT cone search](https://ssp.imcce.fr/webservices/skybot/api/conesearch.php?-ep=2459252.6104721&-ra=109.2892121&-dec=23.2315917&-rd=0.166667&-mime=text&-output=basic&-loc=W84) on 14 December 2026 used JD 2459252.6104721 UTC, observer W84 and a 10′ radius around the measured position (109.2892121°, +23.2315917°). Of 14 returned objects the nearest was the inner main-belt asteroid `2015 KZ370` at 246.489″. This tests known moving foreground objects at that instant.
- **Other SkyDex astrometry.** At `16558d0d`, all 193 other PSV files in `findings/code/` yielded 6,335 rows with UTC times and sky coordinates. The 20-position barycentric state was propagated to each row using geocentric DE440s positions and iterative light time. The closest row was `GCT0004` on 2 March 2019 at 3.0183°. No row fell within 1°. This compares sky positions at their observation times and does not test all possible alternative orbits.

The earlier MPCORB, ITF, SBDB and GCT comparisons above remain historical screens with the input sets specified in each row. The [verifier](verify_ckb0801_orbit.py) reproduces the orbit from the six review files. It does not rerun catalogue searches.
