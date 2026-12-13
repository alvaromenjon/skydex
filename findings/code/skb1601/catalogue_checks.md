# SKB1601 identification checks

13 December 2026 · Internal search label `HSC20_KBO_11_3NIGHT`

No compatible identification emerged from the records examined. The searches below use nominal catalogue orbits and observed positions. They cannot establish discovery priority, exclude private submissions or rule out an object with a poorly constrained historical orbit.

## Solar System catalogues

The initial screens used the Subaru measurements and the earlier Subaru-only solution available during recovery. The ITF and historical checks preceded the final uniform remeasurement. They should not be attributed to the later 20-position planning orbit.

| Snapshot | Comparison | Result |
| --- | --- | --- |
| MPCORB · 1,599,111 elliptic orbits | Maximum separation over Subaru visits 54620, 55020, 191280, 201044 and 207204 | The smallest maximum was 6,559″ (1.82°) for 2004 XQ190. Its separations ranged from 3,328″ to 6,559″ |
| JPL distant objects · 10,018 with complete elements | Maximum separation over all 17 epochs | The smallest maximum was 11,816″ (3.28°) for 1999 DZ7. A further record, 2002 PD153, lacked a mean anomaly |
| MPC Isolated Tracklet File · 8,960,910 lines | 53 records retained for a closer check at their observation times | None within 30″. The closest was 108.7″ away at station 695 on 14 March 2013 |
| Historical screen · 9,889 objects, including 4,688 short arcs | Approximate positions near first and last observation dates, 19,389 object-date comparisons | None within 600″. Another 130 catalogue entries lacked usable elements or dates for this check |

Local SHA-256 digests for the MPCORB and ITF snapshots, respectively

```text
e90f4b0769b849b9cdb1f3f35d482f48e5ba3683a7fc1ab6e7cf9b19666ed789
e7ec6b356dbb367d2928780950c0451283aa9c7c6a3f332620103f6bd3e5a3e2
```

## SkyDex comparisons

The repository checker found no internal match among 826 other findings. It checks identifiers and sky proximity. It does not propagate every candidate to the observation epochs.

The following supplementary checks used the published 17-position state. The two sets of time-tagged records overlap and include repeated positions. Their row counts cannot be added to obtain a number of objects.

- **Other PSV files.** The [repository snapshot](https://github.com/macrogrants/skydex/tree/85a46f6488de8ae65b4e48d989f538bcb9dbe40c/findings/code) contains 182 other PSV files with 6,168 rows. Comparing geocentric predictions at each UTC observation time, the smallest separation was 2.66° for CKB1301 on 4 December 2019.
- **Earlier compilation.** A separate local comparison used 8,245 time-tagged rows compiled from an [earlier snapshot](https://github.com/macrogrants/skydex/tree/83eda69d509813cd846199098f2e2ef88fea71ea/findings) and supplementary public tables. The closest geocentric comparison was 1.07° for [82347d3c](https://skydex.org/82347d3c) on 24 April 2022. These broad comparisons ignore observer-specific parallax. A close match would require a site-specific calculation.
- **GCT catalogue.** The [earlier table](https://github.com/macrogrants/skydex/blob/83eda69d509813cd846199098f2e2ef88fea71ea/findings/code/gct-archive-407-tnos/catalog.csv) contained 424 orbits. The [updated table](https://github.com/macrogrants/skydex/blob/85a46f6488de8ae65b4e48d989f538bcb9dbe40c/findings/code/gct-archive-407-tnos/catalog.csv) contains 438. For each of the 438 published ellipses, we allowed any orbital phase independently at each of the 17 Subaru epochs. We projected the ellipse from the Subaru site using DE440s and minimized the angular separation from the measurement. The smallest maximum gap over the 17 exposures was 0.24° for GCT0010. Its listed perihelion is 40.66 AU, compared with 28.61 AU for SKB1601. This is a geometric comparison using rounded elements without their uncertainties.

The public verifier reproduces the orbit from the Subaru astrometry. The catalogue screens are separate checks against dated snapshots.
