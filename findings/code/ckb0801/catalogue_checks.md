# CKB0801 identification checks

Updated 16 December 2026 · CFHT ZwCl 0628 field (`CAND_22`), Subaru HSC and CTIO DECam.

**No catalogue track examined accounts for the 26 positions.** A foreground object could still contaminate an individual exposure. These tests cannot exclude poorly determined or unpublished orbits or establish discovery priority.

## At each exposure

The [query log](catalogue_epochs.csv) lists the measured coordinates, midpoint UTC, observatory, counts, nearest nominal positions and query URLs for all 26 exposures. Both services returned results or an explicit empty response at every epoch on 15 December 2026. Separations are great-circle distances in arcseconds from the measured position, computed from the coordinates returned. Rerunning the links can give different results as catalogues change.

- **[SkyBoT](https://ssp.imcce.fr/webservices/skybot/api/conesearch/).** The 10′ cones used `-observer` with MPC code 568, T09 or W84 and `-filter=0` to include uncertain predictions. This replaces earlier links that used `-loc` and gave geocentric results. For eight positions of five main-belt control asteroids in the W84 cones, the corrected coordinates agree with JPL Horizons to 0.012″–0.047″. This compares two predictions. The image measurements are described below.
- **Nearest nominal position.** Of 321 SkyBoT returns including repeat visits, the nearest was (175438) 2006 QX31, 19.91″ away in the Subaru exposure on 6 January 2019. Its reported position error was 0.129″. In the first February 2021 exposure the nearest was 2015 KZ370 at 248.23″.
- **Uncertain predictions.** For 20 returns involving ten main-belt or near-Earth objects, the reported error equalled or exceeded the separation. The log names them in `skybot_err_ge_sep`. For example, 2025 MQ92 was 115.53″ away on 21 January 2021 with a reported error of 933.84″. This comparison uses a scalar error and cannot quantify the probability of a chance alignment. Objects whose nominal positions lie outside the cones need not be returned.
- **[JPL Small-Body Identification](https://ssd-api.jpl.nasa.gov/doc/sb_ident.html).** Two-pass TNO searches used the same stations and midpoints, a half-width of 0.60° in each coordinate and no magnitude cut. Fifteen fields returned no TNO. The other eleven each contained one, either (678865) 2017 YK3 in November 2009 or (612081) 1998 WG24 in the nine DECam exposures. The closest was 1998 WG24 at 674.5″ (11.24′) in exposure 964159. A search box does not establish detector coverage.

## Orbit and tracklet files on 15 December 2026

- **[MPCORB](https://minorplanetcenter.net/iau/MPCORB/MPCORB.DAT.gz).** We propagated 1,600,052 elliptic orbits to 13 December 2009 (CFHT 1147861) and kept the 8,228 within 5° of the measurement. We ranked these by their largest separation over all 26 epochs. The smallest such maximum was 2.288° for 2002 XE91, whose separations ranged from 1.630° to 2.288°. An orbit outside the initial 5° cone cannot improve that maximum. This approximate screen used heliocentric two-body motion, DE440s observer positions relative to the Sun and iterative light time. It omits planetary perturbations of the catalogue objects and their covariances.
- **[Isolated Tracklet File](https://minorplanetcenter.net/iau/ITF/itf.txt.gz).** Of 8,929,321 input lines, 768,303 had dates in 1998–2026 and RA from 05h up to 09h, covering the predicted track. We interpolated the geocentric DE440s solution from the 26 positions on a half-day grid and compared at each recorded UTC. None fell within 60″. The nearest observation was `P10KXkV` at 207.1″ on 3 January 2019 (F51).
- **[MPC Check Near-Duplicates (CND) API](https://docs.minorplanetcenter.net/mpc-ops-docs/apis/cnd/).** Queried `https://data.minorplanetcenter.net/api/cnd` across all 26 positions (43 `obs80` records covering `568`/`T14`, `T09`/`568`, and `W84`) at the maximum thresholds of ±60 s and 10″. Returned **0 matches** in published MPC observations (positive control `K10CM6D` returned 2 hits at 0.0 s and 0.005″).

SHA-256 of the compressed files, in the same order as above

```text
9c1578b09751daa7aeb6ed31290de7b3f91e600cbd43062b0904200c61a70480  MPCORB.DAT.gz
03ec141e852ea9aa1b9fa4f72f02f9fea238933c0665d58759000d2db4b91353  itf.txt.gz
```

**[JPL Small-Body Database](https://ssd-api.jpl.nasa.gov/sbdb_query.api?fields=full_name%2Cclass%2Ca%2Ce%2Ci%2Com%2Cw%2Cma%2Cepoch&full-prec=true&sb-cdata=%7B%22AND%22%3A%5B%22a%7CGE%7C10%22%5D%7D).** A separate query for semimajor axes of at least 10 AU returned 10,020 records across all classes. Applying the same approximate two-body comparison to the 10,019 complete records over all 26 epochs again gave 2002 XE91, with a maximum separation of 2.288°. The remaining record, 2002 PD153, lacked mean anomaly. Its nominal MPCORB positions were over 137° away. The catalogues can share observations.

## SkyDex and field checks

- **SkyDex astrometry.** At [revision 7ef90150](https://github.com/macrogrants/skydex/tree/7ef90150c417e8e8847f6d3d04a0f732db765f0e), 193 other PSV files under `findings/code/` and 32 under `findings/followups/` supplied 6,672 time-tagged positions. We propagated the 26-position solution to their UTC epochs with geocentric DE440s positions and iterative light time. The closest was `GCT0004` at 3.0183° on 2 March 2019. This compares observed positions and does not search for alternative orbital linkages.
- **First CFHT field.** The SkyDex checker flagged WISEA J062952.65+245251.2 in NED at 10.2″, Gaia DR3 3383597505197363968 at 12.1″ and 2019 GP127 at 179.4″. These are nearby catalogue entries. None coincides with the first position or explains the moving track. The Gaia DR3 source has no listed proper motion, so its separation refers to the catalogue position. Direct Gaia archive queries found only that source within 15″ in DR3 and DR4, no two-body orbit in either release and no DR4 exoplanet candidate associated with it. The automated literature check has no standard designation to search.

- **Literature.** Separate searches in OpenAlex, arXiv and Zenodo found no results for the exact label `CKB0801` or the coordinate pairs of the first CFHT and first February 2021 measurements at the quoted precision. These narrow searches can miss a different designation, epoch or rounding.

## Earlier comparison with the first 17 positions

- **GCT catalogue (457 orbits).** Using the barycentric elements in `findings/code/gct-archive-407-tnos/catalog.csv` at `4c142322`, we allowed the orbital phase to vary independently at each of the 17 epochs. At each epoch we projected each ellipse from the observing site and minimized angular separation, then ranked orbits by the largest of the 17 minima. A 0.5° eccentric-anomaly grid gave 0.248° for `GCT0548`. Refining around each grid minimum gave **0.151°** for the same object. Its rounded elements (a = 43.626 AU, e = 0.0964, i = 2.167°) differ from the fitted elements of CKB0801. This geometric comparison lacks orbital uncertainties, epochs and phase constraints.

## Known objects as controls

The [control table](decam_known_objects.csv) gives positions and offsets from [JPL Horizons](https://ssd.jpl.nasa.gov/horizons/) using astrometric ICRF directions from W84 at each UTC midpoint. The comparison uses the actual detector footprints. The same exposure can place a comparison object on a different CCD. These checks test timing and astrometric calibration, and cannot exclude a local centroid bias at CKB0801.

- **1998 WG24** fell off the active array on 9 December 2019. On 10 December, 21 January 2021 and the two 7 February exposures its measured separations from Horizons were 0.025″, 0.114″, 0.034″ and 0.099″. All four use different detectors from CKB0801.
- **(32094) 2000 KX32** on 9 December and **(156156) 2001 TM95** in the first February exposure share CKB0801's CCD. The fits include trailing for the fast asteroids. Three flagged KX32 pixels outside its 11 × 11 core are masked. TM95 moved 0.747″ against 0.763″ predicted over 103.057 s across the two February images.
- On the March detectors **(433861)** gives 0.106″ on 14 March, and **(250138)** gives 0.066″ and 0.065″ on 17 March. The much brighter (2043) gives 0.013″ and 0.006″ with poorer profile fits. Blank mask counts indicate that the eight-pixel count was not recorded.
- **CFHT MegaPrime controls ([cfht_known_objects.csv](cfht_known_objects.csv)).** Nine clean trailed-Gaussian measurements of five numbered asteroids across all four CFHT nights — (204182) 2004 BZ52 (four frames on 2 Nov 2008, 0.059″–0.072″), (216412) 2008 RF54 (14 Nov 2009, 0.058″), (544565) 2014 WO124 (two frames on 13 Dec 2009, 0.046″–0.064″), (76384) 2000 FE (9 Jan 2010 `g` on the same CCD `ccd25`, 0.028″) and (130212) 2000 AD220 (9 Jan 2010 `r`, 0.018″) — match JPL Horizons (`T14@399`) to **0.018″–0.072″** (median 0.059″). Two additional star-blended control measurements ((76729) 2000 JZ39 3.7″ from an r = 16.5 star; (76384) 2000 FE `r` 0.8″ from an r = 20.9 star) were omitted from the clean table.

The [verifier](verify_ckb0801_orbit.py) reproduces the orbit from the nine review files. Catalogue queries are separate.
