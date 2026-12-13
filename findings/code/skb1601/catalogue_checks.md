# SKB1601 — Known-Object & Duplicate Catalogue Checks

**Checked UTC:** 2026-12-13  
**Candidate working ID:** `SKB1601` (internal discovery queue label `HSC20_KBO_11_3NIGHT`)  
**Orbit screened:** 17-position two-opposition Subaru HSC (`T09`) DE440s orbit (`a = 49.285 AU`, `e = 0.420`, `q = 28.609 AU`, `i = 9.889°`, `Ω = 320.944°`, `ω = 241.258°`) plus the conditional 20-position planning orbit.

## Summary of Screened Catalogues

| Source / Snapshot | Records Screened | Match Window / Scope | Closest Entry | Result |
|---|---:|---|---|---|
| **Full MPCORB** (local snapshot, SHA-256 `e90f4b0769b849b9...`) | `1,599,111` elliptic orbits | 5 anchor epochs (`54620, 55020, 191280, 201044, 207204`) | `2004 XQ190` at `6,559.3″` (`1.82°`, max across 5 epochs; `3,328″–6,559″`) | **No match** |
| **JPL SBDB outer/distant catalogue** | `10,018` objects | All 17 epochs (`Feb16`, `Nov19`, `Jan20`, `all_17`) | `2006 HN122` at `2,809″` (`0.78°`, Feb 2016); `1999 DZ7` at `11,816″` (`3.28°`, all 17) | **No match** |
| **MPC Isolated Tracklet File (ITF)** (local snapshot, SHA-256 `e7ec6b356dbb367d...`) | `8,960,910` lines (`53` screened near path) | `5″`, `30″`, `300″` at observation times | `108.7″` (`695`, `2013-03-14`, unrelated) | **No match** (`0` within `30″`) |
| **Historical short-arc & comet check** | `9,889` objects / `19,389` dates (`4,688` short arcs) | `60″` and `600″` | None within `600″` (`130` entries missing elements) | **No match** |
| **SkyDex repository** (offline snapshot commit `ed3b720`) | `600` findings (`76` time-tagged moving + `433` stationary/undated) | Exact epoch for moving; 2012–2026 track for stationary | `82347d3c` (`ZL00001`, `i = 33.3°`) at `1.36°` (finding coord) / `1.07°` (DECam observation) | **No match** |
| **SkyDex moving-object position table** (includes all 11 DECam batch & 172 time-tagged GCT objects) | `7,964` time-tagged positions across `264` objects | Exact timestamp separation | `82347d3c` (`ZL00001`) at `1.066°` (`2022-04-24`) | **No match** |
| **GCT 424-object catalogue** (full orbital geometry check) | `424` objects | `(a, e, q, i, Ω, ω)` comparison | `GCT0010` (`a = 55.69 AU`, `e = 0.270`, `q = 40.66 AU`, `i = 10.69°`; `Δq = 12.0 AU`) | **No match** |

## Limitations & Scope

- Local orbit comparisons evaluate nominal catalogue orbits and cannot exclude private/unreleased MPC submissions, very short-arc objects with multi-degree ephemeris uncertainty, or newly submitted objects added after the 2026-12-12/13 local catalogue snapshots.
- No unpublished coordinates of `SKB1601` were transmitted to external web cone-search services during these checks.
- Discovery priority and official designation remain open pending MPC SARC review and formal MPC processing.
