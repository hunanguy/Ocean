# Laniakea's watershed from the Ocean's own load (v3.18)

The Ocean's load map, built for the galaxy-clusters item: where eddies hand back, the lean of the wide current at each place, and the tests for rivers. Not in the paper. Each script takes the repository root and reads `flows/2mrs/2mrs.tsv` and `flows/cf4/`; most need numpy, scipy and pandas, and load `laniakea_ledge.py` from beside them.

- `laniakea_ledge.py`: builds the load from 2MRS: each galaxy's stars plus its eddy by Eq. (15). It takes the share and the lean by the paper's rule (§12.7), finds the basins, the high ground and the divide near us, and compares the lean with CF4's measured motions. `python3 laniakea_ledge.py <repo root>`; about a minute.
- `laniakea_checks.py`: leftover motion by load quarter, for groups with one distance method and with several, against simulated distance errors; and every Dupuy & Courtois 2023 attractor and repeller against the load map.
- `lean_at_galaxies.py`: the lean at every 2MRS galaxy, and at the Milky Way, Coma, A1367 and A2199.
- `handback_map.py`: the load map with each eddy handing back where its own turning has fallen to the lean at its place (reach V²/a), solved by repetition.
- `handback_far.py`: the same out to 380 Mpc, for A1795 and A2029.
- `river_streams.py`: whether rivers show in Laniakea's measured motions. `python3 river_streams.py <repo root> [nsim]`
- `river_drop.py`: how much slower time is made at a place than on the high ground above it, against the lean its eddies need. The test failed: depth runs against the needed lean, and the bend shows no steady order.

Nothing from another framework goes in: no fitted matter density, no growth factor, no prior. The borrowed steps are listed at the head of each script.
