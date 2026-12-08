# Where galaxies crowd (v3.18)

Settles what 3.17 listed as the first item that would kill the framework, galaxy clusters. Where galaxies crowd, each keeps its own eddy, which among neighbors carries the same load in less room (§6, "Where galaxies crowd"). What astronomers call a cluster of galaxies is neither a pattern the Ocean makes nor a pattern of its patterns. These are the calculations behind that; none is in the paper itself.

Every script runs on numpy (and scipy where it says so). Scripts that take "a members csv with a cluster label in the first column" read `members/members_all.csv`.

## The member lists (`members/`)

- `members_all.csv`: the SDSS SpecPhoto members of Coma (within 105′), A1367, A2199, A2147, A1795 and A2029 (within about 3 Mpc of the Reiprich & Böhringer 2002 centers, ±3,000 km/s) in one file, the cluster label first (cl, ra, dec, z, model g r i, Petrosian r). The per-place files from 3.17 are kept beside it.
- `bullet_members_barrena2002.csv`: the Bullet Cluster's spectroscopic members, Barrena et al. 2002.
- `bullet_members_canucs.csv`: the Bullet Cluster's members drawn from the CANUCS JWST/HST catalogue (Rihtaršič et al. 2026, CC BY 4.0) by `bullet_members_canucs.py`. The catalogue itself (about 50 MB) is not included; it is at canfar.net.
- `a520_members_girardi2008.csv`: Abell 520's spectroscopic members, Girardi et al. 2008.

## Six places against their hot gas

- `cluster_budget_cf4.py`: any of the six run forward on Cosmicflows-4's distances, the same scale as `flows/laniakea/`. `python3 cluster_budget_cf4.py members/members_all.csv [cluster ...]`
- `six_rule.py`: the six with the rule for crowded eddies (same load, less room) beside the old handling.
- `coma_core.py`: Coma's core, three tests of how the model is built (depths, faint galaxies, how an eddy's load is spread).
- `cool_core_check.py`: A1795 and A2029 against their measured, not isothermal, masses (Vikhlinin et al. 2006).
- `reach_cut.py`, `reach_aend.py`, `aend_checks.py`: whether a shallow member list, and the turning at which an eddy ends, change what each place needs. `aend_checks.py` takes a scratch folder as its second argument.
- `rule2_cases.py`: each galaxy's own eddy only, against one eddy round the whole crowd, and both, at Coma, A1367 and A2199.

## The bending of light

- `okabe_fig12.py`: reads Okabe et al. 2014's Figure 12 (Coma's projected mass by radius) from the paper's vector paths. Needs PyMuPDF and arXiv:1304.2399v2. Its table is already copied into `coma_lensing.py`.
- `coma_lensing.py`: Coma's eddies against those measured points, not a profile fitted to them. `python3 coma_lensing.py members/members_all.csv`
- `bullet_eddies.py`, `bullet_jwst.py`: the Bullet Cluster with Barrena's members, against Bradač et al. 2006 and Cha et al. 2025. `python3 bullet_eddies.py members/bullet_members_barrena2002.csv`. Their "main place" is the main crowd's northern cD (Clowe et al.'s "main cluster BCG"); see `bullet_canucs_run.py` for the comparison at all three places.
- `bullet_members_canucs.py`: draws the members from the CANUCS catalogue. `python3 bullet_members_canucs.py <catalogue.fits> members/bullet_members_canucs.csv` (needs astropy).
- `bullet_canucs_run.py`: the Bullet Cluster on its real galaxies, at the northern cD, the southern cD and the western brightest galaxy. `python3 bullet_canucs_run.py members/bullet_members_canucs.csv members/bullet_members_barrena2002.csv`
- `bullet_lean.py`: the lean at the Bullet's galaxies from its own galaxies' stars, checked the same way at Coma. `python3 bullet_lean.py members/members_all.csv members/bullet_members_canucs.csv members/bullet_members_barrena2002.csv`
- `a520_eddies.py`: Abell 520 against the lensing of Clowe et al. 2012 and of Jee et al. 2014 at its six places. `python3 a520_eddies.py members/a520_members_girardi2008.csv`

## Helpers

Several scripts load others beside them (`coma_core.py`, `cluster_budget_cf4.py`, `bullet_eddies.py`), so keep the folder together. The 3.17 working files (`coma*.py`, `cluster_budget.py`, `mw_edge*.py`, `coma-first-pass.md`, `six-clusters.md`) are kept as they were.

Reference notes for the sources the paper cites and for the member lists are in `references/`.
