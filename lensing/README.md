# The eddy's edge from stacked lensing of isolated galaxies

- `mistele2024_t1.txt`: Mistele et al. 2024, ApJL 969, L3, Table 1 (machine-readable; journal download).
- `edge_fit.py`: fits Eq. (15) out to an edge, with everything inside acting as one mass beyond it. `python3 edge_fit.py mistele2024_t1.txt 1000`
- `edge_fit_by_radius.py` (v3.18): the mass factor Eq. (15) wants over 50–150, 150–400 and 400–1000 kpc separately; photometric isolation is secure to about 300 kpc, so the inner range is the clean one. `python3 edge_fit_by_radius.py mistele2024_t1.txt`
- `reach_test.py` (v3.18): whether isolated-galaxy lensing lets the eddy end where the crowded places need it to. `python3 reach_test.py mistele2024_t1.txt [rmax_kpc]`
