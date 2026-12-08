"""Where in radius galaxies want more than Eq. (15) (v3.18 working file; not in the paper).
Mistele et al. 2024 Table 1 (lensing circular speeds of isolated galaxies, by type and baryonic-mass bin):
the mass factor f on their stars and gas that Eq. (15), with no edge, wants over 50-150, 150-400 and
400-1000 kpc separately. Photometric isolation is secure to about 300 kpc (Brouwer et al. 2021;
Mistele et al. 2024), so the inner range is the clean one.
Usage: python3 edge_fit_by_radius.py mistele2024_t1.txt
"""
import sys, numpy as np
G = 4.30091e-6; GD = 1.2e-10 / 3.2408e-14        # kpc (km/s)^2 / Msun ; g† in (km/s)^2/kpc
def g_tot(R, M):
    gN = G * M / R**2; c = (gN / GD) / np.sqrt(3); B = c*c + c*np.sqrt(c*c + 1)
    return gN + np.sqrt(gN * GD) / (1 + B)
rows = {}
for l in open(sys.argv[1]):
    if l[:3] not in ("All", "LTG", "ETG"): continue
    s = l[:24].strip(); R = float(l[25:32])
    for b in range(4):
        f = l[33 + 21*b: 33 + 21*b + 20].split()
        if len(f) == 3: rows.setdefault((s, b), []).append((R, *map(float, f)))
Mb = {"LTG": [10.08, 10.66, 10.95, 11.23], "ETG": [None, 10.68, 10.97, 11.30]}
fgrid = 10**np.linspace(-0.5, 0.8, 261)
print("mass factor wanted by Eq. 15 (no edge), by radial range; 1-sigma range in brackets")
for (s, b), d in sorted(rows.items()):
    if s not in Mb or Mb[s][b] is None: continue
    d = np.array(d); M0 = 10**Mb[s][b]; out = []
    for lo, hi in [(50, 150), (150, 400), (400, 1000)]:
        R, V, es, ey = d[(d[:, 0] >= lo) & (d[:, 0] < hi * 1.01)].T; e = np.hypot(es, ey)
        chi = np.array([np.sum((np.sqrt(R * g_tot(R, f * M0)) - V)**2 / e**2) for f in fgrid])
        ok = fgrid[chi <= chi.min() + 1]
        out.append(f"{fgrid[np.argmin(chi)]:.2f} [{ok.min():.2f}-{ok.max():.2f}] (n {len(R)})")
    print(f"{s} log Mb {Mb[s][b]}: 50-150 kpc {out[0]}; 150-400 {out[1]}; 400-1000 {out[2]}")
