"""Does isolated-galaxy lensing allow the eddy to end where the clusters need it? (v3.18 working file; not in the paper.)
Data: Mistele et al. 2024 Table 1 (stacked lensing circular speeds of isolated KiDS-bright galaxies), late and early
types by baryonic-mass bin. Model as edge_fit.py: stars and gas as a point mass, the eddy of Eq. (15) out to a reach
Re; beyond Re everything inside acts as one mass. Mass factor f free per bin.
Neighbours: beyond 300 kpc photometric isolation lets satellites through, which raises the signal by about 30%
(Brouwer et al. 2021). Allowed here as a factor (1 + eta) on the model's turning beyond 300 kpc, eta free in [0, 0.3]
(my simple form; the real excess grows with radius).
Tests:
  1. per bin: chi^2 with no reach limit, and with the reach fixed at 600 and 700 kpc (what Coma, A1367 and A2199
     need, Taylor x1.4); the best reach and its 95% range;
  2. jointly: one reach for every galaxy, against a reach that grows with the eddy, Re = V^2 / a_end (the eddy ends
     where its own turning falls to a_end), with V^4 = G f Mb g_dagger.
Errors: statistical and systematic in quadrature; neighbouring radii treated as independent (no public covariance).
Usage: python3 reach_test.py mistele2024_t1.txt [rmax_kpc]
"""
import sys, numpy as np
G = 4.30091e-6; GD = 1.2e-10 / 3.2408e-14        # kpc (km/s)^2/Msun ; g_dagger in (km/s)^2/kpc
KMS2KPC_TO_SI = 3.2408e-14                        # (km/s)^2/kpc -> m/s^2


def g_tot(R, M):
    gN = G * M / R ** 2; c = (gN / GD) / np.sqrt(3); B = c * c + c * np.sqrt(c * c + 1)
    return gN + np.sqrt(gN * GD) / (1 + B)


def v2(R, M, Re, eta):
    g = np.where(R <= Re, g_tot(R, M), g_tot(Re, M) * Re ** 2 / R ** 2)
    return R * g * np.where(R > 300, 1 + eta, 1.0)


rows = {}
for l in open(sys.argv[1]):
    if l[:3] not in ("LTG", "ETG"): continue
    s = l[:24].strip(); R = float(l[25:32])
    for b in range(4):
        f = l[33 + 21 * b: 33 + 21 * b + 20].split()
        if len(f) == 3: rows.setdefault((s, b), []).append((R, *map(float, f)))
Mb = {"LTG": [10.08, 10.66, 10.95, 11.23], "ETG": [None, 10.68, 10.97, 11.30]}
rmax = float(sys.argv[2]) if len(sys.argv) > 2 else 2600
fgrid = 10 ** np.linspace(-0.4, 0.6, 81); egrid = np.linspace(0, 0.3, 7)
Regrid = np.r_[np.geomspace(150, 5000, 70), 1e9]
bins = []
for (s, b), d in sorted(rows.items()):
    if Mb[s][b] is None: continue
    d = np.array(d); d = d[(d[:, 0] >= 50) & (d[:, 0] <= rmax * 1.01)]
    R, V, es, ey = d.T; e = np.hypot(es, ey)
    bins.append((s, b, Mb[s][b], R, V, e))


def chi_bin(R, V, e, M0, Re_of_f):
    """chi^2 minimised over f and eta; Re may depend on f (callable) or be a number."""
    best = (np.inf, None, None)
    for f in fgrid:
        Re = Re_of_f(f) if callable(Re_of_f) else Re_of_f
        for eta in egrid:
            vm = np.sqrt(v2(R, f * M0, Re, eta)); c = np.sum(((vm - V) / e) ** 2)
            if c < best[0]: best = (c, f, eta)
    return best


print(f"fit 50 kpc to {rmax:.0f} kpc; neighbours' excess beyond 300 kpc free in [0, 0.3]")
print("bin            n  | no limit: chi2 f eta | reach 600: chi2 | reach 700: chi2 | best reach (95% range)")
tot = {"none": 0, 600: 0, 700: 0}
for s, b, lm, R, V, e in bins:
    M0 = 10 ** lm
    c0, f0, e0 = chi_bin(R, V, e, M0, 1e9)
    c6 = chi_bin(R, V, e, M0, 600)[0]; c7 = chi_bin(R, V, e, M0, 700)[0]
    prof = np.array([chi_bin(R, V, e, M0, Re)[0] for Re in Regrid])
    ok = Regrid[prof - prof.min() <= 4]
    rng = f"{ok.min():.0f}-{'none' if ok.max() > 1e8 else f'{ok.max():.0f}'}"
    print(f"{s} log Mb {lm:5.2f} {len(R):2d} | {c0:6.1f} {f0:.2f} {e0:.2f} | {c6:6.1f} | {c7:6.1f} | {Regrid[np.argmin(prof)] if prof.argmin() < len(Regrid)-1 else np.inf:.0f} ({rng})")
    tot["none"] += c0; tot[600] += c6; tot[700] += c7
print(f"all seven bins: chi2 no limit {tot['none']:.1f}; one reach 600 kpc {tot[600]:.1f}; 700 kpc {tot[700]:.1f}")

# one reach for all bins against Re = V^2 / a_end
print("\none reach for every galaxy (kpc): total chi2")
for Re in (300, 400, 500, 600, 700, 850, 1000, 1500, 2500):
    print(f"  {Re:5d}: {sum(chi_bin(R, V, e, 10 ** lm, Re)[0] for s, b, lm, R, V, e in bins):7.1f}")
print("eddy ends where its own turning falls to a_end (Re = V^2/a_end): total chi2; reach for V = 150, 200, 250 km/s")
for a_si in (0.5e-12, 0.75e-12, 1e-12, 1.25e-12, 1.5e-12, 2e-12, 3e-12, 4e-12, 6e-12, 1e-11):
    a = a_si / KMS2KPC_TO_SI
    tot_c = sum(chi_bin(R, V, e, 10 ** lm, lambda f, M0=10 ** lm: np.sqrt(np.sqrt(G * f * M0 * GD)) ** 2 / a)[0]
                for s, b, lm, R, V, e in bins)
    print(f"  a_end {a_si:.1e} m/s^2 ({a_si/1.2e-10:.3f} g_dagger): {tot_c:7.1f};  reach {150**2/a:.0f}, {200**2/a:.0f}, {250**2/a:.0f} kpc")
