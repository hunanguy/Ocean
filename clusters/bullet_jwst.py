"""The Bullet Cluster against the JWST lensing, with the member list filled out to the JWST stars (v3.18 working file;
not in the paper).

Builds on bullet_eddies.py (same eddies: each galaxy's own, Keith's 28 Nov rule, reach V^2/a, a 0.8-1.7e-12 m/s^2;
same distance scale and depth draws).
Measured lensing: Cha et al. 2025 (arXiv:2503.21870), JWST strong + weak lensing, free-form (no light-traces-mass
assumption), projected mass within 250 kpc of the southern main BCG 1.67 +- 0.14 and of the western (subcluster) BCG
0.87 +- 0.13 x 10^14; Zhang et al. 2026 (arXiv:2606.19454) Table I, same method, at 80, 100, 150 kpc. Peak offsets
(Cha et al.): western mass centroid 17.8 +- 0.7 kpc from its BCG (strong + weak), 4.1 +- 0.6 (strong alone).
Stars: Barrena et al. 2002's 78 listed members, filled out inside each 250 kpc circle up to Zhang et al.'s JWST
member-catalogue star masses (galaxies + faint galaxies, their Tables II and IV, canonical IMF: southern 0.031 + 0.013,
western 0.023 + 0.013 x 10^14), on the scale used at Coma (Taylor x 1.4, about 1.4 x canonical) and at 2.0 x canonical.
Added galaxies (my pick): masses drawn from a Schechter shape (alpha -1.23, Barrena et al.) below the faintest listed
member, placed as the listed members round that BCG are (their projected distances, resampled with 20 kpc jitter).
Intracluster light (Zhang et al., canonical IMF: 0.010 and 0.006 x 10^14 within 250 kpc) counted as load only, given
no eddy (whether intracluster stars are bound matter for a river is not ruled).
Gas: two readings, as load: the two-cloud model fitted to Clowe et al.'s plasma masses (bullet_eddies.py), and
Zhang et al.'s gas within each circle (Paraficz et al. 2016's model; hydrostatic, borrowed; they note it may be high).
Usage: python3 bullet_jwst.py members/bullet_members_barrena2002.csv
"""
import sys, os, importlib.util, numpy as np
here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("be", os.path.join(here, "bullet_eddies.py"))
be = importlib.util.module_from_spec(spec); spec.loader.exec_module(be)
cc, cl, kpc, Msun, G = be.cc, be.cl, be.kpc, be.Msun, be.G
from scipy.optimize import least_squares

RAD = np.array([80, 100, 150, 250])
LENS = {"south": (np.array([0.338, 0.475, 0.842, 1.670]), np.array([0.018, 0.035, 0.086, 0.140])),
        "west": (np.array([0.311, 0.409, 0.579, 0.870]), np.array([0.014, 0.025, 0.067, 0.130]))}      # 1e14
STARS_Z26 = {"south": 0.031 + 0.013, "west": 0.023 + 0.013}                                               # 1e14, canonical, within 250
ICL_Z26 = {"south": np.array([0.003, 0.004, 0.007, 0.010]), "west": np.array([0.002, 0.003, 0.004, 0.006])}
GAS_Z26 = {"south": np.array([0.079, 0.110, 0.270, 0.690]), "west": np.array([0.038, 0.059, 0.133, 0.370])}
KEY = {"south": "main BCG", "west": "sub BCG"}


def main(path):
    d = np.genfromtxt(path, delimiter=",", names=True, dtype=None, encoding="utf-8", skip_header=1)
    ra = np.array([be.hms(s) for s in d["ra"]]); de = np.array([be.dms(s) for s in d["dec"]]); x, y = be.sky(ra, de)
    I = np.array(d["B"], float) - np.array(d["B_I"], float)
    Lr = 10 ** (-0.4 * (I + 0.45 - be.DM + 2.5 * np.log10(1 + be.Z) - 4.65)); Lr[~np.isfinite(Lr)] = np.nanmedian(Lr)
    P = {k: np.array(be.sky(be.hms(a), be.dms(b))) for k, (a, b) in be.POS.items()}
    # gas clouds as in bullet_eddies.py
    cents = [P["main plasma"], P["sub plasma"]]; keys = list(be.MX)
    def resid(p):
        pars = [(10 ** p[0], p[1] * kpc), (10 ** p[2], p[3] * kpc)]
        return [(be.ap_mass_clouds(pars, cents, P[k], 100 * kpc) / Msun / 1e12 - be.MX[k]) / (0.1 * be.MX[k]) for k in keys]
    fit = least_squares(resid, [-22.0, 150, -22.3, 100], bounds=([-26, 10, -26, 10], [-18, 1500, -18, 1500]))
    gpars = [(10 ** fit.x[0], fit.x[1] * kpc), (10 ** fit.x[2], fit.x[3] * kpc)]
    gas_model = {k: np.array([be.ap_mass_clouds(gpars, cents, P[KEY[k]], R * kpc) for R in RAD]) / Msun / 1e14 for k in KEY}
    print("gas in the circles, Clowe-fit model / Zhang et al. (Paraficz) (1e14): "
          + "; ".join(f"{k} " + " ".join(f"{a:.3f}/{b:.3f}" for a, b in zip(gas_model[k], GAS_Z26[k])) for k in KEY))
    rng0 = np.random.default_rng(0)
    rng = np.random.default_rng(5); n = 200000; parts = []; masses = []
    for (rho0, rc), c in zip(gpars, cents):
        rg = np.linspace(0, be.RT, 6001); masses.append(np.trapezoid(4 * np.pi * rg ** 2 * rho0 / (1 + (rg / rc) ** 2), rg))
    for (rho0, rc), c, k in zip(gpars, cents, [int(n * m / sum(masses)) for m in masses]):
        rg = np.linspace(0, be.RT, 6001); cdf = np.cumsum(rg ** 2 / (1 + (rg / rc) ** 2)); cdf /= cdf[-1]
        rr = np.interp(rng.uniform(size=k), cdf, rg); u = rng.normal(size=(k, 3)); u /= np.linalg.norm(u, axis=1)[:, None]
        parts.append(rr[:, None] * u + np.array([c[0], c[1], 0.0]))
    gas_xyz = np.vstack(parts); mparcel = sum(masses) / len(gas_xyz)
    mid = (P["main BCG"] + P["sub BCG"]) / 2
    vol = rng.uniform(-be.RT, be.RT, size=(700000, 3)); vol = vol[np.linalg.norm(vol, axis=1) < be.RT][:300000] + np.array([mid[0], mid[1], 0.0])
    s = dict(vol=vol, dvol=4 / 3 * np.pi * be.RT ** 3 / len(vol), gas_xyz=gas_xyz, mparcel=mparcel)

    print("\nmodel over measured (Cha et al. / Zhang et al. lensing) within 80, 100, 150, 250 kpc; 'gas A' = Clowe-fit gas, "
          "'gas B' = Zhang et al.'s gas; stars filled out to the JWST totals; ICL as load")
    for scale, slab in ((1.4, "stars 1.4 x canonical (Coma's scale)"), (2.0, "stars 2.0 x canonical")):
        Ms0 = 2.0 * Lr * Msun * (scale / 1.4)          # listed galaxies: M/L 2.0 is the 1.4 x canonical scale
        # fill out each 250 kpc circle
        addx, addy, addm = [], [], []
        for k in KEY:
            r = np.hypot(x - P[KEY[k]][0], y - P[KEY[k]][1]); inside = r < 250 * kpc
            have = Ms0[inside].sum(); want = STARS_Z26[k] * 1e14 * Msun * scale; need = max(want - have, 0)
            mmin = 1e9 * Msun; mmax = Ms0[inside].min(); mstar = 10 ** 11.2 * Msun
            mg = np.geomspace(mmin, mmax, 400); w = (mg / mstar) ** (-1.23 + 1) * np.exp(-mg / mstar); w /= w.sum()
            tot = 0.0; n0 = len(addm)
            while tot < need:
                m = rng0.choice(mg, p=w); rr = rng0.choice(r[inside]) + rng0.normal(0, 20 * kpc); th = rng0.uniform(0, 2 * np.pi)
                addx.append(P[KEY[k]][0] + abs(rr) * np.cos(th)); addy.append(P[KEY[k]][1] + abs(rr) * np.sin(th)); addm.append(m); tot += m
            print(f"  [{slab}] {k}: listed stars within 250 kpc {have/Msun/1e12:.2f}e12, JWST total {want/Msun/1e12:.2f}e12;"
                  f" added {len(addm)-n0} galaxies, {need/Msun/1e12:.2f}e12")
        X = np.r_[x, addx]; Y = np.r_[y, addy]; Ms = np.r_[Ms0, addm]; V = (G * Ms * be.GD) ** 0.25
        for a in (0.8, 1.2, 1.7):
            res = {k: [] for k in KEY}; peaks = []
            for seed in (1, 2, 3):
                r2 = np.random.default_rng(seed)
                Rn = np.minimum(np.hypot(X - P["main BCG"][0], Y - P["main BCG"][1]), np.hypot(X - P["sub BCG"][0], Y - P["sub BCG"][1]))
                zz = []
                for R in Rn:
                    zmax = np.sqrt(max(be.RT ** 2 - R ** 2, 0)); zg = np.linspace(-zmax, zmax, 801)
                    ww = (1 + (R ** 2 + zg ** 2) / (250 * kpc) ** 2) ** -1.5; zz.append(r2.choice(zg, p=ww / ww.sum()))
                xyz = np.c_[X, Y, zz]
                Me, Re, ex = cc.eddies(s, Ms, xyz, V ** 2 / (a * 1e-12) / kpc, 1.0, True)
                ep, ew = cl.eddy_points(xyz, Me, Re, ex, r2, nn=600)
                for k in KEY:
                    pt = P[KEY[k]]; st = []; ed = []
                    for R in RAD:
                        st.append(Ms[np.hypot(X - pt[0], Y - pt[1]) < R * kpc].sum()); ed.append(ew[np.hypot(ep[:, 0] - pt[0], ep[:, 1] - pt[1]) < R * kpc].sum())
                    res[k].append((np.array(st) + np.array(ed)) / Msun / 1e14)
                # western peak: highest point of stars + eddies within 150 kpc of the western BCG (40 kpc smoothing)
                from scipy.ndimage import gaussian_filter
                gx = np.arange(-500, 1300, 10) * kpc; gy = np.arange(-500, 500, 10) * kpc; GX, GY = np.meshgrid(gx, gy)
                h = np.histogram2d(np.r_[Y, ep[:, 1]], np.r_[X, ep[:, 0]], weights=np.r_[Ms, ew],
                                   bins=[np.r_[gy, gy[-1] + 10 * kpc] - 5 * kpc, np.r_[gx, gx[-1] + 10 * kpc] - 5 * kpc])[0]
                Sm = gaussian_filter(h, 4.0); msk = np.hypot(GX - P["sub BCG"][0], GY - P["sub BCG"][1]) < 150 * kpc
                j = np.argmax(np.where(msk, Sm, -1)); peaks.append(np.hypot(GX.flat[j] - P["sub BCG"][0], GY.flat[j] - P["sub BCG"][1]) / kpc)
            line = f"  {slab}, a {a}:"
            for k in KEY:
                se = np.mean(res[k], 0); icl = ICL_Z26[k] * (scale / 1.0)
                m, e = LENS[k]
                A = (se + icl + gas_model[k]) / m; B = (se + icl + GAS_Z26[k]) / m
                line += f"\n      {k:5s} gas A " + " ".join(f"{v:.2f}" for v in A) + " | gas B " + " ".join(f"{v:.2f}" for v in B) \
                        + f"   (stars+eddies {se[-1]:.2f}e14 at 250 kpc)"
            line += f"\n      western peak {np.mean(peaks):.0f} kpc from its BCG (measured 17.8 +- 0.7)"
            print(line)


if __name__ == "__main__":
    main(sys.argv[1])
