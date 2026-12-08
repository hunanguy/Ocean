"""The Bullet Cluster on its real galaxies: each galaxy's own eddy against the measured lensing at the three brightest
galaxies (v3.18 working file; not in the paper).

Replaces bullet_jwst.py's made-up galaxies with the JWST/HST catalogue's members (bullet_members_canucs.py), and puts
the comparison at the right places. Correction (6 Dec): Clowe et al.'s "main cluster BCG" (06:58:35.3 -55:56:56.3),
used as the main place in bullet_eddies.py and bullet_jwst.py, is the main crowd's NORTHERN cD; Bradac et al.'s
measurements are centred on the SOUTHERN cD, 167 kpc to the south-east (their gas-peak offsets, 1.06' and 0.84', are
1.10' and 0.83' from it). So the earlier runs compared the model at the northern cD with lensing measured about the
southern one (Bradac) and with Zhang et al.'s southern numbers. Here all three places are run.

Members: bullet_members_canucs.py's list (spectroscopic, bright galaxies on the colour line, photometric to F277W 23;
Taylor x 1.0 in the file), with Barrena et al.'s members outside the catalogue's field (M/L_r 2.0, about Taylor x 1.4,
divided by 1.4 to Taylor x 1.0). Run at Taylor x 1.4 (Coma's scale) and x 1.0.
Faint light between the galaxies (Zhang et al., canonical, within 250 kpc: north 0.010, south 0.010, west 0.006 x 10^14):
Keith, 6 Dec 09:48: "Generally speaking stars do not spread through galaxies without mergers which would have the
effect of combining galaxies." Read as stars of the brightest galaxies: added to their bound matter, so to their eddies
(main run); the earlier treatment, load only, as the variant. Either way its stars are counted in the circles where
Zhang et al. measured them (their radial values), not at the galaxy's point.
Gas, as load (not bound matter for a river, Keith 08:07): A, the two clouds fitted to Clowe et al.'s plasma masses
(bullet_eddies.py); B, Zhang et al.'s gas in each circle (Paraficz et al.'s model).
Eddies: as bullet_eddies.py (Keith's 28 Nov rule, f 1.0, reach V^2/a), a from 0.8 to 9.6 x 10^-12 m/s^2; two depth draws,
each galaxy's depth drawn about the nearest of the three brightest galaxies (rc 250 kpc), which are placed at depth 0
(my pick: the brightest galaxies at their crowds' middles; the earlier runs drew their depths too).
Measured: Zhang et al. Table I (JWST strong lensing, Cha et al.'s method) within 80, 100, 150, 250 kpc of each place;
Bradac et al. 2006 within 250 kpc of the southern cD 2.8 +- 0.2 and of the western BCG 2.3 +- 0.2 x 10^14; their
mass peaks (0.26', -0.01') from the southern cD and (-0.05', 0.00') from the western BCG (x west, y north);
Cha et al.'s western mass centroid 17.8 +- 0.7 kpc (strong + weak), 4.1 +- 0.6 (strong alone) from the western BCG.
Usage: python3 bullet_canucs_run.py members/bullet_members_canucs.csv members/bullet_members_barrena2002.csv
"""
import sys, os, importlib.util, numpy as np
from scipy.optimize import least_squares
from scipy.ndimage import gaussian_filter, maximum_filter
here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("be", os.path.join(here, "bullet_eddies.py"))
be = importlib.util.module_from_spec(spec); spec.loader.exec_module(be)
cc, cl, kpc, Msun, G = be.cc, be.cl, be.kpc, be.Msun, be.G

RAD = np.array([80, 100, 150, 250])
LENS = {"north": (np.array([0.338, 0.486, 0.898, 1.590]), np.array([0.012, 0.024, 0.070, 0.140])),
        "south": (np.array([0.338, 0.475, 0.842, 1.670]), np.array([0.018, 0.035, 0.086, 0.140])),
        "west": (np.array([0.311, 0.409, 0.579, 0.870]), np.array([0.014, 0.025, 0.067, 0.130]))}      # 1e14
BRADAC = {"south": 2.8, "west": 2.3}
ICL = {"north": np.array([0.003, 0.003, 0.006, 0.010]), "south": np.array([0.003, 0.004, 0.007, 0.010]),
       "west": np.array([0.002, 0.003, 0.004, 0.006])}                    # 1e14 within 80/100/150/250 (Zhang, canonical)
GAS_Z26 = {"north": np.array([0.080, 0.125, 0.276, 0.721]), "south": np.array([0.079, 0.110, 0.270, 0.690]),
           "west": np.array([0.038, 0.059, 0.133, 0.370])}
PEAK_B = {"south": np.array([0.26, -0.01]) * 60 * be.KPC_AS, "west": np.array([-0.05, 0.00]) * 60 * be.KPC_AS}
AS = [0.8, 1.2, 1.7, 2.4, 3.4, 4.8, 6.8, 9.6]


def main(canucs_path, barrena_path):
    d = np.genfromtxt(canucs_path, delimiter=",", names=True, dtype=None, encoding="utf-8", skip_header=1)
    x, y, M1 = d["x_kpc"] * kpc, d["y_kpc"] * kpc, d["Ms"] * Msun
    b = np.genfromtxt(barrena_path, delimiter=",", names=True, dtype=None, encoding="utf-8", skip_header=1)
    bx, by = be.sky(np.array([be.hms(v) for v in b["ra"]]), np.array([be.dms(v) for v in b["dec"]]))
    I = np.array(b["B"], float) - np.array(b["B_I"], float)
    Lr = 10 ** (-0.4 * (I + 0.45 - be.DM + 2.5 * np.log10(1 + be.Z) - 4.65)); Lr[~np.isfinite(Lr)] = np.nanmedian(Lr)
    out = (bx < x.min()) | (bx > x.max()) | (by < y.min()) | (by > y.max())
    X = np.r_[x, bx[out]]; Y = np.r_[y, by[out]]; MT = np.r_[M1, 2.0 / 1.4 * Lr[out] * Msun]       # Taylor x 1.0
    js = np.where(np.hypot(d["x_kpc"] + 103, d["y_kpc"] + 130) < 30)[0]
    C = {"north": np.where(d["source"] == 7199001)[0][0], "south": js[np.argmin(d["m277"][js])],
         "west": np.where(d["source"] == 7199002)[0][0]}
    P = {k: np.array([X[j], Y[j]]) for k, j in C.items()}
    print(f"members: {len(x)} from the catalogue + {out.sum()} of Barrena's outside its field; stars {MT.sum()/Msun:.2e} Msun (Taylor x 1.0)")
    print("places (kpc, x west, y north, about the northern cD): " + "; ".join(f"{k} ({P[k][0]/kpc:.0f}, {P[k][1]/kpc:.0f})" for k in P))
    print("stars in the brightest galaxies (Taylor x 1.0): " + ", ".join(f"{k} {MT[j]/Msun:.2e}" for k, j in C.items()))
    # gas clouds as bullet_eddies.py (Clowe's positions; the main-BCG aperture there is the northern cD's)
    Pc = {k: np.array(be.sky(be.hms(a), be.dms(bb))) for k, (a, bb) in be.POS.items()}
    cents = [Pc["main plasma"], Pc["sub plasma"]]; keys = list(be.MX)
    def resid(p):
        pars = [(10 ** p[0], p[1] * kpc), (10 ** p[2], p[3] * kpc)]
        return [(be.ap_mass_clouds(pars, cents, Pc[k], 100 * kpc) / Msun / 1e12 - be.MX[k]) / (0.1 * be.MX[k]) for k in keys]
    fit = least_squares(resid, [-22.0, 150, -22.3, 100], bounds=([-26, 10, -26, 10], [-18, 1500, -18, 1500]))
    gpars = [(10 ** fit.x[0], fit.x[1] * kpc), (10 ** fit.x[2], fit.x[3] * kpc)]
    gasA = {k: np.array([be.ap_mass_clouds(gpars, cents, P[k], R * kpc) for R in RAD]) / Msun / 1e14 for k in P}
    print("gas in the circles, Clowe-fit / Zhang (1e14): " + "; ".join(f"{k} " + " ".join(f"{a:.3f}/{c:.3f}" for a, c in zip(gasA[k], GAS_Z26[k])) for k in P))
    rng = np.random.default_rng(5); n = 200000; parts = []; masses = []
    for (rho0, rc), c in zip(gpars, cents):
        rg = np.linspace(0, be.RT, 6001); masses.append(np.trapezoid(4 * np.pi * rg ** 2 * rho0 / (1 + (rg / rc) ** 2), rg))
    for (rho0, rc), c, k in zip(gpars, cents, [int(n * m / sum(masses)) for m in masses]):
        rg = np.linspace(0, be.RT, 6001); cdf = np.cumsum(rg ** 2 / (1 + (rg / rc) ** 2)); cdf /= cdf[-1]
        rr = np.interp(rng.uniform(size=k), cdf, rg); u = rng.normal(size=(k, 3)); u /= np.linalg.norm(u, axis=1)[:, None]
        parts.append(rr[:, None] * u + np.array([c[0], c[1], 0.0]))
    gas_xyz = np.vstack(parts); mparcel = sum(masses) / len(gas_xyz)
    mid = (P["north"] + P["west"]) / 2
    vol = rng.uniform(-be.RT, be.RT, size=(700000, 3)); vol = vol[np.linalg.norm(vol, axis=1) < be.RT][:300000] + np.array([mid[0], mid[1], 0.0])
    s = dict(vol=vol, dvol=4 / 3 * np.pi * be.RT ** 3 / len(vol), gas_xyz=gas_xyz, mparcel=mparcel)

    gx = np.arange(-600, 1300, 10) * kpc; gy = np.arange(-600, 600, 10) * kpc; GX, GY = np.meshgrid(gx, gy)
    for scale, icl_bound in ((1.4, True), (1.0, True), (1.4, False)):
        lab = f"Taylor x {scale}, faint light " + ("with the brightest galaxies" if icl_bound else "as load only")
        Ms = scale * MT.copy(); Mb = Ms.copy()        # Ms: the galaxies' stars as listed; Mb: bound matter for the eddies
        if icl_bound:
            for k, j in C.items():
                Mb[j] += scale * ICL[k][-1] * 1e14 * Msun
        V = (G * Mb * be.GD) ** 0.25
        print(f"\n[{lab}] model over measured within 80/100/150/250 kpc (JWST lensing, Zhang Table I); gas A | gas B; "
              "then 250 kpc against Bradac; highest points")
        stars = {k: np.array([Ms[np.hypot(X - P[k][0], Y - P[k][1]) < R * kpc].sum() for R in RAD]) / Msun / 1e14 + scale * ICL[k] for k in P}
        print("  stars, faint light included where it lies (Zhang), within 80/100/150/250: " + "; ".join(f"{k} " + " ".join(f"{v:.3f}" for v in stars[k]) for k in P))
        r250 = {k: [] for k in P}
        for a in AS:
            res = {k: [] for k in P}; pk = {k: [] for k in ("north", "south", "west")}; locs = []
            for seed in (1, 2):
                r2 = np.random.default_rng(seed)
                Rn = np.min([np.hypot(X - P[k][0], Y - P[k][1]) for k in P], axis=0)
                zz = []
                for R in Rn:
                    zmax = np.sqrt(max(be.RT ** 2 - R ** 2, 0)); zg = np.linspace(-zmax, zmax, 801)
                    ww = (1 + (R ** 2 + zg ** 2) / (250 * kpc) ** 2) ** -1.5; zz.append(r2.choice(zg, p=ww / ww.sum()))
                zz = np.array(zz); zz[list(C.values())] = 0.0          # the three brightest galaxies at their crowds' middles
                xyz = np.c_[X, Y, zz]
                Me, Re, ex = cc.eddies(s, Mb, xyz, V ** 2 / (a * 1e-12) / kpc, 1.0, True)
                ep, ew = cl.eddy_points(xyz, Me, Re, ex, r2, nn=600)
                for k in P:
                    pt = P[k]; tot = []
                    for R in RAD:
                        tot.append(Ms[np.hypot(X - pt[0], Y - pt[1]) < R * kpc].sum() + ew[np.hypot(ep[:, 0] - pt[0], ep[:, 1] - pt[1]) < R * kpc].sum())
                    res[k].append(np.array(tot) / Msun / 1e14)
                h = np.histogram2d(np.r_[Y, ep[:, 1]], np.r_[X, ep[:, 0]], weights=np.r_[Ms, ew],
                                   bins=[np.r_[gy, gy[-1] + 10 * kpc] - 5 * kpc, np.r_[gx, gx[-1] + 10 * kpc] - 5 * kpc])[0]
                Sm = gaussian_filter(h, 4.0)
                loc = (Sm == maximum_filter(Sm, size=9)) & (np.hypot(GX - P["south"][0], GY - P["south"][1]) < 100 * kpc)
                top = Sm[np.hypot(GX - P["north"][0], GY - P["north"][1]) < 150 * kpc].max()
                if loc.any():
                    j = np.argmax(np.where(loc, Sm, -1)); locs.append((GX.flat[j] - P["south"][0], GY.flat[j] - P["south"][1], Sm.flat[j] / top))
                for k in pk:
                    msk = np.hypot(GX - P[k][0], GY - P[k][1]) < 150 * kpc
                    j = np.argmax(np.where(msk, Sm, -1)); pk[k].append(np.array([GX.flat[j] - P[k][0], GY.flat[j] - P[k][1]]) / kpc)
            line = f"  a {a}:"
            for k in P:
                se = np.mean(res[k], 0); icl = ICL[k] * scale          # the faint light's stars, where Zhang measured them
                m, e = LENS[k]
                A = (se + icl + gasA[k]) / m; B = (se + icl + GAS_Z26[k]) / m
                r250[k].append((se[-1] + icl[-1] + gasA[k][-1], se[-1] + icl[-1] + GAS_Z26[k][-1]))
                line += f"\n      {k:5s} A " + " ".join(f"{v:.2f}" for v in A) + " | B " + " ".join(f"{v:.2f}" for v in B)
                if k in BRADAC:
                    line += f" | Bradac 250: A {(se[-1]+icl[-1]+gasA[k][-1])/BRADAC[k]:.2f} B {(se[-1]+icl[-1]+GAS_Z26[k][-1])/BRADAC[k]:.2f}"
            for k in pk:
                v = np.mean(pk[k], 0); line += f"\n      highest point within 150 kpc of the {k} galaxy: ({v[0]:+.0f}, {v[1]:+.0f}) kpc, {np.hypot(*v):.0f} kpc"
                if k in PEAK_B:
                    line += f" (Bradac: ({PEAK_B[k][0]:+.0f}, {PEAK_B[k][1]:+.0f}), {np.hypot(*PEAK_B[k]):.0f} kpc)"
            if locs:
                v = np.mean(locs, 0); line += (f"\n      a peak of its own near the south galaxy (local highest point within 100 kpc) in {len(locs)} of 2 draws:"
                                              f" ({v[0]/kpc:+.0f}, {v[1]/kpc:+.0f}) kpc, height {v[2]:.2f} of the northern one")
            else:
                line += "\n      no peak of its own within 100 kpc of the south galaxy"
            print(line)
        # the lean at which the model matches each lensing set within 250 kpc (log interpolation)
        print("  lean (1e-12 m/s^2) at which the model's 250 kpc mass matches (gas A / gas B):")
        for k in P:
            for nm, val in (("JWST", LENS[k][0][-1]),) + ((("Bradac", BRADAC[k]),) if k in BRADAC else ()):
                outs = []
                for g in (0, 1):
                    mm = np.array([t[g] for t in r250[k]])
                    if mm.max() < val or mm.min() > val:
                        outs.append(f"outside {AS[0]}-{AS[-1]} ({mm.min()/val:.2f}-{mm.max()/val:.2f} of it)")
                    else:
                        outs.append(f"{np.exp(np.interp(np.log(val), np.log(mm[::-1]), np.log(np.array(AS)[::-1]))):.1f}")
                print(f"      {k:5s} {nm:6s}: " + " / ".join(outs))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
