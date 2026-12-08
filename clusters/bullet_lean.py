"""The lean at the Bullet Cluster's galaxies by the handback rule, from its own galaxies' stars, checked the same way at
Coma (v3.18 working file; not in the paper).

The rule as run on the load map (flows/laniakea/handback_map.py, 5 Dec): an eddy hands back where its own turning has
fallen to the lean a of the wide current at its place; its load is then k = g_dag / a times its bound matter, and the
lean is made by the same eddies, so a = a_b (1 + g_dag / a), with a_b the lean from bound matter alone, smoothed on the
map's scale (Gaussian, sigma 5 Mpc; also 8). Bound matter is stars only, as in the map. The map gave a at Coma of
1.40e-12 m/s^2 (sigma 5 Mpc, every eddy at k = g_dag / a_global), made by everything round Coma out to 230 Mpc.
This file asks how much of that a place's own galaxies make, and then what the Bullet's own galaxies make:
  Coma   members as in the cluster runs (SDSS spectroscopic, r < 17.77, within 3 Mpc and 3000 km/s; Taylor x 1.4;
         depths drawn as the gas), all of them, and only those within 0.55 Mpc of the centre (about the Bullet
         catalogue's reach round its galaxies), so that the two places can be compared like for like.
  Bullet members from bullet_members_canucs.py (CANUCS catalogue, to F277W 23; Taylor x 1.4), with Barrena et al.'s
         members outside the catalogue's field (M/L_r 2.0, about Taylor x 1.4); depths drawn as in bullet_eddies.py.
         The faint light between the galaxies (Zhang et al., canonical, within 250 kpc; Keith 6 Dec 09:48 read as stars
         of the brightest galaxies) is added to the three brightest galaxies.
The lean of a point load smoothed by a Gaussian of width sigma is G m [erf(x/sqrt2) - sqrt(2/pi) x exp(-x^2/2)] / r^2,
x = r / sigma; summed as vectors. Nothing round either place beyond its own listed galaxies is counted here.
Usage: python3 bullet_lean.py <members/members_all.csv> <members/bullet_members_canucs.csv> <members/bullet_members_barrena2002.csv>
"""
import sys, os, importlib.util, numpy as np
from scipy.special import erf
here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("be", os.path.join(here, "bullet_eddies.py"))
be = importlib.util.module_from_spec(spec); spec.loader.exec_module(be)
cb = be.cb; kpc, Mpc, Msun, G = be.kpc, be.Mpc, be.Msun, be.G
GD = 1.2e-10
ICL250 = {"north": 0.010e14, "south": 0.010e14, "west": 0.006e14}      # Zhang et al., canonical, within 250 kpc
A_MAP_COMA = 1.40e-12


def lean(xyz, m, pts, sig):
    out = np.zeros((len(pts), 3))
    for p in range(len(pts)):
        d = xyz - pts[p]; r = np.linalg.norm(d, axis=1); self_ = r < 1e-3 * kpc; r = np.where(self_, 1.0, r); x = r / sig
        f = np.where(self_, 0.0, G * m * (erf(x / np.sqrt(2)) - np.sqrt(2 / np.pi) * x * np.exp(-x ** 2 / 2)) / r ** 2)
        out[p] = (f[:, None] * d / r[:, None]).sum(0)
    return np.linalg.norm(out, axis=1)


def handback(ab):
    return 0.5 * (ab + np.sqrt(ab ** 2 + 4 * GD * ab))


def main(coma_path, canucs_path, barrena_path):
    rng = np.random.default_rng(3)
    # Coma
    cb.rng = rng
    s = cb.setup("COMA"); R, PA, logT, logB, _ = cb.members(coma_path, "COMA", s)
    Ms_c = 1.4 * 10 ** logT * Msun
    print(f"Coma: {len(R)} members, stars {Ms_c.sum()/Msun:.2e} Msun (Taylor x 1.4)")
    for seed in (1, 2):
        cb.rng = np.random.default_rng(seed); s = cb.setup("COMA")
        xyz = np.c_[R * np.sin(PA), R * np.cos(PA), [s["los"](x) for x in R]]
        for cut, lab in ((3 * Mpc, "all within 3 Mpc"), (0.55 * Mpc, "only within 0.55 Mpc")):
            k = R < cut
            for sig in (5, 8):
                ab_c = lean(xyz[k], Ms_c[k], np.zeros((1, 3)) + np.array([[0, 0, 0]]), sig * Mpc)[0]
                near = np.where(R < 0.5 * Mpc)[0]
                ab_g = np.median(lean(xyz[k], Ms_c[k], xyz[near], sig * Mpc))
                print(f"  depth draw {seed}, {lab:22s} sigma {sig} Mpc: a_b at the centre {ab_c:.2e}, a {handback(ab_c):.2e};"
                      f" at galaxies within 0.5 Mpc (median) a_b {ab_g:.2e}, a {handback(ab_g):.2e}  (map, everything: {A_MAP_COMA:.2e})")
    # Bullet
    d = np.genfromtxt(canucs_path, delimiter=",", names=True, dtype=None, encoding="utf-8", skip_header=1)
    x, y, Ms = d["x_kpc"] * kpc, d["y_kpc"] * kpc, 1.4 * d["Ms"] * Msun
    xmin, xmax, ymin, ymax = x.min(), x.max(), y.min(), y.max()
    b = np.genfromtxt(barrena_path, delimiter=",", names=True, dtype=None, encoding="utf-8", skip_header=1)
    bx, by = be.sky(np.array([be.hms(v) for v in b["ra"]]), np.array([be.dms(v) for v in b["dec"]]))
    I = np.array(b["B"], float) - np.array(b["B_I"], float)
    Lr = 10 ** (-0.4 * (I + 0.45 - be.DM + 2.5 * np.log10(1 + be.Z) - 4.65)); Lr[~np.isfinite(Lr)] = np.nanmedian(Lr)
    out = (bx < xmin) | (bx > xmax) | (by < ymin) | (by > ymax)
    print(f"\nBullet: {len(x)} catalogue members, stars {Ms.sum()/Msun:.2e} Msun (Taylor x 1.4); Barrena members outside the"
          f" catalogue's field {out.sum()}, stars {2.0*Lr[out].sum():.2e}; furthest {np.hypot(bx, by).max()/kpc:.0f} kpc from the northern cD")
    X = np.r_[x, bx[out]]; Y = np.r_[y, by[out]]; M = np.r_[Ms, 2.0 * Lr[out] * Msun]
    ctr = {"north": d["source"] == 7199001, "west": d["source"] == 7199002}
    js = np.where(np.hypot(d["x_kpc"] + 103, d["y_kpc"] + 130) < 30)[0]; jsouth = js[np.argmin(d["m277"][js])]
    C = {"north": np.where(ctr["north"])[0][0], "south": jsouth, "west": np.where(ctr["west"])[0][0]}
    M2 = M.copy()
    for k, j in C.items():
        M2[j] += 1.4 * ICL250[k] * Msun
    for seed in (1, 2):
        r2 = np.random.default_rng(seed)
        P = {k: np.array([X[j], Y[j]]) for k, j in C.items()}
        Rn = np.min([np.hypot(X - P[k][0], Y - P[k][1]) for k in ("north", "west")], axis=0)
        zz = []
        for Rr in Rn:
            zmax = np.sqrt(max(be.RT ** 2 - Rr ** 2, 0)); zg = np.linspace(-zmax, zmax, 801)
            w = (1 + (Rr ** 2 + zg ** 2) / (250 * kpc) ** 2) ** -1.5; zz.append(r2.choice(zg, p=w / w.sum()))
        xyz = np.c_[X, Y, zz]
        for lab, MM in (("galaxies", M), ("galaxies + faint light on the brightest", M2)):
            for sig in (5, 8):
                pts = np.array([xyz[C[k]] for k in ("north", "south", "west")])
                ab = lean(xyz, MM, pts, sig * Mpc)
                print(f"  depth draw {seed}, {lab:40s} sigma {sig} Mpc: a_b north {ab[0]:.2e} south {ab[1]:.2e} west {ab[2]:.2e};"
                      f" a north {handback(ab[0]):.2e} south {handback(ab[1]):.2e} west {handback(ab[2]):.2e}")
    print("\nthe lean at which the model matches the lensing at each place: bullet_canucs_run.py")


if __name__ == "__main__":
    main(*sys.argv[1:4])
