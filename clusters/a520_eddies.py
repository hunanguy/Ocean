"""Abell 520 (the "train wreck"): each galaxy's own eddy against the lensing measured at its six places, the disputed
place with little light among them (v3.18 working file; not in the paper).

Keith, 6 Dec 11:46: "Run any test you need to wrap up stating in the document that we don't consider them to be patterns."
A520 is the one published case that could cut against the item as accepted (08:59): a lensing peak where the X-ray gas
is and few galaxies are (Mahdavi et al. 2007; Jee et al. 2012, 2014), which another team does not find (Clowe et al. 2012).

Measured (borrowed: their distances, h 0.7, 3.31 kpc per arcsec at z 0.201; masses within 150 kpc, 1e13 Msun):
  Clowe et al. 2012 (HST/ACS + Magellan), Table 2, zeta_c (mean inside 150 kpc less the mean in 1150-1500 kpc):
    P1 2.81+-0.67, P2 4.16+-0.67, P3 2.84+-0.64, P4 5.59+-0.68, P5 3.17+-0.66, P6 3.68+-0.68; gas (Table 1) 0.25, 0.40,
    0.69, 0.50, 0.44, 0.65.
  Jee et al. 2014 (same ACS data, their analysis), Table 1: P1 2.10+-0.43, P2 4.05+-0.28, P3 3.35+-0.34, P3' 3.94+-0.30,
    P4 4.23+-0.28, P5 2.93+-0.39; gas upper limits 0.23, 0.40, 0.74, 0.85, 0.34, 0.21. P3' is their new centroid of the
    peak with little light, about 1' south-west of P3. Rest-frame R light (Table 2, 1e11 Lsun): P1 1.52, P2 3.31, P3 0.98,
    P3' 0.38, P4 3.83, P5 2.53.
  Mahdavi et al. 2007: the whole within 710 kpc of P3, rest-frame B light 21.57e11 Lsun.
Galaxies: Girardi et al. 2008's 167 spectroscopic members (r', positions; 40% complete to r' 19 within 3'), filled out
(as bullet_jwst.py, my method) until the light in each of Jee et al.'s six circles equals their measured R light, then
until the light within 710 kpc of P3 equals Mahdavi et al.'s (B light x 1.2 to R, the ratio of Jee et al.'s R to B
light, borrowed). Added galaxies from a Schechter form (M*_R -21.5, alpha -1.2; borrowed), placed by resampling the
members' positions in the circle (or evenly where none are), with 20 kpc jitter. Members' R light from r' with a 0.5 mag
colour term (red galaxies, my estimate); only the split between listed and added galaxies depends on it.
Stars (borrowed): M/L_R 2.2 (about Taylor x 1.4, Coma's scale) and 1.6 (about Taylor x 1.0).
Gas (load, not bound matter for a river): one cloud, rho ~ (1 + r^2/rc^2)^-1, rc 250 kpc, at the X-ray peak (Mahdavi et
al.'s peak 3 position), scaled to Clowe et al.'s 0.69e13 inside 150 kpc of P3; the gas it puts in the other circles is
printed against the measured.
Eddies: as bullet_eddies.py (Keith's 28 Nov rule, f 1.0, reach V^2/a), a 0.8-9.6e-12 m/s^2; depths drawn about the
nearest of the bright places P1, P2, P4, P5 (rc 250 kpc; my pick); two draws.
The model's zeta_c is computed as Clowe et al.'s, at each paper's positions.
Usage: python3 a520_eddies.py members/a520_members_girardi2008.csv
"""
import sys, os, importlib.util, numpy as np
here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("be", os.path.join(here, "bullet_eddies.py"))
be = importlib.util.module_from_spec(spec); spec.loader.exec_module(be)
cc, cl, kpc, Mpc, Msun, G, GD = be.cc, be.cl, be.kpc, be.Mpc, be.Msun, be.G, be.GD

KPC_AS, DM, Z = 3.31, 39.97, 0.201
RA0, DEC0 = 73.5434, 2.9223                        # Mahdavi et al.'s peak 3 (X-ray peak), 04:54:10.41 +02:55:20.4
def hms(s): h, m, x = map(float, s.split(":")); return 15 * (h + m / 60 + x / 3600)
def dms(s): d, m, x = map(float, s.split(":")); return d + m / 60 + x / 3600
def sky(ra, dec): return (-(np.asarray(ra) - RA0) * np.cos(np.radians(DEC0)) * 3600 * KPC_AS * kpc,
                          (np.asarray(dec) - DEC0) * 3600 * KPC_AS * kpc)
CLOWE = {"P1": ("04:54:19.60", "02:57:49.09", 2.81, 0.67, 0.25), "P2": ("04:54:14.84", "02:57:06.25", 4.16, 0.67, 0.40),
         "P3": ("04:54:11.25", "02:55:37.28", 2.84, 0.64, 0.69), "P4": ("04:54:04.57", "02:53:58.60", 5.59, 0.68, 0.50),
         "P5": ("04:54:17.11", "02:55:30.09", 3.17, 0.66, 0.44), "P6": ("04:54:09.61", "02:53:55.90", 3.68, 0.68, 0.65)}
JEE = {"P1": ("04:54:20.76", "02:57:38.4", 2.10, 0.43, 0.23, 1.52), "P2": ("04:54:15.02", "02:57:09.2", 4.05, 0.28, 0.40, 3.31),
       "P3": ("04:54:11.07", "02:55:35.3", 3.35, 0.34, 0.74, 0.98), "P3'": ("04:54:07.51", "02:54:41.3", 3.94, 0.30, 0.85, 0.38),
       "P4": ("04:54:04.32", "02:53:51.0", 4.23, 0.28, 0.34, 3.83), "P5": ("04:54:16.53", "02:55:26.7", 2.93, 0.39, 0.21, 2.53)}
L_ALL_R = 21.57e11 * 1.2
R_AP, R1, R2 = 150 * kpc, 1150 * kpc, 1500 * kpc
AS = [0.8, 1.2, 1.7, 2.4, 3.4, 4.8, 6.8, 9.6]


def main(path):
    d = np.genfromtxt(path, delimiter=",", names=True, skip_header=1)
    d = d[(d["member"] == 1) & np.isfinite(d["rmag"])]
    x, y = sky(d["ra_deg"], d["dec_deg"])
    L = 10 ** (-0.4 * (d["rmag"] - DM - 0.5 - 4.61))          # rest R light (Sun R 4.61), my colour term
    rng = np.random.default_rng(11)
    Pc = {k: np.array(sky(hms(v[0]), dms(v[1]))) for k, v in CLOWE.items()}
    Pj = {k: np.array(sky(hms(v[0]), dms(v[1]))) for k, v in JEE.items()}
    print(f"members {len(x)}, listed R light {L.sum():.2e} Lsun; furthest {np.hypot(x, y).max()/kpc:.0f} kpc from the X-ray peak")
    # fill out
    Mg = np.linspace(-24.0, -16.0, 4001); phi = 10 ** (0.4 * (-1.2 + 1) * (-21.5 - Mg)) * np.exp(-10 ** (0.4 * (-21.5 - Mg)))
    cdf = np.cumsum(phi); cdf /= cdf[-1]
    def draw(n): return 10 ** (-0.4 * (np.interp(rng.uniform(size=n), cdf, Mg) - 4.61))
    X, Y, LL, tag = list(x), list(y), list(L), ["listed"] * len(x)
    for k in ["P3'", "P3", "P1", "P5", "P2", "P4"]:                  # smallest first, so overlaps are filled once
        c = Pj[k]; target = JEE[k][5] * 1e11
        have = sum(l for xx, yy, l in zip(X, Y, LL) if np.hypot(xx - c[0], yy - c[1]) < R_AP)
        inside = [(xx, yy) for xx, yy in zip(x, y) if np.hypot(xx - c[0], yy - c[1]) < R_AP]
        added = 0
        while have < target:
            l = min(draw(1)[0], target - have + 1e8)
            if inside:
                px, py = inside[rng.integers(len(inside))]; px += rng.normal(0, 20 * kpc); py += rng.normal(0, 20 * kpc)
            else:
                rr = R_AP * np.sqrt(rng.uniform()); th = rng.uniform(0, 2 * np.pi); px, py = c[0] + rr * np.cos(th), c[1] + rr * np.sin(th)
            if np.hypot(px - c[0], py - c[1]) >= R_AP:
                continue
            X.append(px); Y.append(py); LL.append(l); tag.append(k); have += l; added += 1
        print(f"  {k}: listed light {sum(l for xx, yy, l in zip(x, y, L) if np.hypot(xx - c[0], yy - c[1]) < R_AP):.2e},"
              f" measured {target:.2e}; {added} galaxies added")
    X, Y, LL = np.array(X), np.array(Y), np.array(LL)
    inner = np.hypot(X, Y) < 710 * kpc; have = LL[inner].sum()
    outside_ap = [(xx, yy) for xx, yy in zip(x, y) if np.hypot(xx, yy) < 710 * kpc and min(np.hypot(xx - c[0], yy - c[1]) for c in Pj.values()) > R_AP]
    added = 0; XA, YA, LA = [], [], []
    while have < L_ALL_R:
        l = draw(1)[0]; px, py = outside_ap[rng.integers(len(outside_ap))]
        px += rng.normal(0, 20 * kpc); py += rng.normal(0, 20 * kpc)
        if min(np.hypot(px - c[0], py - c[1]) for c in Pj.values()) < R_AP or np.hypot(px, py) > 710 * kpc:
            continue
        XA.append(px); YA.append(py); LA.append(l); have += l; added += 1
    X = np.r_[X, XA]; Y = np.r_[Y, YA]; LL = np.r_[LL, LA]
    print(f"  within 710 kpc of the X-ray peak: {added} more galaxies added outside the circles, to {L_ALL_R:.2e} Lsun in R; "
          f"galaxies in all {len(X)}")
    # gas cloud, scaled to Clowe's P3 gas
    rc = 250 * kpc; rg = np.linspace(0, 3 * Mpc, 6001); cdfg = np.cumsum(rg ** 2 / (1 + (rg / rc) ** 2)); cdfg /= cdfg[-1]
    n = 200000; rr = np.interp(rng.uniform(size=n), cdfg, rg); u = rng.normal(size=(n, 3)); u /= np.linalg.norm(u, axis=1)[:, None]
    gas = rr[:, None] * u
    in3 = np.hypot(gas[:, 0] - Pc["P3"][0], gas[:, 1] - Pc["P3"][1]) < R_AP
    mparcel = 0.69e13 * Msun / in3.sum()
    def gas_ap(c, R): return np.sum(np.hypot(gas[:, 0] - c[0], gas[:, 1] - c[1]) < R) * mparcel
    print("  gas in the circles, model / measured (1e13): " + "; ".join(
        f"{k} {gas_ap(Pc[k], R_AP)/Msun/1e13:.2f}/{CLOWE[k][4]:.2f}" for k in CLOWE))
    vol = rng.uniform(-3 * Mpc, 3 * Mpc, size=(700000, 3)); vol = vol[np.linalg.norm(vol, axis=1) < 3 * Mpc][:300000]
    s = dict(vol=vol, dvol=4 / 3 * np.pi * (3 * Mpc) ** 3 / len(vol), gas_xyz=gas, mparcel=mparcel)
    bright = [Pj[k] for k in ("P1", "P2", "P4", "P5")]

    def zc(px, py, w, c):
        r = np.hypot(px - c[0], py - c[1])
        return w[r < R_AP].sum() - R_AP ** 2 * w[(r > R1) & (r < R2)].sum() / (R2 ** 2 - R1 ** 2)

    for ML in (2.2, 1.6):
        Ms = ML * LL * Msun; V = (G * Ms * GD) ** 0.25
        print(f"\n[stars M/L_R {ML}] model zeta_c over measured, at Clowe's places (P1-P6) | at Jee's (P1-P5, P3'); "
              "then the model's M/L (lensing less gas, per R light) at the places with little light")
        best = {}
        for a in AS:
            resC, resJ = {k: [] for k in CLOWE}, {k: [] for k in JEE}
            for seed in (1, 2):
                r2 = np.random.default_rng(seed)
                Rn = np.min([np.hypot(X - b[0], Y - b[1]) for b in bright], axis=0)
                zz = []
                for R in Rn:
                    zmax = np.sqrt(max((3 * Mpc) ** 2 - R ** 2, 0)); zg = np.linspace(-zmax, zmax, 801)
                    ww = (1 + (R ** 2 + zg ** 2) / (250 * kpc) ** 2) ** -1.5; zz.append(r2.choice(zg, p=ww / ww.sum()))
                xyz = np.c_[X, Y, zz]
                Me, Re, ex = cc.eddies(s, Ms, xyz, V ** 2 / (a * 1e-12) / kpc, 1.0, True)
                ep, ew = cl.eddy_points(xyz, Me, Re, ex, r2, nn=300)
                px = np.r_[X, ep[:, 0], gas[:, 0]]; py = np.r_[Y, ep[:, 1], gas[:, 1]]
                w = np.r_[Ms, ew, np.full(len(gas), mparcel)]
                for k in CLOWE: resC[k].append(zc(px, py, w, Pc[k]) / Msun / 1e13)
                for k in JEE: resJ[k].append(zc(px, py, w, Pj[k]) / Msun / 1e13)
            mC = {k: np.mean(v) for k, v in resC.items()}; mJ = {k: np.mean(v) for k, v in resJ.items()}
            best[a] = (mC, mJ)
            print(f"  a {a}: Clowe " + " ".join(f"{k} {mC[k]/CLOWE[k][2]:.2f}" for k in CLOWE)
                  + " | Jee " + " ".join(f"{k} {mJ[k]/JEE[k][2]:.2f}" for k in JEE))
        # one lean for all places: chi^2 against each paper; and the place with little light against the rest
        print("  one lean for all places (chi^2 against each paper's errors):")
        for nm, P, M, res in (("Clowe", CLOWE, None, 0), ("Jee", JEE, None, 1)):
            ch = []
            for a in AS:
                m = best[a][res]
                ch.append(sum(((m[k] - P[k][2]) / P[k][3]) ** 2 for k in P))
            i = int(np.argmin(ch)); a = AS[i]; m = best[a][res]
            print(f"    {nm}: best a {a} (chi^2 {ch[i]:.1f} for {len(P)} places; at each a: " + " ".join(f"{c:.0f}" for c in ch) + ")")
            print("      at that a, model / measured (1e13): " + "; ".join(f"{k} {m[k]:.2f}/{P[k][2]:.2f}+-{P[k][3]:.2f}" for k in P))
            light = {k: JEE[k][5] for k in JEE} if res == 1 else None
            if light:
                print("      M/L_R (lensing less gas upper limit, per measured R light): " + "; ".join(
                    f"{k} model {(m[k]-P[k][4])*1e13/(light[k]*1e11):.0f} measured {(P[k][2]-P[k][4])*1e13/(light[k]*1e11):.0f}" for k in P))


if __name__ == "__main__":
    main(sys.argv[1])
