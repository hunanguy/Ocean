"""Coma's core: three tests of how the model is built (v3.18 working file; not in the paper).
Coma's eddies give 0.6-0.7 of the turning its hot gas needs inside 0.5 Mpc (cluster_budget_cf4.py). Before
reading that as the Ocean's, three shortcuts in the model are tested, one at a time and together:
  A. depths: galaxies placed in depth by their own measured concentration on the sky (a beta-model fitted to
     the members' projected positions, bright and faint separately), not by the gas's;
  B. faint galaxies: members fainter than SDSS's spectroscopic limit added from the members' own luminosity
     function (Schechter, fitted where complete), down to M_r = -16 and to -14 (my picks), placed as the faint
     members are, with stars' mass from the faintest complete members' colour;
  C. crowded eddies (Keith, 28 Nov 2026, ruling on the compressed eddy): Eq. (15) inside the room an eddy has
     among its neighbours, the rest of its load at the room's edge, so no eddy's load is lost to crowding.
Throughout, each eddy's load is spread as Eq. (15) far out spreads it, load density falling as 1/r^2 (load
inside r growing as r); cluster_budget_cf4.py's 3D print spread it evenly through the sphere instead, which
under-placed load in the middle (corrected here).
Distances, gas and the rest as cluster_budget_cf4.py (CF4 distance; isothermal beta gas; stars Taylor x1.4 or Bell;
each eddy carries what an isolated galaxy of the same stars carries, Eq. 15 to R_iso with mass factor f).
Usage: python3 coma_core.py <members csv with a cluster label in the first column>
  options (environment): COMA_FR="1.0:700,1.0:1000" (mass factor:R_iso pairs; default 1.2:700,1.2:1000);
  COMA_CASES="C,A+B(-16)+C" (cases by their label before any colon; default all)
"""
import sys, os, importlib.util, numpy as np
from scipy.optimize import minimize
from scipy.spatial import cKDTree
here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("cb", os.path.join(here, "cluster_budget_cf4.py"))
cb = importlib.util.module_from_spec(spec); spec.loader.exec_module(cb)
c, kpc, Mpc, Msun, G = cb.c, cb.kpc, cb.Mpc, cb.Msun, cb.G
NAME = "COMA"


def members_full(path, s):
    d = np.genfromtxt(path, delimiter=",", names=True, dtype=None, encoding="utf-8")
    cols = d.dtype.names
    lab = np.array([str(x).strip().strip("'").upper() for x in d[cols[0]]]); m = lab == NAME
    ra, de, z = d["ra"][m], d["dec"][m], d["z"][m]
    g_, r_, i_ = d[cols[4]][m], d[cols[5]][m], d[cols[6]][m]
    ok = (r_ < 18.5) & (g_ - i_ > -0.5) & (g_ - i_ < 2.0)
    ra, de, z, g_, r_, i_ = ra[ok], de[ok], z[ok], g_[ok], r_[ok], i_[ok]
    z0 = s["z0"]; Dc = Mpc * cb.dcom(NAME); DA, DL = Dc / (1 + z0), Dc * (1 + z0)
    dmod = 5 * np.log10(DL / (10 * 3.0857e16))
    cosang = (np.sin(np.radians(de)) * np.sin(np.radians(s["de0"])) +
              np.cos(np.radians(de)) * np.cos(np.radians(s["de0"])) * np.cos(np.radians(ra - s["ra0"])))
    R = DA * np.arccos(np.clip(cosang, -1, 1))
    PA = np.arctan2(np.cos(np.radians(de)) * np.sin(np.radians(ra - s["ra0"])),
                    np.cos(np.radians(s["de0"])) * np.sin(np.radians(de)) - np.sin(np.radians(s["de0"])) * np.cos(np.radians(de)) * np.cos(np.radians(ra - s["ra0"])))
    Mi, Mr, gi = i_ - dmod, r_ - dmod, g_ - i_
    keep = (np.abs(z - z0) * 2.998e5 / (1 + z0) < 3000) & (R < 3 * Mpc)
    return dict(R=R[keep], PA=PA[keep], Mr=Mr[keep], Mi=Mi[keep], gi=gi[keep])


def fit_beta(R):
    """Projected profile Sigma ~ (1+R^2/rc^2)^-a fitted to positions inside 3 Mpc (maximum likelihood)."""
    Rm = 3 * Mpc; Rg = np.linspace(0, Rm, 4001)
    def nll(p):
        rc, a = np.exp(p[0]) * kpc, p[1]
        pdf = lambda x: x * (1 + (x / rc) ** 2) ** (-a)
        return -(np.log(pdf(R)).sum() - len(R) * np.log(np.trapezoid(pdf(Rg), Rg)))
    r = minimize(nll, [np.log(200), 1.0], method="Nelder-Mead")
    return np.exp(r.x[0]), r.x[1]          # rc in kpc, a


def depth_sampler(rc_kpc, a, rng):
    """3D density (1+r^2/rc^2)^-(a+1/2) that projects to the fitted profile; draws a depth for a given R."""
    rc = rc_kpc * kpc; p = a + 0.5; rt = cb.rt
    def draw(R):
        zmax = np.sqrt(max(rt ** 2 - R ** 2, 0)); zz = np.linspace(-zmax, zmax, 1001)
        w = (1 + (R ** 2 + zz ** 2) / rc ** 2) ** (-p); return rng.choice(zz, p=w / w.sum())
    return draw


def schechter_fit(M, Mlim):
    M = M[M < Mlim]
    def nll(p):
        Ms, al = p; x = 10 ** (-0.4 * (M - Ms)); Mg = np.linspace(-25, Mlim, 2000); xg = 10 ** (-0.4 * (Mg - Ms))
        return -(((al + 1) * np.log(x) - x).sum() - len(M) * np.log(np.trapezoid(xg ** (al + 1) * np.exp(-xg), Mg)))
    return minimize(nll, [-21.5, -1.2], method="Nelder-Mead").x


def eddies(s, Ms, xyz, Riso, f, boundary):
    """Each galaxy's eddy as in cluster_budget.run, with the 28 Nov rule as an option. Returns Me (Eq. 15 inside
    the room), Re (its reach), extra (load put at the room's edge under the rule)."""
    n = len(xyz); tree = cKDTree(xyz)
    dv, jv = tree.query(s["vol"]); dg, jg = tree.query(s["gas_xyz"])
    budget = cb.eddy_load(f * Ms, Riso * kpc)
    ov = np.argsort(jv); jvs, dvs = jv[ov], dv[ov]; vs = np.searchsorted(jvs, np.arange(n + 1))
    og = np.argsort(jg); jgs, dgs = jg[og], dg[og]; gs = np.searchsorted(jgs, np.arange(n + 1))
    Re = np.empty(n); Me = np.empty(n); extra = np.zeros(n)
    for k in range(n):
        dvi = np.sort(dvs[vs[k]:vs[k + 1]]); dgi = np.sort(dgs[gs[k]:gs[k + 1]])
        Rq = np.maximum((3 * np.searchsorted(dvi, cb.Rgrid) * s["dvol"] / (4 * np.pi)) ** (1 / 3), kpc)
        L = cb.eddy_load(Ms[k] + np.searchsorted(dgi, cb.Rgrid) * s["mparcel"], Rq)
        if (L >= budget[k]).any():
            j = np.argmax(L >= budget[k]); Re[k], Me[k] = Rq[j], L[j]
        else:
            Re[k], Me[k] = Rq[-1], L[-1]
            if boundary: extra[k] = budget[k] - L[-1]
    return Me, Re, extra


def loads(s, Ms, xyz, Me, Re, extra, rq3, RRc, rng):
    """3D load inside spheres rq3 and projected load inside cylinders RRc: stars, gas, eddies (1/r^2 inside the
    reach; the 28 Nov extra on a shell at the reach)."""
    o3 = np.zeros(len(rq3)); o2 = np.zeros(len(RRc)); nn = 300
    for p, M_, R_, X_ in zip(xyz, Me, Re, extra):
        u = rng.normal(size=(nn, 3)); u /= np.linalg.norm(u, axis=1)[:, None]
        pts = p + (R_ * rng.uniform(size=nn))[:, None] * u            # load inside r grows as r
        r3 = np.linalg.norm(pts, axis=1); r2 = np.hypot(pts[:, 0], pts[:, 1])
        o3 += M_ * (r3[:, None] < rq3).mean(0); o2 += M_ * (r2[:, None] < RRc).mean(0)
        if X_ > 0:
            sh = p + R_ * u; r3 = np.linalg.norm(sh, axis=1); r2 = np.hypot(sh[:, 0], sh[:, 1])
            o3 += X_ * (r3[:, None] < rq3).mean(0); o2 += X_ * (r2[:, None] < RRc).mean(0)
    rs = np.linalg.norm(xyz, axis=1); rp = np.hypot(xyz[:, 0], xyz[:, 1]); rg = np.linalg.norm(s["gas_xyz"], axis=1)
    o3 += np.array([Ms[rs < R].sum() for R in rq3]) + np.array([(rg < R).sum() for R in rq3]) * s["mparcel"]
    o2 += np.array([Ms[rp < R].sum() for R in RRc]) + s["gas2"]
    return o3, o2


FR = [(float(a.split(":")[0]), int(a.split(":")[1])) for a in os.environ.get("COMA_FR", "1.2:700,1.2:1000").split(",")]


def main(path):
    rng = np.random.default_rng(11)
    s = cb.setup(NAME); g = members_full(path, s); sc = cb.scale(NAME)
    Mlim = -17.2                                    # members complete brighter than this (SDSS r < 17.77)
    bright = g["Mr"] < -19.5
    rcb, ab = fit_beta(g["R"][bright]); rcf, af = fit_beta(g["R"][~bright])
    rcg_gas = cb.CL[NAME][5] * sc
    print(f"Coma: {len(g['R'])} members; distance {cb.dcom(NAME):.1f} Mpc comoving")
    print(f"projected concentration (beta model): bright (M_r<-19.5, {bright.sum()}) core {rcb:.0f} kpc, slope {ab:.2f}; "
          f"faint ({(~bright).sum()}) core {rcf:.0f} kpc, slope {af:.2f}; the gas: core {rcg_gas:.0f} kpc, slope {3*cb.CL[NAME][4]-0.5:.2f}")
    Msch, al = schechter_fit(g["Mr"], Mlim)
    print(f"members' luminosity function (M_r < {Mlim}): M* {Msch:.2f}, alpha {al:.2f}")
    Mg_ = np.linspace(-25, -12, 4000); x = 10 ** (-0.4 * (Mg_ - Msch)); phi = x ** (al + 1) * np.exp(-x)
    Nobs = (g["Mr"] < Mlim).sum()
    norm = Nobs / np.trapezoid(phi[Mg_ < Mlim], Mg_[Mg_ < Mlim])
    faintc = (g["Mr"] > -18.0) & (g["Mr"] < Mlim)
    gi_f = np.median(g["gi"][faintc]); ri_f = np.median((g["Mr"] - g["Mi"])[faintc])
    print(f"faintest complete members (-18 < M_r < {Mlim}): median g-i {gi_f:.2f}, r-i {ri_f:.2f}")
    drawb, drawf = depth_sampler(rcb, ab, rng), depth_sampler(rcf, af, rng)
    rq3 = np.array([0.25, 0.5, 1.0, 2.0, 2.9 * sc]) * Mpc; RRc = cb.RR
    T, b, rcg, ne0 = cb.CL[NAME][3:]
    need3 = c.g_obs(rq3, T, b, rcg * sc) * rq3 ** 2 / G; need2 = s["need"]
    print("need, isothermal gas (1e14): 3D at " + " ".join(f"{r/Mpc:.2f}" for r in rq3) + " Mpc: " + " ".join(f"{m/Msun/1e14:.2f}" for m in need3)
          + f"; galaxy motions at {2.9*sc:.2f} Mpc: {14.0*sc:.1f} +- {4.2*sc:.1f}")
    print("columns: 3D load over need at " + ", ".join(f"{r/Mpc:.2f}" for r in rq3) + " Mpc | cylinders over need at 0.5, 1, 1.5, 2 Mpc")

    def build_positions(depth_mode, faint_to):
        R, PA = g["R"], g["PA"]
        if depth_mode == "gas":
            zz = np.array([s["los"](r) for r in R])
        else:
            zz = np.array([drawb(r) if br else drawf(r) for r, br in zip(R, bright)])
        xyz = np.c_[R * np.sin(PA), R * np.cos(PA), zz]
        Mi = g["Mi"]; gi = g["gi"]
        if faint_to is not None:
            sel = (Mg_ >= Mlim) & (Mg_ < faint_to)
            Nadd = int(round(norm * np.trapezoid(phi[sel], Mg_[sel])))
            Mr_add = rng.choice(Mg_[sel], Nadd, p=phi[sel] / phi[sel].sum())
            # positions: the faint members' fitted profile, inside 3 Mpc
            Rg = np.linspace(0, 3 * Mpc, 4001); pdf = Rg * (1 + (Rg / (rcf * kpc)) ** 2) ** (-af); cdf = np.cumsum(pdf); cdf /= cdf[-1]
            Ra = np.interp(rng.uniform(size=Nadd), cdf, Rg); PAa = rng.uniform(0, 2 * np.pi, Nadd)
            za = np.array([drawf(r) for r in Ra])
            xyz = np.vstack([xyz, np.c_[Ra * np.sin(PAa), Ra * np.cos(PAa), za]])
            Mi = np.r_[Mi, Mr_add - ri_f]; gi = np.r_[gi, np.full(Nadd, gi_f)]
        return xyz, Mi, gi

    only = os.environ.get("COMA_CASES")
    cases = [("baseline (depths as gas)", "gas", None, False),
             ("A: depths as galaxies", "gal", None, False),
             ("B: faint to -16", "gas", -16.0, False),
             ("B: faint to -14", "gas", -14.0, False),
             ("C: 28 Nov rule", "gas", None, True),
             ("A+B(-16)+C", "gal", -16.0, True),
             ("A+B(-14)+C", "gal", -14.0, True)]
    if only: cases = [cs for cs in cases if cs[0].split(":")[0] in only.split(",")]
    for lab, dm, ft, bd in cases:
        xyz, Mi, gi = build_positions(dm, ft)
        for sname, logM in (("Taylor x1.4", 1.15 + 0.70 * gi - 0.4 * Mi + np.log10(1.4)),
                            ("Bell", -0.152 + 0.518 * gi - 0.4 * (Mi - 4.56))):
            Ms = 10 ** logM * Msun
            for f, Riso in FR:
                Me, Re, ex = eddies(s, Ms, xyz, Riso, f, bd)
                o3, o2 = loads(s, Ms, xyz, Me, Re, ex, rq3, RRc, rng)
                print(f"{lab:26s} n {len(xyz):4d} {sname:11s} R_iso {Riso:4d}: " + " ".join(f"{a:.2f}" for a in o3 / need3)
                      + " | " + " ".join(f"{a:.2f}" for a in o2 / need2) + f" f {f}  (crowded {np.mean(ex > 0) * 100 if bd else np.nan:.0f}%, median reach {np.median(Re) / kpc:.0f} kpc)")


if __name__ == "__main__":
    main(sys.argv[1])
