"""cluster_budget.py on one distance scale with Laniakea (v3.18): CF4's own group distances in place of cz/70.
Where CF4 has a group distance (DMzp) it is used (luminosity distance, Mpc); A2147 has none in CF4, so cz/74,
CF4's own nearby expansion rate (read from CF4 in flows/laniakea). Gas fits rescale with distance at fixed angle
(core radius as D, central density as D^-1/2); the member list, stars' masses and the 3 Mpc sphere follow.
The eddies' mass factor f is run at 1.0, 1.2 and 1.5: 1.5 is the November value, from lensing out to 1 Mpc, which
for early types includes the outer excess where photometric isolation lets neighbours through; 1.1-1.24 is what
the heavier early-type bins want inside 150 kpc (lensing/edge_fit, Mistele et al. 2024). For Coma the 3D load
inside spheres is also printed against the isothermal gas need and galaxy motions (Lokas & Mamon 2003, 14.0e14
within 2.9 Mpc at h70, both scaled with distance).
Usage: python3 cluster_budget_cf4.py <members csv with a cluster label in the first column> [cluster ...]
"""
"""Any cluster run forward the way Coma was (coma_budget.py), with nothing set from the cluster:
each member galaxy's eddy carries the load an isolated galaxy with the same stars carries (Eq. 15
out to the isolated reach R_iso, mass factor f; from stacked lensing, Mistele et al. 2024); in the
cluster it holds its own region and takes in the hot gas there until its load reaches that amount.
Compared with the turning the hot gas needs (isothermal beta model, hydrostatic balance).

Usage: python3 cluster_budget.py <members csv with columns cl,ra,dec,z,g,r,i,petro_r> [cluster ...]
Gas: Chen et al. 2007 Table 1 (single beta model; rc and n0 converted from h50 to h70), centers and
redshifts from Reiprich & Bohringer 2002 Table 3. Coma uses Sanders 2003 / Reiprich 2001 (h70).
Borrowed steps: stars' mass from population models (Taylor 2011 x1.4 to the lensing paper's scale for
ellipticals; Bell 2003), no k-corrections (z < 0.08), distances cz/H0 with H0 = 70, single isothermal
beta models (cool-core clusters A1795, A2029, A2199 are fitted better by double beta models), galaxy
depths placed as the gas, SDSS spectroscopic limit r < 17.77 (shallower in absolute terms for the
more distant clusters).
"""
import sys, os, importlib.util, numpy as np
from scipy.spatial import cKDTree
spec = importlib.util.spec_from_file_location("coma", os.path.join(os.path.dirname(os.path.abspath(__file__)), "coma.py"))
c = importlib.util.module_from_spec(spec); spec.loader.exec_module(c)
kpc, Mpc, Msun, G = c.kpc, c.Mpc, c.Msun, c.G
h50to70_r, h50to70_n = 0.5 / 0.7, (0.7 / 0.5) ** 0.5
# name: ra, dec, z (RB02 Table 3); T keV, beta, rc kpc (h70), n_e0 cm^-3 (h70)
CL = {
 "COMA":  (194.9468, 27.9388, 0.0232, 8.21, 0.705, 275.0, 3.64e-3),
 "A1367": (176.1903, 19.7030, 0.0216, 3.55, 0.695, 383 * h50to70_r, 0.15e-2 * h50to70_n),
 "A2199": (247.1586, 39.5477, 0.0302, 4.10, 0.655, 139 * h50to70_r, 0.83e-2 * h50to70_n),
 "A2147": (240.5628, 15.9586, 0.0351, 4.91, 0.444, 237 * h50to70_r, 0.17e-2 * h50to70_n),
 "A1795": (207.2201, 26.5944, 0.0616, 6.00, 0.596, 78 * h50to70_r, 2.88e-2 * h50to70_n),
 "A2029": (227.7331, 5.7450, 0.0767, 8.70, 0.582, 83 * h50to70_r, 3.90e-2 * h50to70_n),
}
rng = np.random.default_rng(7)
DL_CF4 = {"COMA": 95.1, "A1367": 91.0, "A2199": 125.8, "A1795": 266.8, "A2029": 351.9}   # CF4 group DMzp, Mpc
def dcom(name):
    z0 = CL[name][2]
    return DL_CF4[name] / (1 + z0) if name in DL_CF4 else 2.998e5 * z0 / 74.0
def scale(name):   # comoving distance against the cz/70 the gas fits assume
    return dcom(name) / (2.998e5 * CL[name][2] / 70.0)
eddy_load = lambda M, R: c.g_eddy(G * M / R**2) * R**2 / G
Rgrid = np.geomspace(5, 3000, 300) * kpc
RR = np.array([0.5, 1.0, 1.5, 2.0]) * Mpc
rt = 3 * Mpc

def setup(name):
    ra0, de0, z0, T, b, rcg, ne0 = CL[name]
    sc = scale(name); rcg = rcg * sc; ne0 = ne0 * sc ** -0.5
    rc = rcg * kpc
    rho_gas = lambda x: c.mu_e * c.mp * ne0 * 1e6 * (1 + (x / rc) ** 2) ** (-1.5 * b)
    A = 3 * b * T * c.keV / (c.mu * c.mp)
    rho_tot = lambda x: A / (4 * np.pi * G) * (x**2 + 3 * rc**2) / (x**2 + rc**2) ** 2
    need = np.array([c.project_density(rho_tot, R, rt) for R in RR])
    gas2 = np.array([c.project_density(rho_gas, R, rt) for R in RR])
    Mg = c.M_gas(rt, b, rcg, ne0)
    rg = np.linspace(0, rt, 4001); cdf = np.cumsum(4 * np.pi * rg**2 * rho_gas(rg)); cdf /= cdf[-1]
    n = 200000; rr = np.interp(rng.uniform(size=n), cdf, rg)
    u = rng.normal(size=(n, 3)); u /= np.linalg.norm(u, axis=1)[:, None]
    gas_xyz = rr[:, None] * u
    vol = rng.uniform(-rt, rt, size=(600000, 3)); vol = vol[np.linalg.norm(vol, axis=1) < rt][:300000]
    wz = lambda R: (lambda zz: rng.choice(zz, p=(w := rho_gas(np.sqrt(R**2 + zz**2))) / w.sum()))(
        np.linspace(-np.sqrt(max(rt**2 - R**2, 0)), np.sqrt(max(rt**2 - R**2, 0)), 1001))
    return dict(need=need, gas2=gas2, gas_xyz=gas_xyz, mparcel=Mg / n, vol=vol, dvol=4 / 3 * np.pi * rt**3 / len(vol),
                los=wz, z0=z0, ra0=ra0, de0=de0, Mgas=Mg)

def members(path, name, s, Mr_lim=None):
    d = np.genfromtxt(path, delimiter=",", names=True, dtype=None, encoding="utf-8")
    cols = d.dtype.names
    lab = np.array([str(x).strip().strip("'").upper() for x in d[cols[0]]])
    m = lab == name
    ra, de, z = d["ra"][m], d["dec"][m], d["z"][m]
    g_, r_, i_ = d[cols[4]][m], d[cols[5]][m], d[cols[6]][m]
    ok = (r_ < 18.5) & (g_ - i_ > -0.5) & (g_ - i_ < 2.0)
    ra, de, z, g_, r_, i_ = ra[ok], de[ok], z[ok], g_[ok], r_[ok], i_[ok]
    z0 = s["z0"]; Dc = c.Mpc * dcom(name)
    DA, DL = Dc / (1 + z0), Dc * (1 + z0)
    dmod = 5 * np.log10(DL / (10 * 3.0857e16))
    cosang = (np.sin(np.radians(de)) * np.sin(np.radians(s["de0"])) +
              np.cos(np.radians(de)) * np.cos(np.radians(s["de0"])) * np.cos(np.radians(ra - s["ra0"])))
    R = DA * np.arccos(np.clip(cosang, -1, 1))
    PA = np.arctan2(np.cos(np.radians(de)) * np.sin(np.radians(ra - s["ra0"])),
                    np.cos(np.radians(s["de0"])) * np.sin(np.radians(de)) - np.sin(np.radians(s["de0"])) * np.cos(np.radians(de)) * np.cos(np.radians(ra - s["ra0"])))
    Mi, Mr, gi = i_ - dmod, r_ - dmod, g_ - i_
    keep = (np.abs(z - z0) * 2.998e5 / (1 + z0) < 3000) & (R < 3 * Mpc)
    if Mr_lim is not None: keep &= Mr < Mr_lim
    logT = 1.15 + 0.70 * gi - 0.4 * Mi
    logB = -0.152 + 0.518 * gi - 0.4 * (Mi - 4.56)
    return R[keep], PA[keep], logT[keep], logB[keep], Mr[keep].max() if keep.any() else np.nan

def run(s, Ms, R, PA, Riso, f):
    xyz = np.c_[R * np.sin(PA), R * np.cos(PA), [s["los"](x) for x in R]]
    n = len(xyz); tree = cKDTree(xyz)
    dv, jv = tree.query(s["vol"]); dg, jg = tree.query(s["gas_xyz"])
    budget = eddy_load(f * Ms, Riso * kpc)
    ov = np.argsort(jv); jvs, dvs = jv[ov], dv[ov]; vs = np.searchsorted(jvs, np.arange(n + 1))
    og = np.argsort(jg); jgs, dgs = jg[og], dg[og]; gs = np.searchsorted(jgs, np.arange(n + 1))
    Re = np.empty(n); Me = np.empty(n)
    for k in range(n):
        dvi = np.sort(dvs[vs[k]:vs[k+1]]); dgi = np.sort(dgs[gs[k]:gs[k+1]])
        Rq = np.maximum((3 * np.searchsorted(dvi, Rgrid) * s["dvol"] / (4 * np.pi)) ** (1 / 3), kpc)
        L = eddy_load(Ms[k] + np.searchsorted(dgi, Rgrid) * s["mparcel"], Rq)
        j = np.argmax(L >= budget[k]) if (L >= budget[k]).any() else -1
        Re[k], Me[k] = Rq[j], L[j]
    ed2 = np.zeros(len(RR)); nn = 200
    for (x0, y0, _), M_, R_ in zip(xyz, Me, Re):
        rr = rng.uniform(0, R_, nn); u = rng.normal(size=(nn, 3)); u /= np.linalg.norm(u, axis=1)[:, None]
        Rp = np.hypot(x0 + rr * u[:, 0], y0 + rr * u[:, 1]); ed2 += M_ * np.array([(Rp < X).mean() for X in RR])
    Rp = np.hypot(xyz[:, 0], xyz[:, 1])
    st2 = np.array([Ms[Rp < X].sum() for X in RR])
    run.last = (xyz, Me, Re)
    return (s["gas2"] + st2 + ed2) / s["need"], np.median(Re) / kpc

def enclosed3d(s, Ms, rq):
    """3D load inside spheres: stars, hot gas and the eddies (each eddy's load spread over its sphere)."""
    xyz, Me, Re = run.last
    r3 = np.random.default_rng(5); out = np.zeros(len(rq)); nn = 300
    for p, M_, R_ in zip(xyz, Me, Re):
        u = r3.normal(size=(nn, 3)); u /= np.linalg.norm(u, axis=1)[:, None]
        pts = p + (R_ * r3.uniform(size=nn) ** (1 / 3))[:, None] * u
        out += M_ * np.array([(np.linalg.norm(pts, axis=1) < R).mean() for R in rq])
    rg = np.linalg.norm(s["gas_xyz"], axis=1); rs = np.linalg.norm(xyz, axis=1)
    return out + np.array([Ms[rs < R].sum() for R in rq]) + np.array([(rg < R).sum() for R in rq]) * s["mparcel"]

if __name__ == "__main__":
    path = sys.argv[1]
    names = [a.upper() for a in sys.argv[2:]] or list(CL)
    Mr_lim = float(os.environ["MRLIM"]) if "MRLIM" in os.environ else None
    for name in names:
        s = setup(name)
        R, PA, logT, logB, faint = members(path, name, s, Mr_lim)
        print(f"{name}: z {s['z0']}, members {len(R)} (faintest M_r {faint:.1f}); hot gas within 3 Mpc {s['Mgas']/Msun:.2e}; "
              f"needed in cylinders 0.5-2 Mpc (1e14): " + " ".join(f"{x/Msun/1e14:.2f}" for x in s["need"]))
        sc = scale(name)
        print(f"   distance {dcom(name):.1f} Mpc comoving ({'CF4 group' if name in DL_CF4 else 'cz/74'}); {sc:.3f} of cz/70")
        for lab, logM in (("Taylor x1.4", logT + np.log10(1.4)), ("Bell", logB)):
            Ms = 10**logM * Msun
            for f, Riso in ((1.0, 700), (1.2, 700), (1.5, 700), (1.0, 1000), (1.2, 1000), (1.5, 1000)):
                o, med = run(s, Ms, R, PA, Riso, f)
                line = f"   stars {lab:11s} f {f} R_iso {Riso:4d}: share " + " ".join(f"{a:4.2f}" for a in o) + f"  (median reach {med:.0f} kpc)"
                if name == "COMA":
                    rq = np.array([0.5, 1.0, 1.5, 2.0, 2.9 * sc]) * Mpc
                    line += "; 3D (1e14) " + " ".join(f"{x/Msun/1e14:.2f}" for x in enclosed3d(s, Ms, rq))
                print(line)
        if name == "COMA":
            T, b, rcg, ne0 = CL[name][3:]; rcg = rcg * sc
            rq = np.array([0.5, 1.0, 1.5, 2.0, 2.9 * sc]) * Mpc
            Miso = c.g_obs(rq, T, b, rcg) * rq**2 / G
            print("   COMA 3D need, isothermal gas (1e14) at " + " ".join(f"{x/Mpc:.2f}" for x in rq) + " Mpc: " + " ".join(f"{x/Msun/1e14:.2f}" for x in Miso)
                  + f"; galaxy motions (Lokas & Mamon) at {2.9*sc:.2f} Mpc: {14.0*sc:.1f} +- {4.2*sc:.1f}")
