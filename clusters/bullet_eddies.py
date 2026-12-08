"""The Bullet Cluster (1E 0657-56, z 0.296): each galaxy's own eddy against the measured lensing
(v3.18 working file; not in the paper).

Kill item "Galaxy clusters" as accepted 6 Dec 2026 (Keith, 08:59): show that the patterns and flows where galaxies
crowd give the measured turning, and that the bending of light goes with the galaxies where two crowds have passed
through each other. Here the crowds are the main cluster and the subcluster, which passed through each other about
0.1-0.15 Gyr ago; their hot gas was slowed between them, the galaxies went on.

Members: Barrena et al. 2002 (arXiv:astro-ph/0202323) Table 1, 78 spectroscopic members (85000-92500 km/s), positions
to 1 s in RA and 1" in Dec, B, B-R, B-I (VLT/FORS1). Spectroscopic completeness 65% to I 19, 45% to I 20, inside 20
arcmin^2 round the main body; so the list is incomplete and the eddy load (linear in the stars' mass, below) scales
with what is missing. Six members have no photometry: given the median mass.
Stars (borrowed): rest-frame r is observed I at this redshift; M_r = I + 0.45 (Vega to AB) - DM + 2.5 log(1+z);
mass-to-light in r of 2.0 (Clowe et al.'s M/L_I; about Taylor x 1.4 for red galaxies) or 2.8 (about Bell's level,
the Bell / Taylor x 1.4 ratio found at Coma).
Distance (borrowed): Clowe et al.'s 4.413 kpc per arcsec (standard account's distance at z 0.296, h 0.7), so that the
lensing masses and the model share one scale.
Gas: two clouds, density rho0 / (1 + r^2/rc^2) (beta 2/3), centred on Clowe et al.'s plasma peaks, truncated at 3 Mpc,
their (rho0, rc) fitted to Clowe et al. Table 2's measured plasma masses in 100 kpc apertures at the four positions;
checked against Bradac et al. 2006 Table 3's gas masses. Gas is load; in Keith's ruling (6 Dec 08:07) it is not bound
matter for a river.
Eddies: as clusters/coma_core.py (Keith's 28 Nov rule: Eq. 15 inside the room an eddy has among its neighbours, the
rest of its load at the room's edge; f 1.0), each reaching V^2/a with V^4 = G M* g_dag. a, the wide current's lean at
the place, cannot be read here (z 0.3 lies far beyond the load map): run at 0.8, 1.2 and 1.7 x 10^-12 m/s^2, the range
the map gives at galaxies and at Coma, A1367 and A2199. Depths (unknown): drawn from (1 + r^2/rc^2)^-1.5, rc 250 kpc,
about the nearer brightest galaxy (my pick), three draws.
Measured (Bradac et al. 2006, strong and weak lensing from HST, free-form reconstruction): projected mass within 250 kpc
of the main cluster's southern cD (taken as Clowe et al.'s main BCG) 2.8 +- 0.2 and of the subcluster's BCG 2.3 +- 0.2
x 10^14 Msun; in 80 x 80 kpc boxes at the subcluster's BCG 4.3 +- 0.2 and at its gas peak 2.1 +- 0.2 x 10^13; mass peaks
0.26' +- 0.08' (68 kpc) from the southern cD and 0.05' +- 0.10' from the sub BCG, gas peaks 1.35' and 0.74' away.
Usage: python3 bullet_eddies.py members/bullet_members_barrena2002.csv
"""
import sys, os, importlib.util, numpy as np
from scipy.optimize import least_squares
here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("cc", os.path.join(here, "coma_core.py"))
cc = importlib.util.module_from_spec(spec); spec.loader.exec_module(cc)
spec2 = importlib.util.spec_from_file_location("cl", os.path.join(here, "coma_lensing.py"))
cl = importlib.util.module_from_spec(spec2); spec2.loader.exec_module(cl)
cb = cc.cb; kpc, Mpc, Msun, G = cb.kpc, cb.Mpc, cb.Msun, cb.G
GD = 1.2e-10; Z = 0.296; KPC_AS = 4.413
DA = KPC_AS * 206264.8 / 1e3                                      # Mpc
DM = 5 * np.log10(DA * (1 + Z) ** 2 * 1e6 / 10)
RT = 3 * Mpc

def hms(s):
    h, m, x = (float(v) for v in s.split(":")); return 15 * (h + m / 60 + x / 3600)
def dms(s):
    sg = -1 if s.strip().startswith("-") else 1; d, m, x = (abs(float(v)) for v in s.split(":")); return sg * (d + m / 60 + x / 3600)

POS = {"main BCG": ("06:58:35.3", "-55:56:56.3"), "main plasma": ("06:58:30.2", "-55:56:35.9"),
       "sub BCG": ("06:58:16.0", "-55:56:35.1"), "sub plasma": ("06:58:21.2", "-55:56:30.0")}
MX = {"main BCG": 5.5, "main plasma": 6.6, "sub BCG": 2.7, "sub plasma": 5.8}     # Clowe Table 2, 1e12 Msun in 100 kpc
MSTAR_CLOWE = {"main BCG": 0.54, "sub BCG": 0.58}                                 # Clowe Table 2, M/L_I 2, upper limits
RA0, DE0 = hms(POS["main BCG"][0]), dms(POS["main BCG"][1])


def sky(ra, de):
    """Tangent-plane position (m), x to the west, y to the north, about the main BCG."""
    x = -(ra - RA0) * np.cos(np.radians(DE0)) * 3600 * KPC_AS * kpc
    y = (de - DE0) * 3600 * KPC_AS * kpc
    return x, y


def sigma_cloud(R, rho0, rc):
    """Projected density of rho0/(1+r^2/rc^2) truncated at RT."""
    R = np.asarray(R, float); q = np.sqrt(rc ** 2 + R ** 2); L = np.sqrt(np.clip(RT ** 2 - R ** 2, 0, None))
    return 2 * rho0 * rc ** 2 / q * np.arctan(L / q)


def ap_mass_clouds(pars, cents, pt, Rap, n=161):
    """Projected gas mass inside a circle of radius Rap about pt."""
    g = np.linspace(-Rap, Rap, n); X, Y = np.meshgrid(g, g); m = X ** 2 + Y ** 2 <= Rap ** 2; dA = (g[1] - g[0]) ** 2
    tot = 0.0
    for (rho0, rc), c in zip(pars, cents):
        tot += np.sum(sigma_cloud(np.hypot(pt[0] + X[m] - c[0], pt[1] + Y[m] - c[1]), rho0, rc)) * dA
    return tot


def main(path):
    d = np.genfromtxt(path, delimiter=",", names=True, dtype=None, encoding="utf-8", skip_header=1)
    ra = np.array([hms(s) for s in d["ra"]]); de = np.array([dms(s) for s in d["dec"]])
    x, y = sky(ra, de)
    B = np.array(d["B"], float); BI = np.array(d["B_I"], float)
    I = B - BI; Mr = I + 0.45 - DM + 2.5 * np.log10(1 + Z); Lr = 10 ** (-0.4 * (Mr - 4.65))
    ok = np.isfinite(Lr); Lr[~ok] = np.median(Lr[ok])
    P = {k: np.array(sky(hms(a), dms(b))) for k, (a, b) in POS.items()}
    print(f"Bullet Cluster: {len(x)} members (Barrena et al. 2002), {np.sum(~ok)} without photometry; D_A {DA:.0f} Mpc, DM {DM:.2f}")
    print(f"  main BCG to sub BCG {np.hypot(*(P['sub BCG']-P['main BCG']))/kpc:.0f} kpc; main BCG to main plasma "
          f"{np.hypot(*(P['main plasma']-P['main BCG']))/kpc:.0f}; sub BCG to sub plasma {np.hypot(*(P['sub plasma']-P['sub BCG']))/kpc:.0f}")
    # stars near the BCGs against Clowe's stellar masses (same M/L): how complete the member list is there
    for k in MSTAR_CLOWE:
        r = np.hypot(x - P[k][0], y - P[k][1]); ms = 2.0 * Lr[r < 100 * kpc].sum()
        print(f"  stars within 100 kpc of the {k}: members {ms/1e12:.2f}e12 against Clowe's {MSTAR_CLOWE[k]:.2f}e12 (theirs includes non-members)")
    # gas: fit two clouds to Clowe's four plasma masses
    cents = [P["main plasma"], P["sub plasma"]]; keys = list(MX)
    def resid(p):
        pars = [(10 ** p[0], p[1] * kpc), (10 ** p[2], p[3] * kpc)]
        return [(ap_mass_clouds(pars, cents, P[k], 100 * kpc) / Msun / 1e12 - MX[k]) / (0.1 * MX[k]) for k in keys]
    fit = least_squares(resid, [-22.0, 150, -22.3, 100], bounds=([-26, 10, -26, 10], [-18, 1500, -18, 1500]))
    gpars = [(10 ** fit.x[0], fit.x[1] * kpc), (10 ** fit.x[2], fit.x[3] * kpc)]
    print(f"  gas clouds: main rc {fit.x[1]:.0f} kpc, sub rc {fit.x[3]:.0f} kpc; Clowe's plasma masses in 100 kpc, fitted / measured: "
          + ", ".join(f"{k} {ap_mass_clouds(gpars, cents, P[k], 100*kpc)/Msun/1e12:.1f}/{MX[k]}" for k in keys))
    # gas parcels
    rng = np.random.default_rng(5); n = 200000; parts = []; masses = []
    for (rho0, rc), c in zip(gpars, cents):
        rg = np.linspace(0, RT, 6001); dm = 4 * np.pi * rg ** 2 * rho0 / (1 + (rg / rc) ** 2); Mc = np.trapezoid(dm, rg)
        masses.append(Mc)
    nk = [int(n * m / sum(masses)) for m in masses]
    for (rho0, rc), c, k in zip(gpars, cents, nk):
        rg = np.linspace(0, RT, 6001); cdf = np.cumsum(rg ** 2 / (1 + (rg / rc) ** 2)); cdf /= cdf[-1]
        rr = np.interp(rng.uniform(size=k), cdf, rg); u = rng.normal(size=(k, 3)); u /= np.linalg.norm(u, axis=1)[:, None]
        parts.append(rr[:, None] * u + np.array([c[0], c[1], 0.0]))
    gas_xyz = np.vstack(parts); mparcel = sum(masses) / len(gas_xyz)
    print(f"  gas within the 3 Mpc spheres: {sum(masses)/Msun:.2e} Msun")
    mid = (P["main BCG"] + P["sub BCG"]) / 2
    vol = rng.uniform(-RT, RT, size=(700000, 3)); vol = vol[np.linalg.norm(vol, axis=1) < RT][:300000] + np.array([mid[0], mid[1], 0.0])
    s = dict(vol=vol, dvol=4 / 3 * np.pi * RT ** 3 / len(vol), gas_xyz=gas_xyz, mparcel=mparcel)

    def m_circle(pt, R, Ms, xyz, ep, ew):
        def c(xy, w): return w[np.hypot(xy[:, 0] - pt[0], xy[:, 1] - pt[1]) < R].sum()
        return c(xyz[:, :2], Ms), c(gas_xyz[:, :2], np.full(len(gas_xyz), mparcel)), c(ep, ew)
    def m_box(pt, h, Ms, xyz, ep, ew):
        def c(xy, w): return w[(np.abs(xy[:, 0] - pt[0]) < h) & (np.abs(xy[:, 1] - pt[1]) < h)].sum()
        return c(xyz[:, :2], Ms), c(gas_xyz[:, :2], np.full(len(gas_xyz), mparcel)), c(ep, ew)

    # Bradac's gas masses as a check on the gas model
    gb = m_box(P["sub BCG"], 40 * kpc, np.zeros(1), np.zeros((1, 3)), np.zeros((0, 2)), np.zeros(0))[1]
    gp = m_box(P["sub plasma"], 40 * kpc, np.zeros(1), np.zeros((1, 3)), np.zeros((0, 2)), np.zeros(0))[1]
    print(f"  gas in 80x80 kpc boxes, model / Bradac: sub BCG {gb/Msun/1e13:.2f}/0.18, sub gas peak {gp/Msun/1e13:.2f}/0.42 (1e13)")

    print("\nmodel over measured: within 250 kpc of the main BCG (2.8e14) and of the sub BCG (2.3e14); 80x80 kpc boxes at the"
          " sub BCG (4.3e13) and at the sub gas peak (2.1e13); the model's highest point within 150 kpc of each BCG, its offset"
          " from the BCG (measured 68 and ~13 kpc) and from the gas peak (measured 304 and 179 kpc); 150 means none inside")
    for ups, slab in ((2.0, "M/L 2.0 (about Taylor x1.4)"), (2.8, "M/L 2.8 (about Bell)")):
        Ms = ups * Lr * Msun; V = (G * Ms * GD) ** 0.25
        for a in (0.8, 1.2, 1.7):
            rows = []
            for seed in (1, 2, 3):
                r2 = np.random.default_rng(seed)
                Rn = np.minimum(np.hypot(x - P["main BCG"][0], y - P["main BCG"][1]), np.hypot(x - P["sub BCG"][0], y - P["sub BCG"][1]))
                zz = []
                for R in Rn:
                    zmax = np.sqrt(max(RT ** 2 - R ** 2, 0)); zg = np.linspace(-zmax, zmax, 801)
                    w = (1 + (R ** 2 + zg ** 2) / (250 * kpc) ** 2) ** -1.5; zz.append(r2.choice(zg, p=w / w.sum()))
                xyz = np.c_[x, y, zz]
                Me, Re, ex = cc.eddies(s, Ms, xyz, V ** 2 / (a * 1e-12) / kpc, 1.0, True)
                ep, ew = cl.eddy_points(xyz, Me, Re, ex, r2, nn=600)
                out = []
                for k, R in (("main BCG", 250), ("sub BCG", 250)):
                    st, gs, ed = m_circle(P[k], R * kpc, Ms, xyz, ep, ew); out.append((st + gs + ed) / Msun / 1e14)
                for k in ("sub BCG", "sub plasma"):
                    st, gs, ed = m_box(P[k], 40 * kpc, Ms, xyz, ep, ew); out.append((st + gs + ed) / Msun / 1e13)
                for k in ("main BCG", "sub BCG"):
                    st, gs, ed = m_circle(P[k], 100 * kpc, Ms, xyz, ep, ew); out.append((st + gs + ed) / Msun / 1e12)
                # mass map, 20 kpc cells, smoothed 40 kpc, peaks within 300 kpc of each BCG
                g = np.arange(-500, 1300, 20) * kpc; X, Y = np.meshgrid(g, np.arange(-500, 500, 20) * kpc)
                def H(xy, w):
                    h, _, _ = np.histogram2d(xy[:, 1], xy[:, 0], bins=[np.r_[Y[:, 0], Y[-1, 0] + 20 * kpc] - 10 * kpc,
                                                                      np.r_[X[0], X[0, -1] + 20 * kpc] - 10 * kpc], weights=w)
                    return h
                Mmap = H(xyz[:, :2], Ms) + H(gas_xyz[:, :2], np.full(len(gas_xyz), mparcel)) + H(ep, ew)
                from scipy.ndimage import gaussian_filter
                Sm = gaussian_filter(Mmap, 2.0)
                offs = []
                for k, gk in (("main BCG", "main plasma"), ("sub BCG", "sub plasma")):
                    msk = np.hypot(X - P[k][0], Y - P[k][1]) < 150 * kpc
                    j = np.argmax(np.where(msk, Sm, -1)); px, py = X.flat[j], Y.flat[j]
                    offs += [np.hypot(px - P[k][0], py - P[k][1]) / kpc, np.hypot(px - P[gk][0], py - P[gk][1]) / kpc]
                rows.append(out + offs + [np.mean(ex > 0) * 100, np.median(Re) / kpc])
            r = np.array(rows); m0 = r.mean(0); sd = r.std(0)
            c100 = m0[4:6]; m = np.r_[m0[:4], m0[6:]]
            meas = [2.8, 2.3, 4.3, 2.1]
            print(f"  {slab}, a {a}: 250 kpc main {m[0]/meas[0]:.2f} sub {m[1]/meas[1]:.2f} | boxes sub BCG {m[2]/meas[2]:.2f} gas peak {m[3]/meas[3]:.2f}"
                  f" | peaks: main {m[4]:.0f} kpc from BCG, {m[5]:.0f} from gas; sub {m[6]:.0f} from BCG, {m[7]:.0f} from gas"
                  f" | crowded {m[8]:.0f}%, median reach {m[9]:.0f} kpc (spread over depths: {sd[:4].max()/np.mean(m[:4]):.0%})")
            print(f"      model masses: {m[0]:.2f}, {m[1]:.2f} (1e14); {m[2]:.2f}, {m[3]:.2f} (1e13); within 100 kpc of the main and sub BCG"
                  f" {c100[0]:.0f}, {c100[1]:.0f} (1e12; Bradac's 250 kpc masses with their profiles R^0.8 and R^1.1: about 134 and 84)")


if __name__ == "__main__":
    main(sys.argv[1])
