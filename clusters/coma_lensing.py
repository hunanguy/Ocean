"""Coma's eddies against its measured lensing (v3.18 working file; not in the paper).
Replaces the 5 Dec 22:45 version, which compared the load with Okabe et al.'s fitted NFW curve (another framework's
halo form, its mass defined through critical density); that comparison is withdrawn.

Measured: Okabe et al. 2014 (ApJ 784, 90; arXiv:1304.2399), Subaru weak lensing of Coma, Fig. 12: the main cluster's
zeta_c projected-mass profile, M_zc(<theta) = pi (D_l theta)^2 Sigma_cr [Sigma_mean(<theta) - Sigma_mean(70'-90')],
14 points from 3' to 70' with their error bars, read from the PDF's vector paths (work/okabe_fig12.py), centred on
NGC 4874, with their correction for lensing by structure behind the cluster. Their units are h^-1 Msun (mass at fixed
angle goes as the lens distance); converted to h 0.7 and to the CF4 distance used here (radii and masses x k, k the
ratio of angular-diameter distances; theirs from the standard account's distance formula at z 0.0236, Om 0.27,
borrowed: at this redshift it differs from cz/H by under 1%). The points are cumulative and so correlated; no
covariance is published, so chi-square below is indicative only.

Load: stars, hot gas and each galaxy's own eddy as coma_core.py (Keith's 28 Nov rule, same load, less room; each
eddy reaching V^2/a, a the wide current's lean at Coma from the hand-back map, 1.42-1.43e-12 m/s^2; stars Taylor x1.4
or Bell, population models, borrowed; f 1.0; depths as the gas), inside the 3 Mpc sphere the members and gas are
counted in, projected and put through the same zeta_c statistic about the same centre. Lensing sees the load along the
whole line of sight; the 70'-90' annulus takes out an even sheet, not load beyond 3 Mpc that varies across the field.

For the record only: one eddy round the crowd's stars (no end to its reach), alone and added to the galaxies' own.
Keith's rulings exclude it (5 Dec 22:39: "a river bends around bound matter not already in an eddy"; 6 Dec 08:07:
"Hot gas doesn't seem to act like bound matter for rivers. It may eventually coalesce into bound matter.").
Usage: python3 coma_lensing.py <members csv with a cluster label in the first column>
"""
import sys, os, importlib.util, numpy as np
here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("cc", os.path.join(here, "coma_core.py"))
cc = importlib.util.module_from_spec(spec); spec.loader.exec_module(cc)
cb = cc.cb; c, kpc, Mpc, Msun, G = cb.c, cb.kpc, cb.Mpc, cb.Msun, cb.G
GD = 1.2e-10
NAME = "COMA"
NGC4874 = (194.8988, 27.9594)          # Okabe et al.'s centre (their subhalo 21, the cD galaxy)
# Okabe et al. 2014 Fig. 12: theta (arcmin), M_zc (1e14 h^-1 Msun), error (symmetric)
OKABE = np.array([
    [3.00, 0.140, 0.026], [3.82, 0.200, 0.037], [4.87, 0.278, 0.050], [6.21, 0.460, 0.065],
    [7.91, 0.686, 0.083], [10.08, 0.900, 0.109], [12.84, 1.385, 0.152], [16.36, 1.894, 0.219],
    [20.84, 2.576, 0.327], [26.56, 3.128, 0.499], [33.84, 4.152, 0.775], [43.12, 5.010, 1.222],
    [54.94, 5.923, 1.937], [70.00, 7.530, 3.082]])
BG = (70.0, 90.0)                       # their background annulus, arcmin


def sky_xy(s, ra, de, DA):
    """Position on the sky in the model's frame (as cluster_budget_cf4.members places galaxies)."""
    cosang = (np.sin(np.radians(de)) * np.sin(np.radians(s["de0"])) +
              np.cos(np.radians(de)) * np.cos(np.radians(s["de0"])) * np.cos(np.radians(ra - s["ra0"])))
    R = DA * np.arccos(np.clip(cosang, -1, 1))
    PA = np.arctan2(np.cos(np.radians(de)) * np.sin(np.radians(ra - s["ra0"])),
                    np.cos(np.radians(s["de0"])) * np.sin(np.radians(de)) - np.sin(np.radians(s["de0"])) * np.cos(np.radians(de)) * np.cos(np.radians(ra - s["ra0"])))
    return R * np.sin(PA), R * np.cos(PA)


def m2d(ctr, Rs, Ms, xyz, gas_xyz, mparcel, eddy_pts, eddy_w):
    """Projected load inside cylinders of radii Rs about the sky point ctr: stars, gas parcels, eddy sample points."""
    def cum(xy, w):
        d = np.hypot(xy[:, 0] - ctr[0], xy[:, 1] - ctr[1]); o = np.argsort(d); cw = np.cumsum(w[o])
        i = np.searchsorted(d[o], Rs); return np.where(i > 0, cw[np.maximum(i - 1, 0)], 0.0)
    return (cum(xyz[:, :2], Ms) + cum(gas_xyz[:, :2], np.full(len(gas_xyz), mparcel))
            + (cum(eddy_pts, eddy_w) if eddy_pts is not None else 0.0))


def eddy_points(xyz, Me, Re, extra, rng, nn=400):
    """Sample points of each eddy's load (load inside r growing as r; the 28 Nov extra on a shell at the reach)."""
    P, W = [], []
    for p, M_, R_, X_ in zip(xyz, Me, Re, extra):
        u = rng.normal(size=(nn, 3)); u /= np.linalg.norm(u, axis=1)[:, None]
        P.append((p + (R_ * rng.uniform(size=nn))[:, None] * u)[:, :2]); W.append(np.full(nn, M_ / nn))
        if X_ > 0:
            P.append((p + R_ * u)[:, :2]); W.append(np.full(nn, X_ / nn))
    return np.vstack(P), np.concatenate(W)


def zeta(M2, R, R1, R2, M2b1, M2b2):
    """zeta_c mass: projected load inside R less the mean surface load in the annulus R1-R2 times pi R^2."""
    return M2 - R ** 2 * (M2b2 - M2b1) / (R2 ** 2 - R1 ** 2)


def main(path):
    rng = np.random.default_rng(31)
    s = cb.setup(NAME); z0 = cb.CL[NAME][2]
    zz = np.linspace(0, z0, 2001)
    Dc_ok = np.trapezoid(2.998e5 / (70 * np.sqrt(0.27 * (1 + zz) ** 3 + 0.73)), zz); DA_ok = Dc_ok / (1 + z0)
    DA_us = cb.dcom(NAME) / (1 + z0); k = DA_us / DA_ok
    am = np.pi / 180 / 60
    Rm = OKABE[:, 0] * am * DA_us * Mpc                               # radii on our distance
    Mm = OKABE[:, 1] / 0.7 * k * 1e14 * Msun; Em = OKABE[:, 2] / 0.7 * k * 1e14 * Msun
    R1, R2 = (b * am * DA_us * Mpc for b in BG)
    print(f"Coma: angular-diameter distance {DA_us:.1f} Mpc here, {DA_ok:.1f} in Okabe et al. at h 0.7; masses x {k/0.7:.3f} from their h^-1 units")
    print(f"measured zeta_c points at R = " + " ".join(f"{r/Mpc:.2f}" for r in Rm) + " Mpc; annulus "
          f"{R1/Mpc:.2f}-{R2/Mpc:.2f} Mpc")
    R, PA, logT, logB, Mf = cb.members(path, NAME, s)
    xyz = np.c_[R * np.sin(PA), R * np.cos(PA), [s["los"](r) for r in R]]
    ctr_cd = np.array(sky_xy(s, *NGC4874, DA_us * Mpc)); ctr_x = np.zeros(2)
    print(f"NGC 4874 lies {np.hypot(*ctr_cd)/kpc:.0f} kpc from the gas's centre on the sky")
    Rall = np.r_[Rm, R1, R2]
    rs_ = np.linalg.norm(xyz, axis=1)
    rgrid = np.linspace(0.01, 1.0, 300) * cb.rt
    for sname, logM in (("Taylor x1.4", logT + np.log10(1.4)), ("Bell", logB)):
        Ms = 10 ** logM * Msun; V = (G * Ms * GD) ** 0.25
        # crowd eddy round the members' stars (record only): its load inside r, sampled as points about the gas's centre
        st = np.array([Ms[rs_ < r].sum() for r in rgrid]); Le = cb.eddy_load(st, rgrid)
        dL = np.diff(np.r_[0.0, Le]); n_c = 200000
        rr = np.repeat(rgrid, np.maximum((dL / dL.sum() * n_c).astype(int), 0))
        u = rng.normal(size=(len(rr), 3)); u /= np.linalg.norm(u, axis=1)[:, None]
        crowd_pts = (rr[:, None] * u)[:, :2]; crowd_w = np.full(len(rr), Le[-1] / len(rr))
        for a in (1.42, 1.43):
            Me, Re, ex = cc.eddies(s, Ms, xyz, V ** 2 / (a * 1e-12) / kpc, 1.0, True)
            ep, ew = eddy_points(xyz, Me, Re, ex, rng)
            for clab, ctr in (("NGC 4874", ctr_cd), ("gas centre", ctr_x)):
                out = {}
                for case, P, W in (("(a) galaxies' own eddies", ep, ew),
                                   ("(b) crowd eddy alone [record]", crowd_pts, crowd_w),
                                   ("(c) both [record]", np.vstack([ep, crowd_pts]), np.r_[ew, crowd_w])):
                    M2 = m2d(ctr, Rall, Ms, xyz, s["gas_xyz"], s["mparcel"], P, W)
                    out[case] = zeta(M2[:-2], Rm, R1, R2, M2[-2], M2[-1])
                if a == 1.43 and clab == "gas centre":
                    continue
                print(f"\n  {sname}, a {a}, centred on {clab}: model over measured at each point (and (model-measured)/error)")
                for case, mz in out.items():
                    rat = mz / Mm; dev = (mz - Mm) / Em; chi2 = np.sum(dev ** 2)
                    print(f"    {case:30s} " + " ".join(f"{x:.2f}" for x in rat) + f"   chi2 {chi2:.1f}/14 (indicative)")
                    print(f"    {'':30s} " + " ".join(f"{x:+.1f}" for x in dev))
    print("\n  measured M_zc (1e14 Msun, our distance): " + " ".join(f"{m/Msun/1e14:.2f}" for m in Mm))
    print("  errors:                               " + " ".join(f"{m/Msun/1e14:.2f}" for m in Em))


if __name__ == "__main__":
    main(sys.argv[1])
