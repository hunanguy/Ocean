"""The six clusters with Keith's 28 Nov rule for crowded eddies (v3.18 working file; not in the paper).
Same model as cluster_budget_cf4.py (CF4 distances, isothermal beta gas, galaxies' depths as the gas, stars Taylor x1.4
or Bell, each eddy carrying an isolated galaxy's load: Eq. 15 to R_iso with mass factor f), each eddy's load spread
as Eq. 15 spreads it (coma_core.py). Compared: the old handling (a crowded eddy's load beyond its room dropped) and
the 28 Nov rule (Eq. 15 inside the room, the rest at the room's edge).
Second part: for each cluster, the reach R_iso at which the eddies (f 1.0) give exactly what the gas needs,
averaged over cylinders 0.5-2 Mpc: whether one reach serves all six.
Usage: python3 six_rule.py <members csv with a cluster label in the first column>
"""
import sys, os, importlib.util, numpy as np
here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("cc", os.path.join(here, "coma_core.py"))
cc = importlib.util.module_from_spec(spec); spec.loader.exec_module(cc)
cb = cc.cb; c, kpc, Mpc, Msun, G = cb.c, cb.kpc, cb.Mpc, cb.Msun, cb.G
NAMES = ["COMA", "A1367", "A2199", "A1795", "A2029", "A2147"]


def main(path):
    rng = np.random.default_rng(13)
    rq3 = np.array([0.25, 0.5, 1.0, 2.0]) * Mpc; RRc = cb.RR
    reach_rows = []
    print("3D load over the isothermal need at 0.25, 0.5, 1, 2 Mpc | cylinders over need at 0.5, 1, 1.5, 2 Mpc")
    for name in NAMES:
        s = cb.setup(name); sc = cb.scale(name)
        R, PA, logT, logB, Mfaint = cb.members(path, name, s)
        T, b, rcg, ne0 = cb.CL[name][3:]
        need3 = c.g_obs(rq3, T, b, rcg * sc) * rq3 ** 2 / G; need2 = s["need"]
        zz = np.array([s["los"](r) for r in R]); xyz = np.c_[R * np.sin(PA), R * np.cos(PA), zz]
        print(f"\n{name}: {len(R)} members, faintest M_r {Mfaint:.1f}; need 3D (1e14) " + " ".join(f"{m/Msun/1e14:.2f}" for m in need3))
        for sname, logM in (("Taylor x1.4", logT + np.log10(1.4)), ("Bell", logB)):
            Ms = 10 ** logM * Msun
            for f, Riso in ((1.0, 700), (1.0, 1000), (1.2, 700), (1.2, 1000)):
                for bd in (False, True):
                    Me, Re, ex = cc.eddies(s, Ms, xyz, Riso, f, bd)
                    o3, o2 = cc.loads(s, Ms, xyz, Me, Re, ex, rq3, RRc, rng)
                    print(f"  {sname:11s} f {f} R_iso {Riso:4d} {'rule' if bd else 'old ':4s}: " + " ".join(f"{a:.2f}" for a in o3 / need3)
                          + " | " + " ".join(f"{a:.2f}" for a in o2 / need2) + (f"  crowded {np.mean(ex > 0)*100:.0f}%" if bd else ""))
            # reach that matches, f 1.0, rule
            grid = np.array([300, 400, 500, 600, 700, 850, 1000, 1200, 1500])
            ratio = []
            for Riso in grid:
                Me, Re, ex = cc.eddies(s, Ms, xyz, Riso, 1.0, True)
                o3, o2 = cc.loads(s, Ms, xyz, Me, Re, ex, rq3, RRc, rng)
                ratio.append(np.mean(o2 / need2))
            ratio = np.array(ratio)
            Rm = np.interp(1.0, ratio, grid) if ratio[0] < 1 < ratio[-1] else (np.nan)
            reach_rows.append((name, sname, Rm, ratio[0], ratio[-1]))
    print("\nReach R_iso (kpc) at which the eddies give what the gas needs (f 1.0, 28 Nov rule, mean over cylinders 0.5-2 Mpc):")
    for name, sname, Rm, lo, hi in reach_rows:
        print(f"  {name:6s} {sname:11s}: {Rm:6.0f}" + (f"   (ratio {lo:.2f} at 300 kpc, {hi:.2f} at 1500 kpc)" if not np.isfinite(Rm) else ""))


if __name__ == "__main__":
    main(sys.argv[1])
