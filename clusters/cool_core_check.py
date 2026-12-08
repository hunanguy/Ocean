"""A1795 and A2029 against measured (not isothermal) hydrostatic masses (v3.18 working file; not in the paper).
Need: Vikhlinin et al. 2006 Table 3 (Chandra temperature profiles; references/vikhlinin-2006.note.md): M2500 and M500,
with r2500 = r500 (M2500 / 5 M500)^(1/3) (no outside density used). h 0.71 rescaled to the CF4 distances used here
(radius and mass both as the distance).
Load: stars, gas and eddies as cluster_budget_cf4.py / coma_core.py (Keith's 28 Nov rule), each eddy reaching
V^2/a_end (Keith, 19:33: a fixed amount from its setting, handed back to the river).
Usage: python3 cool_core_check.py <members csv with a cluster label in the first column>
"""
import sys, os, importlib.util, numpy as np
here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("cc", os.path.join(here, "coma_core.py"))
cc = importlib.util.module_from_spec(spec); spec.loader.exec_module(cc)
cb = cc.cb; Mpc, Msun, kpc, G = cb.Mpc, cb.Msun, cb.kpc, cb.G
V06 = {"A1795": (1283, 2.66, 6.57), "A2029": (1380, 4.41, 8.29)}      # r500 kpc, M2500, M500 (1e14 Msun), h 0.71


def main(path):
    rng = np.random.default_rng(29)
    for name, (r500, m25, m5) in V06.items():
        z0 = cb.CL[name][2]; sc = cb.dcom(name) / (2.998e5 * z0 / 71.0)
        r25 = r500 * (m25 / (5 * m5)) ** (1 / 3)
        rq3 = np.array([r25, r500]) * sc * kpc; need3 = np.array([m25, m5]) * sc * 1e14 * Msun
        s = cb.setup(name); R, PA, logT, logB, Mf = cb.members(path, name, s)
        xyz = np.c_[R * np.sin(PA), R * np.cos(PA), [s["los"](r) for r in R]]
        T, b, rcg, ne0 = cb.CL[name][3:]
        iso = cb.c.g_obs(rq3, T, b, rcg * cb.scale(name)) * rq3 ** 2 / G
        print(f"{name}: {len(R)} members to M_r {Mf:.1f}; r2500 {rq3[0]/kpc:.0f} kpc, r500 {rq3[1]/kpc:.0f} kpc; "
              f"measured need {need3[0]/Msun/1e14:.2f}, {need3[1]/Msun/1e14:.2f}; isothermal fit's {iso[0]/Msun/1e14:.2f}, {iso[1]/Msun/1e14:.2f} (1e14)")
        for sname, logM in (("Taylor x1.4", logT + np.log10(1.4)), ("Bell", logB)):
            Ms = 10 ** logM * Msun; V = (G * Ms * 1.2e-10) ** 0.25
            row = []
            for a in (0.75e-12, 1.0e-12, 1.5e-12, 2.0e-12):
                Me, Re, ex = cc.eddies(s, Ms, xyz, V ** 2 / a / kpc, 1.0, True)
                o3, o2 = cc.loads(s, Ms, xyz, Me, Re, ex, rq3, cb.RR, rng)
                row.append(f"a {a*1e12:.2f}: {o3[0]/need3[0]:.2f} {o3[1]/need3[1]:.2f}")
            print(f"  {sname:11s} load over measured need at r2500, r500 | " + " | ".join(row))


if __name__ == "__main__":
    main(sys.argv[1])
