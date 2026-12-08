"""The clusters with a reach that grows with the eddy (v3.18 working file; not in the paper).
Each eddy ends where its own turning falls to a_end: Re = V^2 / a_end, V^4 = G f M g_dagger (f 1.0, M its stars).
Keith's 28 Nov rule (same load, less room), depths as the gas, CF4 distances, isothermal beta gas (cluster_budget_cf4.py).
For each place, the a_end at which the eddies give what the gas needs (mean over cylinders 0.5-2 Mpc), to set beside
isolated lensing (lensing/reach_test.py: a_end at most about 2e-12 m/s^2).
Usage: python3 reach_aend.py <members csv with a cluster label in the first column>
"""
import sys, os, importlib.util, numpy as np
here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("cc", os.path.join(here, "coma_core.py"))
cc = importlib.util.module_from_spec(spec); spec.loader.exec_module(cc)
cb = cc.cb; Mpc, Msun, kpc, G = cb.Mpc, cb.Msun, cb.kpc, cb.G
GD = 1.2e-10


def main(path):
    rng = np.random.default_rng(19); rq3 = np.array([0.5]) * Mpc
    agrid = np.array([0.5, 0.75, 1.0, 1.25, 1.5, 2.0, 2.5, 3.0, 4.0, 6.0]) * 1e-12
    for name in ("COMA", "A1367", "A2199", "A1795", "A2029", "A2147"):
        s = cb.setup(name)
        R, PA, logT, logB, Mf = cb.members(path, name, s)
        xyz = np.c_[R * np.sin(PA), R * np.cos(PA), [s["los"](r) for r in R]]
        for sname, logM in (("Taylor x1.4", logT + np.log10(1.4)), ("Bell", logB)):
            Ms = 10 ** logM * Msun; V = (G * Ms * GD) ** 0.25
            ratio = []
            for a in agrid:
                Re_kpc = V ** 2 / a / kpc
                Me, Re, ex = cc.eddies(s, Ms, xyz, Re_kpc, 1.0, True)
                o3, o2 = cc.loads(s, Ms, xyz, Me, Re, ex, rq3, cb.RR, rng)
                ratio.append(np.mean(o2 / s["need"]))
            ratio = np.array(ratio)
            # ratio falls as a_end rises
            am = np.interp(1.0, ratio[::-1], agrid[::-1]) if ratio[-1] < 1 < ratio[0] else np.nan
            Vm = np.median(V) / 1e3
            print(f"{name:6s} {sname:11s}: a_end that matches {am:.2e} m/s^2 ({am/GD:.3f} g_dagger); median member V {Vm:.0f} km/s, "
                  f"its reach {((np.median(V))**2/am/kpc) if np.isfinite(am) else np.nan:.0f} kpc; load/need at a_end 1, 1.5, 2 x1e-12: "
                  + " ".join(f"{x:.2f}" for x in ratio[[2, 4, 5]]))


if __name__ == "__main__":
    main(sys.argv[1])
