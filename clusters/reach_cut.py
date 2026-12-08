"""Does a shallow member list raise the reach a cluster needs? (v3.18 working file; not in the paper.)
The three nearby clusters (Coma, A1367, A2199) cut to the faint limits of A1795 (M_r -18.7) and A2029 (-19.5); for each,
the reach R_iso at which the eddies (f 1.0, Keith's 28 Nov rule) give what the gas needs, mean over cylinders 0.5-2 Mpc.
Usage: python3 reach_cut.py <members csv with a cluster label in the first column>
"""
import sys, os, importlib.util, numpy as np
here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("cc", os.path.join(here, "coma_core.py"))
cc = importlib.util.module_from_spec(spec); spec.loader.exec_module(cc)
cb = cc.cb; Mpc, Msun = cb.Mpc, cb.Msun


def main(path):
    rng = np.random.default_rng(17); rq3 = np.array([0.5]) * Mpc
    grid = np.array([300, 400, 500, 600, 700, 850, 1000, 1200, 1500, 1800, 2200])
    for name in ("COMA", "A1367", "A2199"):
        s = cb.setup(name)
        for lim in (None, -18.7, -19.5):
            R, PA, logT, logB, Mf = cb.members(path, name, s, Mr_lim=lim)
            xyz = np.c_[R * np.sin(PA), R * np.cos(PA), [s["los"](r) for r in R]]
            Ms = 10 ** (logT + np.log10(1.4)) * Msun
            ratio = []
            for Riso in grid:
                Me, Re, ex = cc.eddies(s, Ms, xyz, Riso, 1.0, True)
                o3, o2 = cc.loads(s, Ms, xyz, Me, Re, ex, rq3, cb.RR, rng)
                ratio.append(np.mean(o2 / s["need"]))
            ratio = np.array(ratio)
            Rm = np.interp(1.0, ratio, grid) if ratio[0] < 1 < ratio[-1] else np.nan
            print(f"{name:6s} cut {str(lim):6s}: {len(R):4d} members, star mass {Ms.sum()/Msun/1e12:.2f}e12 suns; reach that matches (Taylor x1.4) {Rm:5.0f} kpc")


if __name__ == "__main__":
    main(sys.argv[1])
