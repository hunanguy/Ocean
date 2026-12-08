"""Checks on the ending turning a_end each place needs (v3.18 working file; not in the paper).
Each eddy reaches V^2/a_end (Keith, 19:33: a fixed amount from its setting, handed back to the river); f 1.0;
Keith's 28 Nov rule (same load, less room); cylinders 0.5-2 Mpc against the isothermal need (cluster_budget_cf4.py).
  1. A2147 without the second group at +1000 to +3000 km/s (probably A2152), 1.2 Mpc east.
  2. Coma, A1367 and A2199 cut to A1795's (M_r -18.7) and A2029's (-19.5) survey depth.
  3. Coma, A1367 and A2199 with the members' bound matter including gas: stars x 1.3, 1.6, 2.0.
Usage: python3 aend_checks.py <members csv with a cluster label in the first column> <scratch folder>
"""
import sys, os, importlib.util, numpy as np
here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("cc", os.path.join(here, "coma_core.py"))
cc = importlib.util.module_from_spec(spec); spec.loader.exec_module(cc)
cb = cc.cb; Mpc, Msun, kpc, G = cb.Mpc, cb.Msun, cb.kpc, cb.G
AGRID = np.array([0.4, 0.5, 0.6, 0.65, 0.8, 1.0, 1.25, 1.5, 2.0, 2.5, 3.0, 4.0]) * 1e-12


def a_needed(s, Ms, xyz, rng):
    V = (G * Ms * 1.2e-10) ** 0.25; rat = []
    for a in AGRID:
        Me, Re, ex = cc.eddies(s, Ms, xyz, V ** 2 / a / kpc, 1.0, True)
        o3, o2 = cc.loads(s, Ms, xyz, Me, Re, ex, np.array([0.5]) * Mpc, cb.RR, rng); rat.append(np.mean(o2 / s["need"]))
    rat = np.array(rat)
    return np.interp(1.0, rat[::-1], AGRID[::-1]) if rat[-1] < 1 < rat[0] else np.nan


def place(path, name, lim=None):
    s = cb.setup(name); R, PA, logT, logB, Mf = cb.members(path, name, s, Mr_lim=lim)
    xyz = np.c_[R * np.sin(PA), R * np.cos(PA), [s["los"](r) for r in R]]
    return s, xyz, 10 ** (logT + np.log10(1.4)) * Msun, 10 ** logB * Msun, len(R)


def main(path, scratch):
    rng = np.random.default_rng(41)
    # 1. A2147 split
    lines = open(path).read().splitlines(); cols = lines[0].split(","); iz = cols.index("z"); z0 = cb.CL["A2147"][2]
    keep = [lines[0]] + [l for l in lines[1:] if l.split(",")[0].strip().strip("'").upper() == "A2147"
                         and (float(l.split(",")[iz]) - z0) * 2.998e5 / (1 + z0) < 1000]
    p2 = os.path.join(scratch, "a2147_main.csv"); open(p2, "w").write("\n".join(keep) + "\n")
    for lab, pth in (("A2147 all", path), ("A2147 without the +1000-3000 km/s group", p2)):
        s, xyz, MT, MB, n = place(pth, "A2147")
        print(f"{lab} ({n} members): a_end needed Taylor {a_needed(s, MT, xyz, rng)*1e12:.2f}, Bell {a_needed(s, MB, xyz, rng)*1e12:.2f} (1e-12 m/s^2)")
    # 2. matched depth, 3. gas
    for name in ("COMA", "A1367", "A2199"):
        for lim in (None, -18.7, -19.5):
            s, xyz, MT, MB, n = place(path, name, lim)
            print(f"{name:6s} cut {str(lim):6s} ({n}): Taylor {a_needed(s, MT, xyz, rng)*1e12:.2f}, Bell {a_needed(s, MB, xyz, rng)*1e12:.2f}")
        s, xyz, MT, MB, n = place(path, name)
        print(f"{name:6s} with gas: " + "; ".join(f"x{f}: Taylor {a_needed(s, MT*f, xyz, rng)*1e12:.2f}, Bell {a_needed(s, MB*f, xyz, rng)*1e12:.2f}"
                                             for f in (1.3, 1.6, 2.0)))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
