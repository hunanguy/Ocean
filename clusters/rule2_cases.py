"""Rule 2 against the data: which eddies a crowd of galaxies holds (v3.18 working file; not in the paper).
Keith, 5 Dec 2026, 22:09: a cluster is a pattern people lay on the Ocean, not a coherent or a localized excitation.
At Coma, A1367 and A2199, the load inside spheres of 0.25, 0.5, 1 and 2 Mpc, over the turning the hot gas needs
(isothermal beta gas, hydrostatic balance; CF4 distances), for three cases worked with the Ocean's own Eq. (15):
  (a) each galaxy's own eddy only (Rule 2): reach V^2/a, a the wide current's lean at the place from the hand-back
      map (flows/laniakea/handback_map.py, smoothings 5 and 8 Mpc), f 1.0, Keith's 28 Nov rule (same load, less room);
  (b) one eddy round the whole crowd's bound matter, Eq. (15) with no end to its reach (the most it can give), and no
      eddies of the galaxies' own; the bound matter is the members' stars inside r. The hot gas counts as load but not
      as bound matter: Keith, 6 Dec 2026, 08:07: "Hot gas doesn't seem to act like bound matter for rivers. It may
      eventually coalesce into bound matter." (The 5 Dec 22:27 run gave the hot gas to this eddy; withdrawn.)
  (c) both: (a) plus (b).
Cases (b) and (c) are excluded by Keith's rulings (5 Dec 22:39: "a river bends around bound matter not already in an
eddy"; 6 Dec 08:07, above): the members' bound matter is already in their own eddies and the hot gas is not bound
matter for a river, so nothing is left for a passing river to bend an eddy round as a whole. They are run for the
record only.
Stars Taylor x1.4 and Bell (population models, borrowed). Depths as the gas.
Usage: python3 rule2_cases.py <members csv with a cluster label in the first column>
"""
import sys, os, importlib.util, numpy as np
here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("cc", os.path.join(here, "coma_core.py"))
cc = importlib.util.module_from_spec(spec); spec.loader.exec_module(cc)
cb = cc.cb; c, kpc, Mpc, Msun, G = cb.c, cb.kpc, cb.Mpc, cb.Msun, cb.G
GD = 1.2e-10
A_PLACE = {"COMA": (1.42, 1.43), "A1367": (1.51, 1.73), "A2199": (1.43, 1.52)}   # 1e-12 m/s^2, handback_map local, smoothing 8 and 5


def main(path):
    rng = np.random.default_rng(23)
    rq3 = np.array([0.25, 0.5, 1.0, 2.0]) * Mpc
    print("load over the gas's need inside spheres of " + ", ".join(f"{r/Mpc:g}" for r in rq3) + " Mpc")
    for name, alist in A_PLACE.items():
        s = cb.setup(name); sc = cb.scale(name)
        R, PA, logT, logB, Mf = cb.members(path, name, s)
        xyz = np.c_[R * np.sin(PA), R * np.cos(PA), [s["los"](r) for r in R]]
        T, b, rcg, ne0 = cb.CL[name][3:]
        need3 = c.g_obs(rq3, T, b, rcg * sc) * rq3 ** 2 / G
        rs = np.linalg.norm(xyz, axis=1); rg = np.linalg.norm(s["gas_xyz"], axis=1)
        gas3 = np.array([(rg < r).sum() for r in rq3]) * s["mparcel"]
        print(f"\n{name}: {len(R)} members; need (1e14) " + " ".join(f"{m/Msun/1e14:.2f}" for m in need3))
        for sname, logM in (("Taylor x1.4", logT + np.log10(1.4)), ("Bell", logB)):
            Ms = 10 ** logM * Msun; V = (G * Ms * GD) ** 0.25
            st3 = np.array([Ms[rs < r].sum() for r in rq3])                          # members' stars inside r
            crowd = cb.eddy_load(st3, rq3)                                           # one eddy round them (stars only)
            print(f"  {sname:11s} stars and gas alone: " + " ".join(f"{x:.2f}" for x in (st3 + gas3) / need3))
            print(f"  {sname:11s} (b) one eddy round the crowd's stars: " + " ".join(f"{x:.2f}" for x in (st3 + gas3 + crowd) / need3))
            for a in alist:
                Me, Re, ex = cc.eddies(s, Ms, xyz, V ** 2 / (a * 1e-12) / kpc, 1.0, True)
                o3, o2 = cc.loads(s, Ms, xyz, Me, Re, ex, rq3, cb.RR, rng)
                print(f"  {sname:11s} a {a:.2f}: (a) galaxies' own eddies " + " ".join(f"{x:.2f}" for x in o3 / need3)
                      + " | (c) both " + " ".join(f"{x:.2f}" for x in (o3 + crowd) / need3))


if __name__ == "__main__":
    main(sys.argv[1])
