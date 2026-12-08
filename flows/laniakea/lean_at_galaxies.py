"""How strong is the wide flow's lean where galaxies sit? (v3.18 working file; not in the paper.)
From the Ocean's own load map (laniakea_ledge.py: 2MRS galaxies' stars and their eddies by Eq. 15, smoothed 5 Mpc,
uniform part removed), the lean (c^2/2) grad(share) at every 2MRS galaxy, by distance, for the map's eddy reach
0.5 and 1.0 Mpc; and at the Milky Way, Coma, A1367 and A2199. Set beside the turning a_end at which an eddy must
end for isolated lensing (lensing/reach_test.py) and the clusters (clusters/reach_aend.py).
Usage: python3 lean_at_galaxies.py <repo root>
"""
import importlib.util, sys, pathlib, numpy as np
here = pathlib.Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("ll", here / "laniakea_ledge.py")
ll = importlib.util.module_from_spec(spec); spec.loader.exec_module(ll)
ll.ROOT = pathlib.Path(sys.argv[1])
U = 1e6 / 3.0857e22                                   # (km/s)^2/Mpc -> m/s^2


def main():
    gal, galF, lf = ll.galaxies()
    sgd = lambda l, b: ll.gvec(np.array([l]), np.array([b])) @ ll.RSG.T
    places = {"Coma": (58.1, 88.0, 7190), "A1367": (234.8, 73.0, 6500), "A2199": (62.9, 43.7, 9000)}
    for R in (0.5, 1.0):
        B = ll.build(gal, galF, lf, R=R); pos = B["pos"]; r = np.linalg.norm(pos, axis=1)
        for lo, hi in ((5, 40), (40, 100), (100, 180)):
            k = (r > lo) & (r < hi); a = np.linalg.norm(ll.lean_at(B, pos[k]), axis=1) * U; a = a[np.isfinite(a)]
            print(f"reach {R} Mpc, galaxies {lo}-{hi} Mpc ({len(a)}): lean median {np.median(a):.2e} m/s^2, "
                  f"16-84% {np.percentile(a, 16):.2e}-{np.percentile(a, 84):.2e}")
        s = [f"{k} {np.linalg.norm(ll.lean_at(B, sgd(l, b) * v / ll.H)) * U:.2e}" for k, (l, b, v) in places.items()]
        print(f"  at the Milky Way {np.linalg.norm(ll.lean_at(B, np.zeros((1, 3)))) * U:.2e}; " + "; ".join(s))


if __name__ == "__main__":
    main()
