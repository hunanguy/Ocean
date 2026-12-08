"""The handback rule on a deeper load map, to read the lean at A1795 and A2029 (v3.18 working file; not in the paper).
As handback_map.py (each eddy's reach V^2/a, a the wide current's lean at its own place, solved by repetition), with
the map taken out to 380 Mpc on 6 Mpc cells. 2MRS (K < 11.75) thins out past about 200 Mpc: beyond it only
galaxies brighter than the luminosity function's knee remain, and the load of the rest is carried by weighting
(capped at 25 by default; WCAP sets it), so the lean far out is rough. Checked against the 230 Mpc map at Coma, A1367 and A2199.
Usage: python3 handback_far.py <repo root>
"""
import importlib.util, sys, os, pathlib, numpy as np
here = pathlib.Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("ll", here / "laniakea_ledge.py")
ll = importlib.util.module_from_spec(spec); spec.loader.exec_module(ll)
ll.ROOT = pathlib.Path(sys.argv[1])
spec2 = importlib.util.spec_from_file_location("hb", here / "handback_map.py")
sys_argv = sys.argv; hb = importlib.util.module_from_spec(spec2); spec2.loader.exec_module(hb)
U, GD = hb.U, hb.GD
H = ll.H
# CF4 comoving distances (Mpc) where the clusters runs use them; cz/H otherwise
PLACES = {"Coma": (58.1, 88.0, 7190, 95.1 / 1.0232), "A1367": (234.8, 73.0, 6500, 91.0 / 1.0216),
          "A2199": (62.9, 43.7, 9000, 125.8 / 1.0302), "A1795": (33.8, 77.2, 18470, 266.8 / 1.0616),
          "A2029": (6.4, 50.5, 23000, 351.9 / 1.0767)}


def main():
    gal, galF, lf = ll.galaxies()
    sgd = lambda l, b: ll.gvec(np.array([l]), np.array([b])) @ ll.RSG.T
    D = galF.D.values; pos0 = (ll.gvec(galF.GLON.values, galF.GLAT.values) @ ll.RSG.T) * D[:, None]
    Mb0, _, V0 = ll.loads(galF.MK.values, 0.0)
    WCAP = float(os.environ.get("WCAP", "25"))
    w0 = np.minimum(ll.weight_fn(0.0, *lf)(galF.Mlim.values), WCAP)
    print(f"weight cap {WCAP:g}")
    for Rmax, cell in [tuple(map(float, x.split(":"))) for x in os.environ.get("MAPS", "230:4,230:6,380:6").split(",")]:
        ins = (D < Rmax) & (D > 1.0); pos, Mb, w = pos0[ins], Mb0[ins], w0[ins]
        r = np.linalg.norm(pos, axis=1); use = (r > 5) & (r < 0.8 * Rmax)
        Bb = hb.field(pos, Mb * w, Rmax=Rmax, cell=cell); ab = np.median(hb.amp(Bb, pos[use]))
        ag = np.sqrt(GD * ab + (ab / 2) ** 2) + ab / 2
        a = np.full(len(pos), ag)
        for it in range(40):
            B = hb.field(pos, Mb * w * (1 + GD / a), Rmax=Rmax, cell=cell)
            an = np.maximum(hb.amp(B, pos), 0.1 * ag); an = np.where(np.isfinite(an), an, ag)
            ch = np.median(np.abs(np.log(an / a))); a = np.sqrt(a * an)
            if ch < 1e-3: break
        out = []
        for k, (l, b, v, dc) in PLACES.items():
            p = sgd(l, b) * dc
            if np.linalg.norm(p) < Rmax - 10:
                # place's a: median over the galaxies within 5 Mpc of it, and the lean at the place itself
                near = np.linalg.norm(pos - p, axis=1) < 5
                out.append(f"{k} {hb.amp(B, p)[0]*U*1e12:.2f} (galaxies near {np.median(a[near])*U*1e12 if near.any() else np.nan:.2f}, n {near.sum()})")
        print(f"map {Rmax:.0f} Mpc, cells {cell:.0f} Mpc: global a {ag*U*1e12:.2f}; local median {np.median(a[use])*U*1e12:.2f} ({it+1} steps); "
              + "; ".join(out) + "  [x1e-12 m/s^2]")


if __name__ == "__main__":
    main()
