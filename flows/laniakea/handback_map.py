"""The Ocean's load map with each eddy handing back to its river (v3.18 working file; not in the paper).
Rule (Keith, 5 Dec 19:33: an eddy carries a fixed amount from its setting; its reach is where that is handed back to
the river): an eddy's swirl hands back where its own turning V^2/r has fallen to the lean a of the wide current at its
place. Its reach is then V^2/a and its load V^2 R/G = Mb g_dagger / a: k = g_dagger/a times its bound matter.
The lean is made by the same eddies, so a and the loads are solved together.
  Global form: one a for all. The lean is linear in the load and the eddies dominate it, so a = (g_dagger/a) * a_b,
  with a_b the lean from bound matter alone: a = sqrt(g_dagger * a_b) (plus the stars' own small part).
  Local form: each galaxy's a is the lean at its own place, iterated to agreement (with a floor where the lean
  vanishes, at the bottoms of basins and on divides).
Map as laniakea_ledge.py: 2MRS stars (K band, M/L 0.6), hidden strip mirrored in, galaxies below the survey's limit
from its own luminosity function, isolated Poisson solve in a 230 Mpc sphere, uniform part removed, smoothing 5 Mpc
(and 8). Bound matter here is stars only; gas is not in the map.
Compared with: isolated lensing (lensing/reach_test.py: a 1.0-1.5e-12 preferred, up to about 2e-12) and the clusters
(clusters/reach_aend.py: Coma 1.0-1.4, A1367 1.3-1.9, A2199 1.2-1.8 e-12).
Usage: python3 handback_map.py <repo root>
"""
import importlib.util, sys, pathlib, numpy as np
from scipy.spatial import cKDTree
here = pathlib.Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("ll", here / "laniakea_ledge.py")
ll = importlib.util.module_from_spec(spec); spec.loader.exec_module(ll)
ll.ROOT = pathlib.Path(sys.argv[1])
U = 1e6 / 3.0857e22                       # (km/s)^2/Mpc -> m/s^2
GD = ll.GDAG / U                          # g_dagger in (km/s)^2/Mpc


def field(pos, m, Rmax=230.0, cell=4.0, sig=5.0):
    """The lean grid from point loads m at pos (as ll.build, with the loads given)."""
    n = int(np.ceil(2 * Rmax / cell)); edges = -Rmax + cell * np.arange(n + 1)
    rho, _ = np.histogramdd(pos, bins=[edges] * 3, weights=m)
    ctr = 0.5 * (edges[1:] + edges[:-1]); X, Y, Z = np.meshgrid(ctr, ctr, ctr, indexing="ij")
    sph = X ** 2 + Y ** 2 + Z ** 2 < Rmax ** 2
    rho = np.where(sph, rho - rho[sph].sum() / sph.sum(), 0.0)
    N = 2 * n; k = np.fft.fftfreq(N, d=cell) * 2 * np.pi
    KX, KY, KZ = np.meshgrid(k, k, k, indexing="ij")
    rr = np.fft.fftfreq(N, d=1.0 / N) * cell; RX, RY, RZ = np.meshgrid(rr, rr, rr, indexing="ij")
    rad = np.sqrt(RX ** 2 + RY ** 2 + RZ ** 2); rad[0, 0, 0] = 0.5 * cell
    big = np.zeros((N, N, N)); big[:n, :n, :n] = rho
    phi = np.real(np.fft.ifftn(np.fft.fftn(big) * np.fft.fftn(-ll.GK / rad)
                              * np.exp(-0.5 * (KX ** 2 + KY ** 2 + KZ ** 2) * sig ** 2)))[:n, :n, :n]
    return dict(ctr=ctr, lean=np.stack(np.gradient(-phi, cell)))


def amp(B, pts):
    return np.linalg.norm(ll.lean_at(B, pts), axis=1)


def main():
    gal, galF, lf = ll.galaxies()
    D = galF.D.values; pos = (ll.gvec(galF.GLON.values, galF.GLAT.values) @ ll.RSG.T) * D[:, None]
    Mb, _, V = ll.loads(galF.MK.values, 0.0)
    w = np.minimum(ll.weight_fn(0.0, *lf)(galF.Mlim.values), 25.0)     # bound matter below the limit, by luminosity
    ins = (D < 230) & (D > 1.0); pos, Mb, V, w = pos[ins], Mb[ins], V[ins], w[ins]
    r = np.linalg.norm(pos, axis=1); use = (r > 5) & (r < 180)
    sgd = lambda l, b: ll.gvec(np.array([l]), np.array([b])) @ ll.RSG.T
    places = {"Milky Way": np.zeros((1, 3))}
    for k_, (l, b, v) in {"Coma": (58.1, 88.0, 7190), "A1367": (234.8, 73.0, 6500), "A2199": (62.9, 43.7, 9000)}.items():
        places[k_] = sgd(l, b) * v / ll.H
    # isolated, as the lensing lenses: no neighbour with more than 10% of the bound matter within 4 Mpc (2MRS only)
    tree = cKDTree(pos); iso = np.zeros(len(pos), bool)
    for i in np.where(use & (Mb > 10 ** 10.3))[0]:
        nb = [j for j in tree.query_ball_point(pos[i], 4.0) if j != i]
        iso[i] = not np.any(Mb[nb] > 0.1 * Mb[i])
    print(f"2MRS galaxies in the map {len(pos)}; isolated as the lensing lenses (log Mb > 10.3): {iso.sum()}")
    for sig in (5.0, 8.0):
        Bb = field(pos, Mb * w, sig=sig)                       # bound matter alone
        ab = amp(Bb, pos[use]); ab_med = np.median(ab)
        a_glob = np.sqrt(GD * ab_med + (ab_med / 2) ** 2) + ab_med / 2    # a = a_b (1 + g/a): a^2 - a_b a - g a_b = 0
        print(f"\nsmoothing {sig:.0f} Mpc: lean from bound matter alone at galaxies, median {ab_med*U:.2e} m/s^2;"
              f" global handback a = {a_glob*U:.2e} m/s^2 = g_dagger/{GD/a_glob:.0f}")
        # check: the map with every eddy at k = g/a_glob gives back a_glob
        Bg = field(pos, Mb * w * (1 + GD / a_glob), sig=sig); ag = amp(Bg, pos[use])
        print(f"  check: map with k = {GD/a_glob:.0f}: median lean {np.median(ag)*U:.2e} (16-84% {np.percentile(ag,16)*U:.2e}-{np.percentile(ag,84)*U:.2e});"
              f" at isolated galaxies {np.median(amp(Bg, pos[iso]))*U:.2e}; "
              + "; ".join(f"{k_} {amp(Bg, p)[0]*U:.2e}" for k_, p in places.items()))
        for floor in (0.1, 0.3):
            a = np.full(len(pos), a_glob)
            for it in range(40):
                B = field(pos, Mb * w * (1 + GD / a), sig=sig)
                an = np.maximum(amp(B, pos), floor * a_glob)
                an = np.where(np.isfinite(an), an, a_glob)
                change = np.median(np.abs(np.log(an / a))); a = np.sqrt(a * an)
                if change < 1e-3: break
            k = GD / a
            print(f"  local handback (floor {floor} x global, {it+1} steps): a at galaxies median {np.median(a[use])*U:.2e} "
                  f"(16-84% {np.percentile(a[use],16)*U:.2e}-{np.percentile(a[use],84)*U:.2e}); k median {np.median(k[use]):.0f};"
                  f" at the floor {np.mean(a[use] <= floor * a_glob * 1.001)*100:.0f}%; isolated {np.median(a[iso])*U:.2e}; "
                  + "; ".join(f"{k_} {amp(B, p)[0]*U:.2e}" for k_, p in places.items()))


if __name__ == "__main__":
    main()
