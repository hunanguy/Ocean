"""How much slower time is made at a place than on the fast-time high ground it lies below, and how sharply the lean
in time bends there, against the lean of the river each place's eddies hand back to (v3.18 working file; not in the
paper).

Keith, 6 Dec 2026: 11:21 (the wide flow splits off a fast-time ridge and runs down into the slower-time basins, with
rivers carving channels along the drop; "Real rivers don't come in set sizes though"); 11:24 ("nothing drags. Check
the paper"); 11:26 ("Extra energy would in the lean bending toward more gravity, I think"); 11:28 ("an eddy is a
river turned into a spiral in time"); 11:33 (an eddy and its galaxy have their own lean and pattern, apart from the
current they are carried in); 11:35 ("I used gravity, but its a lean in time"); 11:36: "Yes."

Nothing is gathered or carried (v3.17: "Its builds produce its Ocean where they are, none carried along it"; "nothing
pours in and nothing piles up"; "Nothing is dissipated"). So nothing is summed along channels. Two things are read at
each place from the load map, both local to the map:
  depth   how much less time is made at the place than on the high ground: share(place) - share(high), a clock running
          at 1 - share (v3.17, Section 12.7). Three readings of "the high ground it lies below" (my picks): the first
          high reached going up the share's slope from the place (steepest ascent toward faster time, on the map's
          cells), and the fastest-time place within 30 and within 60 Mpc.
  bend    how sharply the lean in time turns there: the curvature of the lean's lines, |(t . grad) t| with t the lean's
          direction, in 1/Mpc.
The map: as handback_map.py / handback_far.py (2MRS stars, M/L_K 0.6, galaxies below the limit by weighting, uniform
part removed, Gaussian smoothing), with every eddy at k = g_dag / a_global, so the load is stars plus eddies. Weight
cap 1000 (the 25 cap made a false lean far out, 5 Dec). Map 300 Mpc on 6 Mpc cells (A1795 at about 250 Mpc), and
230 Mpc on 4 Mpc cells as a check; smoothing 5 Mpc (and 8).
Places: Coma, A1367, A2199, A1795 at their v/H positions and their CF4 distances; isolated 2MRS galaxies (log Mb > 10.3,
no neighbour with more than 10% of their bound matter within 4 Mpc, as handback_map.py) as a stand-in for the lensing
sample, which lies beyond the map.
The river's lean read from each place's eddies (the handback, 5 Dec runs; x 1e-12 m/s^2): isolated galaxies' lensing
1.0-1.5 preferred (about 1.2-1.5 best); Coma 0.98-1.43, A1367 1.27-1.86, A2199 1.22-1.78 (Taylor stars, f 1, full
member lists); A1795 0.65-0.90 with its list to -18.7, against Coma's 0.92-1.33 cut the same way.
Usage: python3 river_drop.py <Ocean repo root>
"""
import importlib.util, sys, pathlib, numpy as np
from scipy.interpolate import RegularGridInterpolator as RGI
from scipy.spatial import cKDTree
from scipy.stats import spearmanr
here = pathlib.Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("ll", here / "laniakea_ledge.py")
ll = importlib.util.module_from_spec(spec); spec.loader.exec_module(ll)
ll.ROOT = pathlib.Path(sys.argv[1])
U = 1e6 / 3.0857e22                       # (km/s)^2/Mpc -> m/s^2
GD = ll.GDAG / U
C2 = ll.C_KMS ** 2
PLACES = {"Coma": (58.1, 88.0, 7190, 95.1 / 1.0232), "A1367": (234.8, 73.0, 6500, 91.0 / 1.0216),
          "A2199": (62.9, 43.7, 9000, 125.8 / 1.0302), "A1795": (33.8, 77.2, 18470, 266.8 / 1.0616)}
NEED = {"isolated": (1.2, 1.5), "Coma": (0.98, 1.43), "A1367": (1.27, 1.86), "A2199": (1.22, 1.78),
        "A1795 (Coma-matched)": (0.65 / 0.92 * 0.98, 0.90 / 1.33 * 1.43)}


def field(pos, m, Rmax, cell, sig):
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
    lean = np.stack(np.gradient(-phi, cell))
    return dict(ctr=ctr, phi=phi, share=-2 * phi / C2, lean=lean, cell=cell, Rmax=Rmax, n=n, sph=sph, XYZ=(X, Y, Z))


def interp(B, arr, pts):
    return RGI((B["ctr"],) * 3, arr, bounds_error=False, fill_value=np.nan)(pts)


def bend(B):
    L = B["lean"]; a = np.linalg.norm(L, axis=0); t = L / np.where(a > 0, a, np.inf)
    g = [np.gradient(t[i], B["cell"]) for i in range(3)]                 # g[i][j] = d t_i / d x_j
    k = np.stack([sum(t[j] * g[i][j] for j in range(3)) for i in range(3)])
    return np.linalg.norm(k, axis=0)


def ascend(B, p):
    """Steepest ascent of the potential (toward faster time) from the cell holding p, to the first local high."""
    phi, n, cell = B["phi"], B["n"], B["cell"]
    c = np.clip(((np.asarray(p) + B["Rmax"]) / cell).astype(int), 0, n - 1)
    offs = [np.array(o) for o in np.ndindex(3, 3, 3) if o != (1, 1, 1)]
    for _ in range(400):
        best, bc = phi[tuple(c)], None
        for o in offs:
            q = c + o - 1
            if np.all((q >= 0) & (q < n)) and B["sph"][tuple(q)]:
                v = phi[tuple(q)]
                if (v - phi[tuple(c)]) / np.linalg.norm(o - 1) > 0 and v > best:
                    best, bc = v, q
        if bc is None: break
        c = bc
    return phi[tuple(c)], B["ctr"][c]


def highest_within(B, p, R):
    X, Y, Z = B["XYZ"]
    m = ((X - p[0]) ** 2 + (Y - p[1]) ** 2 + (Z - p[2]) ** 2 < R ** 2) & B["sph"]
    return B["phi"][m].max()


def main():
    gal, galF, lf = ll.galaxies()
    sgd = lambda l, b: (ll.gvec(np.array([l]), np.array([b])) @ ll.RSG.T)[0]
    D = galF.D.values; pos0 = (ll.gvec(galF.GLON.values, galF.GLAT.values) @ ll.RSG.T) * D[:, None]
    Mb0, _, _ = ll.loads(galF.MK.values, 0.0)
    w0 = np.minimum(ll.weight_fn(0.0, *lf)(galF.Mlim.values), 1000.0)
    for Rmax, cell, sig in [(300.0, 6.0, 5.0), (300.0, 6.0, 8.0), (230.0, 4.0, 5.0)]:
        ins = (D < Rmax) & (D > 1.0); pos, Mb, w = pos0[ins], Mb0[ins], w0[ins]
        r = np.linalg.norm(pos, axis=1); use = (r > 5) & (r < 0.8 * Rmax)
        Bb = field(pos, Mb * w, Rmax, cell, sig)
        ab = np.median(np.linalg.norm(np.stack([interp(Bb, Bb["lean"][k], pos[use]) for k in range(3)], -1), axis=1))
        ag = np.sqrt(GD * ab + (ab / 2) ** 2) + ab / 2
        B = field(pos, Mb * w * (1 + GD / ag), Rmax, cell, sig)
        kap = bend(B)
        print(f"\nmap {Rmax:.0f} Mpc, {cell:.0f} Mpc cells, smoothing {sig:.0f} Mpc: global handback a {ag*U*1e12:.2f}e-12 m/s^2")
        rows = []
        def read(p):
            sh = interp(B, B["share"], p[None])[0]
            ph_a, at = ascend(B, p)
            d_a = sh - (-2 * ph_a / C2)
            d30 = sh - (-2 * highest_within(B, p, 30) / C2); d60 = sh - (-2 * highest_within(B, p, 60) / C2)
            L = np.linalg.norm([interp(B, B["lean"][k], p[None])[0] for k in range(3)]) * U * 1e12
            return d_a, np.linalg.norm(at - p), d30, d60, interp(B, kap, p[None])[0], L
        print("  place (position)       depth below: first high (Mpc away) | highest within 30 | 60 Mpc    bend (1/Mpc)   map's lean")
        vals = {}
        for k, (l, b, v, dc) in PLACES.items():
            for lab, dist in (("v/H", v / ll.H), ("CF4", dc)):
                p = sgd(l, b) * dist
                if np.linalg.norm(p) > Rmax - 15:
                    continue
                d_a, da, d30, d60, kp, L = read(p)
                vals.setdefault(k, []).append((d_a, d30, d60, kp))
                print(f"  {k:6s} ({lab})          {d_a*1e6:6.2f}e-6 ({da:4.0f})            | {d30*1e6:6.2f}e-6         | {d60*1e6:6.2f}e-6   "
                      f"{kp:.3f}          {L:.2f}e-12")
        # isolated galaxies
        tree = cKDTree(pos); iso = []
        for i in np.where(use & (Mb > 10 ** 10.3) & (r < min(180, 0.8 * Rmax)))[0]:
            nb = [j for j in tree.query_ball_point(pos[i], 4.0) if j != i]
            if not np.any(Mb[nb] > 0.1 * Mb[i]):
                iso.append(i)
        iso = np.array(iso); rng = np.random.default_rng(0); sub = rng.choice(iso, min(400, len(iso)), replace=False)
        rs = np.array([read(pos[i]) for i in sub])
        allg = rng.choice(np.where(use & (r < min(180, 0.8 * Rmax)))[0], 400, replace=False)
        ra = np.array([read(pos[i]) for i in allg])
        for lab, R in (("isolated galaxies", rs), ("all galaxies", ra)):
            q = lambda c: np.percentile(R[:, c], [16, 50, 84])
            print(f"  {lab} (n {len(R)}): first high {q(0)[1]*1e6:.2f}e-6 ({q(0)[0]*1e6:.2f}-{q(0)[2]*1e6:.2f}); within 30 "
                  f"{q(2)[1]*1e6:.2f}e-6 ({q(2)[0]*1e6:.2f}-{q(2)[2]*1e6:.2f}); within 60 {q(3)[1]*1e6:.2f}e-6 "
                  f"({q(3)[0]*1e6:.2f}-{q(3)[2]*1e6:.2f}); bend {q(4)[1]:.3f} ({q(4)[0]:.3f}-{q(4)[2]:.3f}); lean {q(5)[1]:.2f}e-12")
        vals["isolated"] = [(np.median(rs[:, 0]), np.median(rs[:, 2]), np.median(rs[:, 3]), np.median(rs[:, 4]))]
        # order against the river's lean the eddies need
        names = [k for k in ("isolated", "Coma", "A1367", "A2199", "A1795") if k in vals]
        need = np.array([np.mean(NEED["A1795 (Coma-matched)" if k == "A1795" else k]) for k in names])
        print("  order by the lean needed (low to high): " + ", ".join(f"{names[i]} {need[i]:.2f}" for i in np.argsort(need)))
        for j, lab in enumerate(("first high", "within 30", "within 60", "bend")):
            x = np.array([np.mean([t[j] for t in vals[k]]) for k in names])
            rho = spearmanr(need, x).correlation
            print(f"    {lab:11s}: " + ", ".join(f"{names[i]} {x[i]*(1e6 if j < 3 else 1):.2f}" for i in np.argsort(need))
                  + f"   rank correlation {rho:+.2f}")


if __name__ == "__main__":
    main()
