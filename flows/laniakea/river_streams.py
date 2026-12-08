"""Do rivers show in Laniakea's measured motions? (v3.18 working file; not in the paper.)

Keith (5 Dec 2026): an eddy hands back to its river while attached; galaxies line up along a river, each moving
further from it over time. In the Ocean the microwave light's rest frame is the settled Ocean's (overview), so CF4's
measured motions are motions against the settled Ocean and include what a river carries. The load map
(laniakea_ledge.py) gives the lean at each place. What the lean does not account for is the leftover; a river would
show in it as a stream.

Steps:
  1. Leftover motion of each CF4 group: measured line-of-sight motion minus (one number per lean) x the lean's
     line-of-sight part, as laniakea_ledge.py (that number fitted once, for all groups).
  2. Lines of galaxies, from the same load (2MRS stars and eddies, smoothed 3 Mpc on 2 Mpc cells): cells where the
     load curves down across two directions and runs along the third (two negative eigenvalues of its curvature),
     load above the 90th percentile (85 and 95 run as checks), and curving along the line less than half as
     much as across it (my picks). The third direction is the line's. Connected cells form one line;
     each line's direction is turned to one sense along it.
  3. Three numbers, each against 200 simulated catalogues in which groups move only as the lean says (plus 300 km/s
     of scatter, my pick) and only distance errors are added (as laniakea_checks.py):
     A. streams along lines: for each line with 5 or more groups on it (within 2 Mpc of its cells), the speed along
        the line that best fits their leftover; summed squared significance over lines;
     B. the same with groups beside lines (2-8 Mpc), each taking its nearest line's direction;
     C. motion across lines: one speed away from (positive) or toward (negative) the nearest line, for groups
        1-8 Mpc from it (Keith's 21:00 statement).
Only line-of-sight motion is measured, so each speed is read through its projection on the line of sight.
Positions are by redshift (cz/H), as the load map's are; the simulations carry the same displacement.

Borrowed steps (flagged): as laniakea_ledge.py (2MRS, K-band M/L 0.6, its luminosity function, the hidden strip
mirrored, CF4 distances, H 74 read from CF4); the line finder's smoothing, cell and threshold (my picks).
Usage: python3 river_streams.py <repo root> [nsim]
"""
import sys, pathlib, importlib.util, warnings
import numpy as np, pandas as pd
from scipy.ndimage import gaussian_filter, label
from scipy.spatial import cKDTree
here = pathlib.Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("ll", here / "laniakea_ledge.py")
ll = importlib.util.module_from_spec(spec); spec.loader.exec_module(ll)
ll.ROOT = pathlib.Path(sys.argv[1])
NSIM = int(sys.argv[2]) if len(sys.argv) > 2 else 200
warnings.filterwarnings("ignore")
H = ll.H
import os
RL, CELL = 90.0, 2.0
SM = float(os.environ.get("SM", "3.0")); PCT = float(os.environ.get("PCT", "90"))   # smoothing (Mpc), load percentile
DMIN, DMAX = 15.0, 80.0                         # groups used: cz/H in this range (2MRS dense enough for lines)


def line_map(B):
    n = int(2 * RL / CELL); edges = -RL + CELL * np.arange(n + 1); ctr = 0.5 * (edges[1:] + edges[:-1])
    rho, _ = np.histogramdd(B["pos"], bins=[edges] * 3, weights=B["m"])
    rho = gaussian_filter(rho, SM / CELL)
    g = np.gradient(rho, CELL); Hs = np.empty(rho.shape + (3, 3))
    for i in range(3):
        gi = np.gradient(g[i], CELL)
        for j in range(3):
            Hs[..., i, j] = gi[j]
    Hs = 0.5 * (Hs + np.swapaxes(Hs, -1, -2))
    lam, vec = np.linalg.eigh(Hs)                 # ascending
    X, Y, Z = np.meshgrid(ctr, ctr, ctr, indexing="ij"); r = np.sqrt(X ** 2 + Y ** 2 + Z ** 2)
    inside = (r < DMAX + 5) & (r > 5)
    thr = np.percentile(rho[inside], PCT)
    fil = inside & (lam[..., 0] < 0) & (lam[..., 1] < 0) & (np.abs(lam[..., 2]) < 0.5 * np.abs(lam[..., 1])) & (rho > thr)
    lab, nlab = label(fil)                       # face-connected cells
    t = vec[..., :, 2]                            # direction along the line (eigenvector of the largest eigenvalue)
    idx = np.argwhere(fil); pts = np.c_[ctr[idx[:, 0]], ctr[idx[:, 1]], ctr[idx[:, 2]]]
    tt = t[fil]; ll_ = lab[fil]
    for k in range(1, nlab + 1):                  # one sense along each line
        m = ll_ == k
        if m.sum() < 2: continue
        w, v = np.linalg.eigh(tt[m].T @ tt[m]); e = v[:, -1]
        tt[m] *= np.sign(tt[m] @ e)[:, None]
    return dict(pts=pts, t=tt, lab=ll_, n=nlab, tree=cKDTree(pts), cells=fil.sum())


def stats(L, P, u, res, w):
    d, j = L["tree"].query(P); t = L["t"][j]; lb = L["lab"][j]
    p = (u * t).sum(1)                            # line-of-sight part of the line's direction
    out = {}
    for key, sel in (("A", d < 2.0), ("B", (d >= 2.0) & (d < 8.0))):
        chi, k, rows = 0.0, 0, []
        for c in np.unique(lb[sel]):
            m = sel & (lb == c)
            if m.sum() < 5: continue
            S = np.sum(w[m] * p[m] ** 2)
            if S <= 0: continue
            s = np.sum(w[m] * res[m] * p[m]) / S; sg = 1 / np.sqrt(S)
            chi += (s / sg) ** 2; k += 1; rows.append((c, m.sum(), s, sg, P[m].mean(0)))
        out[key] = (chi, k, rows)
    m = (d >= 1.0) & (d < 8.0)
    nvec = P - L["pts"][j]; nvec -= (nvec * t).sum(1)[:, None] * t
    nn = np.linalg.norm(nvec, axis=1); ok = m & (nn > 0.5)
    q = (u[ok] * nvec[ok] / nn[ok, None]).sum(1)
    S = np.sum(w[ok] * q ** 2); out["C"] = (np.sum(w[ok] * res[ok] * q) / S, 1 / np.sqrt(S), ok.sum())
    out["n_on"] = int((d < 2).sum()); out["n_beside"] = int(((d >= 2) & (d < 8)).sum())
    return out


def main():
    gal, galF, lf = ll.galaxies(); SIG = float(os.environ.get("SIG", "5.0")); B = ll.build(gal, galF, lf, sig=SIG)
    L = line_map(B)
    cf = ll.rd(ll.ROOT / "flows/cf4/j_apj_944_94_groups.tsv")
    for c in ["e_DMzp", "Vcmb", "GLON", "GLAT", "Dist"]:
        cf[c] = pd.to_numeric(cf[c], errors="coerce")
    cf = cf.dropna(subset=["e_DMzp", "Vcmb", "Dist"])
    u = ll.gvec(cf.GLON.values, cf.GLAT.values) @ ll.RSG.T; cz = cf.Vcmb.values; d = cf.Dist.values; e = cf.e_DMzp.values
    with np.errstate(all="ignore"):
        vp = cz * np.log(cz / (H * d)); sv = cz * np.log(10) / 5 * e
    sel = (cz / H > DMIN) & (cz / H < DMAX) & (e <= 0.2) & np.isfinite(vp)
    VIRGO = ll.gvec(np.array([283.8]), np.array([74.4]))[0] @ ll.RSG.T * 1400 / H
    if os.environ.get("NOVIRGO") == "1":           # leave out Virgo's surroundings (within 12 Mpc by redshift position)
        sel &= np.linalg.norm(u_all := (ll.gvec(cf.GLON.values, cf.GLAT.values) @ ll.RSG.T) * (cz / H)[:, None] - VIRGO, axis=1) > 12
    u, cz, d, e, vp, sv = u[sel], cz[sel], d[sel], e[sel], vp[sel], sv[sel]
    P = u * (cz / H)[:, None]
    ar = (ll.lean_at(B, P) * u).sum(1); w0 = 1 / sv ** 2
    b = np.linalg.lstsq(np.stack([ar, np.ones_like(ar)], 1) * np.sqrt(w0)[:, None], vp * np.sqrt(w0), rcond=None)[0]
    res = vp - b[0] * ar - b[1]; w = 1 / (sv ** 2 + 300.0 ** 2)
    print(f"lean map smoothing {SIG} Mpc; Virgo left out: {os.environ.get('NOVIRGO') == '1'}"); print(f"line map: {L['cells']} cells in {L['n']} lines (smoothing {SM} Mpc, cells {CELL} Mpc, load above {PCT:.0f}th percentile)")
    print(f"CF4 groups {DMIN:.0f}-{DMAX:.0f} Mpc with e_DM <= 0.2: {sel.sum()}; speed per lean fitted once: {b[0]:.3f}, offset {b[1]:.0f} km/s")
    D = stats(L, P, u, res, w)
    print(f"groups on lines (< 2 Mpc) {D['n_on']}, beside (2-8 Mpc) {D['n_beside']}")
    # simulations: groups move as the lean says plus 300 km/s scatter; distance errors as CF4 gives them
    rng = np.random.default_rng(7); sims = {"A": [], "B": [], "C": []}
    vtrue = b[0] * (ll.lean_at(B, u * d[:, None]) * u).sum(1) + b[1]
    for _ in range(NSIM):
        czm = H * d + vtrue + rng.normal(0, 300, len(d)); dobs = d * 10 ** (0.2 * e * rng.normal(size=len(d)))
        with np.errstate(all="ignore"):
            vm = czm * np.log(czm / (H * dobs))
        svm = czm * np.log(10) / 5 * e; Pm = u * (czm / H)[:, None]
        arm = (ll.lean_at(B, Pm) * u).sum(1); ok = np.isfinite(vm) & np.isfinite(arm)
        w0m = np.where(ok, 1 / svm ** 2, 0.0); arm0 = np.nan_to_num(arm); vm0 = np.nan_to_num(vm)
        bm = np.linalg.lstsq(np.stack([arm0, np.ones_like(arm0)], 1) * np.sqrt(w0m)[:, None], vm0 * np.sqrt(w0m), rcond=None)[0]
        rm = np.where(ok, vm0 - bm[0] * arm0 - bm[1], 0.0); wm = np.where(ok, 1 / (svm ** 2 + 300.0 ** 2), 0.0)   # each simulation fits its own number
        S = stats(L, Pm, u, rm, wm)
        sims["A"].append(S["A"][0] - S["A"][1]); sims["B"].append(S["B"][0] - S["B"][1]); sims["C"].append(S["C"][0])
    for key, lab in (("A", "streams along lines, groups on them"), ("B", "streams along lines, groups beside them (2-8 Mpc)")):
        chi, k, rows = D[key]; x = chi - k; sm = np.array(sims[key])
        print(f"{key}. {lab}: {k} lines; sum of squared significance {chi:.1f} against {k} expected (excess {x:+.1f}); "
              f"simulated excess {sm.mean():+.1f} ± {sm.std():.1f}; data above {np.mean(sm < x) * 100:.0f}% of simulations")
        for c, nm, s, sg, pc in sorted(rows, key=lambda r: -abs(r[2] / r[3]))[:6]:
            print(f"     line {c:4d}: {nm:3d} groups, speed along it {s:+6.0f} ± {sg:4.0f} km/s, at SG {np.round(pc).astype(int)} Mpc")
    v, sg, n = D["C"]; sm = np.array(sims["C"])
    print(f"C. motion across lines (positive = away), groups 1-8 Mpc from a line ({n}): {v:+.0f} ± {sg:.0f} km/s; "
          f"simulated {sm.mean():+.0f} ± {sm.std():.0f}; data minus simulated mean {v - sm.mean():+.0f} ({(v - sm.mean()) / sm.std():+.1f} sd)")


if __name__ == "__main__":
    main()
