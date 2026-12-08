"""Checks on the Laniakea result (v3.18 working file; not in the paper). Uses laniakea_ledge.py.

1. The faster drop: leftover motion (after the lean) by load quarter, for all CF4 groups, groups with
   two or more distance methods, and groups with one; then 200 simulated catalogues in which groups move
   exactly as the lean says (plus 300 km/s of scatter, my pick) and only distance errors are added.
2. A second structure: every attractor and repeller of Dupuy & Courtois 2023 (Table A.1, CF4 galaxies;
   Mpc/h with h = 0.746) against the low points and high ground of the load map, at their resolution
   (smoothing 10.5 Mpc), against random places and against random galaxies weighted by their load;
   and CF4 motions inside our Laniakea and Perseus-Pisces basins.

Usage: python laniakea_checks.py [path to Ocean repo root]
"""
import sys, pathlib, warnings
import numpy as np, pandas as pd
from scipy.interpolate import RegularGridInterpolator as RGI
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import laniakea_ledge as ll
warnings.filterwarnings('ignore')
if len(sys.argv) > 1:
    ll.ROOT = pathlib.Path(sys.argv[1])
H, hh = ll.H, 0.746
DCa = {'Laniakea': (-62, -8, 39), 'Apus': (-125, -23, -31), 'Hercules': (-39, 70, 78), 'Lepus': (-62, -39, -109),
       'Perseus-Pisces': (47, -23, -31), 'Shapley': (-141, 62, -16)}
DCr = {'Sculptor Void': (23, -109, -16), 'near Bootes Void': (-31, 125, 8)}


def watershed(B):
    phi = B['phi']; n = phi.shape[0]; O = np.array(ll.OFFS)
    pad = np.pad(phi, 1, constant_values=np.inf)
    desc = np.zeros(phi.shape); arg = np.full(phi.shape, -1)
    for i, (dx, dy, dz) in enumerate(ll.OFFS):
        nb = pad[1 + dx:1 + dx + n, 1 + dy:1 + dy + n, 1 + dz:1 + dz + n]
        dd = (phi - nb) / np.sqrt(dx * dx + dy * dy + dz * dz); up = dd > desc; desc[up] = dd[up]; arg[up] = i
    idx = np.arange(n ** 3).reshape(n, n, n); I, J, K = np.indices(phi.shape); a_ = np.maximum(arg, 0)
    sk = np.where(arg >= 0, idx[np.clip(I + O[a_, 0], 0, n - 1), np.clip(J + O[a_, 1], 0, n - 1),
                                np.clip(K + O[a_, 2], 0, n - 1)], idx).ravel()
    while True:
        s2 = sk[sk]
        if np.array_equal(s2, sk): break
        sk = s2
    return sk.reshape(n, n, n)


def quarters(vp, sv, ar, dn):
    w = 1 / sv ** 2
    b = np.linalg.lstsq(np.stack([ar, np.ones_like(ar)], 1) * np.sqrt(w)[:, None], vp * np.sqrt(w), rcond=None)[0]
    res = vp - b[0] * ar - b[1]; q = np.quantile(dn, [0.25, 0.5, 0.75])
    bins = [dn < q[0], (dn >= q[0]) & (dn < q[1]), (dn >= q[1]) & (dn < q[2]), dn >= q[2]]
    return b, np.array([np.average(res[m], weights=w[m]) for m in bins])


def main():
    gal, galF, lf = ll.galaxies(); B = ll.build(gal, galF, lf)
    cf = ll.rd(ll.ROOT / 'flows/cf4/j_apj_944_94_groups.tsv')
    meth = ['DMcal', 'DMsnIa', 'DMfp', 'DMtf', 'DMsbfo', 'DMsbfi', 'DMsnII']
    for c in ['e_DMzp', 'Vcmb', 'GLON', 'GLAT', 'Dist'] + meth:
        cf[c] = pd.to_numeric(cf[c], errors='coerce')
    cf = cf.dropna(subset=['e_DMzp', 'Vcmb', 'Dist']); nm = cf[meth].notna().sum(1).values
    u = ll.gvec(cf.GLON.values, cf.GLAT.values) @ ll.RSG.T; cz = cf.Vcmb.values; d = cf.Dist.values; e = cf.e_DMzp.values
    with np.errstate(all='ignore'):
        vp = cz * np.log(cz / (H * d)); sv = cz * np.log(10) / 5 * e
    sel = (cz / H > 15) & (cz / H < 120) & (e <= 0.2) & np.isfinite(vp)
    lap = sum(np.gradient(np.gradient(B['phi'], B['cell'], axis=k), B['cell'], axis=k) for k in range(3))
    dens = RGI((B['ctr'],) * 3, -lap, bounds_error=False)
    lean_r = lambda pos, uu: (ll.lean_at(B, pos) * uu).sum(1)
    P = u * (cz / H)[:, None]
    print('1. leftover motion by load quarter (least .. most loaded), km/s')
    for lab, m in [('all groups', sel), ('two or more methods', sel & (nm >= 2)), ('one method', sel & (nm == 1))]:
        _, lo = quarters(vp[m], sv[m], lean_r(P[m], u[m]), dens(P[m]))
        print(f'   {lab} ({m.sum()}): ' + ', '.join(f'{x:+.0f}' for x in lo) + f'; least minus most {lo[0] - lo[3]:.0f}')
    b, _ = quarters(vp[sel], sv[sel], lean_r(P[sel], u[sel]), dens(P[sel]))
    ds, us, es = d[sel], u[sel], e[sel]; vtrue = b[0] * lean_r(us * ds[:, None], us) + b[1]
    rng = np.random.default_rng(42); los = []
    for _ in range(200):
        czm = H * ds + vtrue + rng.normal(0, 300, len(ds)); dobs = ds * 10 ** (0.2 * es * rng.normal(size=len(ds)))
        with np.errstate(all='ignore'):
            vm = czm * np.log(czm / (H * dobs))
        Pm = us * (czm / H)[:, None]; ok = np.isfinite(vm) & (czm > 0)
        los.append(quarters(vm[ok], czm[ok] * np.log(10) / 5 * es[ok], lean_r(Pm[ok], us[ok]), dens(Pm[ok]))[1])
    los = np.array(los)
    print('   simulated, distance errors only: ' + ', '.join(f'{m:+.0f}±{s:.0f}' for m, s in zip(los.mean(0), los.std(0)))
          + f'; least minus most {np.mean(los[:, 0] - los[:, 3]):.0f} ± {np.std(los[:, 0] - los[:, 3]):.0f}')
    print('2. Dupuy & Courtois 2023 attractors and repellers against the load map (smoothing 10.5 Mpc)')
    B10 = ll.build(gal, galF, lf, sig=10.5); sk = watershed(B10); ctr = B10['ctr']; n = len(ctr)
    X, Y, Z = np.meshgrid(ctr, ctr, ctr, indexing='ij'); ins = np.sqrt(X ** 2 + Y ** 2 + Z ** 2) < B10['Rmax'] - 15
    lp = np.array([[ctr[j] for j in np.unravel_index(q, (n, n, n))] for q in np.unique(sk[ins])])
    lp = lp[np.linalg.norm(lp, axis=1) < B10['Rmax'] - 15]
    rp = np.random.default_rng(3).normal(size=(5000, 3)); rp /= np.linalg.norm(rp, axis=1)[:, None]
    rp *= np.cbrt(np.random.default_rng(4).uniform(0.02, 1, 5000))[:, None] * (B10['Rmax'] - 20)
    dr = np.min(np.linalg.norm(rp[:, None] - lp[None], axis=2), axis=1)
    gp, gm = B10['pos'], B10['m']; r = np.linalg.norm(gp, axis=1); ok = (r < B10['Rmax'] - 20) & (r > 20)
    pick = np.random.default_rng(5).choice(np.where(ok)[0], 5000, p=gm[ok] / gm[ok].sum())
    dg = np.min(np.linalg.norm(gp[pick][:, None] - lp[None], axis=2), axis=1)
    print(f'   {len(lp)} low points; nearest low point to a random place: median {np.median(dr):.0f} Mpc; to a load-weighted galaxy: {np.median(dg):.0f} Mpc')
    for k, p in DCa.items():
        p = np.array(p) / hh; dd = np.min(np.linalg.norm(lp - p, axis=1))
        print(f'   {k:15s}: {dd:.0f} Mpc from our nearest low point; random places this close {np.mean(dr <= dd) * 100:.0f}%, load-weighted galaxies {np.mean(dg <= dd) * 100:.0f}%')
    shr = RGI((ctr,) * 3, B10['share'], bounds_error=False); allsh = B10['share'][ins]
    for k, p in DCr.items():
        p = np.array(p) / hh
        print(f'   {k:16s}: share lower than at {np.mean(allsh > shr(p[None])[0]) * 100:.0f}% of the volume (100% = highest ground)')
    sk0 = watershed(B); c0 = lambda pos: np.clip(((pos + B['Rmax']) / B['cell']).astype(int), 0, len(B['ctr']) - 1)
    lab = (lambda c: sk0[c[:, 0], c[:, 1], c[:, 2]])(c0(P[sel]))
    ar = lean_r(P[sel], u[sel]); v = vp[sel]; w = 1 / sv[sel] ** 2
    for k, q in [('Laniakea basin', (0, 0, 0)), ('Perseus-Pisces basin', (64, -16, -16))]:
        idb = (lambda c: sk0[c[0], c[1], c[2]])(c0(np.array(q))); m = lab == idb
        print(f'   CF4 groups in our {k} ({m.sum()}): correlation with the lean {np.corrcoef(ar[m], v[m])[0, 1]:.3f}, '
              f'weighted sign agreement {np.sum(w[m] * (np.sign(ar[m]) == np.sign(v[m]))) / w[m].sum():.3f}')


if __name__ == '__main__':
    main()
