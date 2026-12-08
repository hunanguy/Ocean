"""Laniakea's watershed from the Ocean's own load (v3.18 working file; not in the paper).

The lead (Keith, 3 Dec 2026): a broad region with less to rebuild makes time faster; every build leans
toward where less time is made; so such a region is high ground, and the wide flow runs off it into the
slower-time basins. This script builds the load from 2MRS galaxies (stars plus each galaxy's eddy by
Eq. 15), takes the share and the lean by the paper's rule (Section 12.7: travel is turned toward the
higher share at (c^2/2) grad(share)), finds the basins (where lean lines end), the high ground (where
the share is least) and the divide near us, and compares the lean with CF4's measured motions.

Nothing from another framework goes in: no fitted matter density, no growth factor, no prior.
Borrowed steps (measured or empirical, flagged): the Sun's motion relative to the microwave background
(the settled Ocean's frame, Section 5.1); the Local Group frame (Yahil et al. 1977) for the nearest
galaxies; stars' mass per K light (0.6, population models); the K-band luminosity function's
Schechter form (fitted here to 2MRS); the hidden strip along the Milky Way filled by mirroring;
the measured limit g† = 1.20e-10 m/s^2; CF4 distances (Cepheid, tip of the red giant branch, masers,
Tully-Fisher and fundamental-plane calibrations); one nearby expansion rate read from CF4 itself
(74), used to place both catalogues on one distance scale.

The uniform part of the load is removed: a load that is the same at every place makes no place
differ, so it turns nothing (Section 11.1, "a change that reaches every place alike").

Usage: python laniakea_ledge.py [path to Ocean repo root]   (default: two folders up)
"""
import sys, io, pathlib, itertools
import numpy as np, pandas as pd
from scipy.optimize import minimize
from scipy.special import gamma, gammaincc
from scipy.interpolate import RegularGridInterpolator as RGI

ROOT = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else pathlib.Path(__file__).resolve().parents[2]
H = 74.0            # nearby expansion rate read from CF4 (see main())
KLIM = 11.75        # 2MRS limit
GK = 4.30091e-9     # G, Mpc (km/s)^2 / Msun
GDAG = 1.20e-10     # the measured limit, m/s^2
UPS, MKSUN = 0.6, 3.28
C_KMS = 299792.458


def rd(path):
    lines = [l for l in open(path) if not l.startswith('#') and l.strip()]
    body = [l for l in lines[1:] if not set(l.strip().replace('\t', '')) <= set('-')]
    df = pd.read_csv(io.StringIO(''.join([lines[0]] + body)), sep='\t', dtype=str)
    return df.iloc[1:]  # drop the units row


def gvec(l, b):
    l, b = np.radians(l), np.radians(b)
    return np.stack([np.cos(b) * np.cos(l), np.cos(b) * np.sin(l), np.sin(b)], -1)


ZSG, XSG = gvec(47.37, 6.32), gvec(137.37, 0.0)
RSG = np.stack([XSG, np.cross(ZSG, XSG), ZSG])            # galactic -> supergalactic
APEX, VSUN = gvec(264.021, 48.253), 369.82                  # Sun relative to the microwave background


def loads(MK, R):
    Mb = UPS * 10 ** (-0.4 * (MK - MKSUN))
    V = (6.674e-11 * Mb * 1.989e30 * GDAG) ** 0.25 / 1e3      # V^4 = G Mb g†
    return Mb, V ** 2 * R / GK, V                             # eddy load inside R from V^2/(4 pi G r^2)


def upper_gamma(s, x):
    return gamma(s) * gammaincc(s, x) if s > 0 else (upper_gamma(s + 1, x) - x ** s * np.exp(-x)) / s


def galaxies():
    d = rd(ROOT / 'flows/2mrs/2mrs.tsv')
    for c in ['GLON', 'GLAT', 'Kcmag', 'cz']:
        d[c] = pd.to_numeric(d[c], errors='coerce')
    d = d.dropna(subset=['GLON', 'GLAT', 'Kcmag', 'cz']).copy()
    l, b = np.radians(d.GLON.values), np.radians(d.GLAT.values)
    vh = d.cz.values
    vLG = vh - 79 * np.cos(l) * np.cos(b) + 296 * np.sin(l) * np.cos(b) - 36 * np.sin(b)
    vC = vh + VSUN * (gvec(d.GLON.values, d.GLAT.values) @ APEX)
    wb = np.clip((vC - 2000) / 2000, 0, 1)
    d['v'] = (1 - wb) * vLG + wb * vC
    d['D'] = np.clip(d.v, 100, None) / H
    d['MK'] = d.Kcmag - 25 - 5 * np.log10(d.D)
    d['Mlim'] = KLIM - 25 - 5 * np.log10(d.D)
    d = d[d.v > -100].copy()
    # luminosity function (STY maximum likelihood, Schechter form), counted to M = -17
    s = (d.v > 1000) & (d.v < 20000) & (d.MK < -17)
    M, Ml = d.MK[s].values, np.minimum(d.Mlim[s].values, -17.0)
    def nll(p):
        Ms, a = p
        xm, xl = 10 ** (-0.4 * (M - Ms)), np.round(10 ** (-0.4 * (Ml - Ms)), 6)
        u = np.unique(xl); lu = dict(zip(u, np.log([upper_gamma(a + 1, v) for v in u])))
        return -((a + 1) * np.log(xm) - xm - np.array([lu[v] for v in xl])).sum()
    Ms, a = minimize(nll, [-24.0, -1.0], method='Nelder-Mead', options={'xatol': 1e-3, 'fatol': 1e-2}).x
    # hidden strip: mirror the neighbouring strip in
    bl, ll = d.GLAT.values, d.GLON.values
    edge = np.where((ll < 30) | (ll > 330), 8.0, 5.0)
    src = (np.abs(bl) > edge) & (np.abs(bl) < 2 * edge)
    cl = d[src].copy(); cl['GLAT'] = np.sign(cl.GLAT) * (2 * edge[src] - np.abs(cl.GLAT))
    return d, pd.concat([d, cl]), (Ms, a)


def weight_fn(R, Ms, a):
    Mg = np.linspace(-27.5, -17.0, 2101)
    x = 10 ** (-0.4 * (Mg - Ms)); Mb, Me, _ = loads(Mg, R)
    cum = np.cumsum(x ** (a + 1) * np.exp(-x) * (Mb + Me))
    return lambda Mlim: cum[-1] / np.interp(np.clip(Mlim, Mg[0], Mg[-1]), Mg, cum)


def build(gal, galF, lf, R=0.5, fill=True, Rmax=230.0, cell=4.0, sig=5.0, wcap=25.0, room=False):
    df = galF if fill else gal
    D = df.D.values; pos = (gvec(df.GLON.values, df.GLAT.values) @ RSG.T) * D[:, None]
    Mb, Me, V = loads(df.MK.values, R)
    if room:
        from scipy.spatial import cKDTree
        dd, _ = cKDTree(pos).query(pos, k=2); Me = V ** 2 * np.minimum(R, 0.5 * dd[:, 1]) / GK
    m = (Mb + Me) * np.minimum(weight_fn(R, *lf)(df.Mlim.values), wcap)
    ins = (D < Rmax) & (D > 1.0); pos, m = pos[ins], m[ins]
    n = int(np.ceil(2 * Rmax / cell)); edges = -Rmax + cell * np.arange(n + 1)
    rho, _ = np.histogramdd(pos, bins=[edges] * 3, weights=m)
    ctr = 0.5 * (edges[1:] + edges[:-1]); X, Y, Z = np.meshgrid(ctr, ctr, ctr, indexing='ij')
    sph = X ** 2 + Y ** 2 + Z ** 2 < Rmax ** 2
    rho = np.where(sph, rho - rho[sph].sum() / sph.sum(), 0.0)    # uniform part removed
    N = 2 * n; k = np.fft.fftfreq(N, d=cell) * 2 * np.pi
    KX, KY, KZ = np.meshgrid(k, k, k, indexing='ij')
    rr = np.fft.fftfreq(N, d=1.0 / N) * cell; RX, RY, RZ = np.meshgrid(rr, rr, rr, indexing='ij')
    rad = np.sqrt(RX ** 2 + RY ** 2 + RZ ** 2); rad[0, 0, 0] = 0.5 * cell
    big = np.zeros((N, N, N)); big[:n, :n, :n] = rho
    phi = np.real(np.fft.ifftn(np.fft.fftn(big) * np.fft.fftn(-GK / rad)
                              * np.exp(-0.5 * (KX ** 2 + KY ** 2 + KZ ** 2) * sig ** 2)))[:n, :n, :n]
    lean = np.stack(np.gradient(-phi, cell))       # (c^2/2) grad(share), (km/s)^2/Mpc
    return dict(ctr=ctr, phi=phi, share=-2 * phi / C_KMS ** 2, lean=lean, Rmax=Rmax, cell=cell, pos=pos, m=m)


OFFS = [o for o in itertools.product([-1, 0, 1], repeat=3) if o != (0, 0, 0)]


def analyse(B, places):
    phi, ctr, cell = B['phi'], B['ctr'], B['cell']; n = phi.shape[0]; O = np.array(OFFS)
    pad = np.pad(phi, 1, constant_values=np.inf); padm = np.pad(phi, 1, constant_values=-np.inf)
    desc = np.zeros(phi.shape); arg = np.full(phi.shape, -1); ismax = np.ones(phi.shape, bool)
    for i, (dx, dy, dz) in enumerate(OFFS):
        nb = pad[1 + dx:1 + dx + n, 1 + dy:1 + dy + n, 1 + dz:1 + dz + n]
        dd = (phi - nb) / np.sqrt(dx * dx + dy * dy + dz * dz); u = dd > desc; desc[u] = dd[u]; arg[u] = i
        ismax &= phi > padm[1 + dx:1 + dx + n, 1 + dy:1 + dy + n, 1 + dz:1 + dz + n]
    idx = np.arange(n ** 3).reshape(n, n, n); I, J, K = np.indices(phi.shape); a_ = np.maximum(arg, 0)
    sk = np.where(arg >= 0, idx[np.clip(I + O[a_, 0], 0, n - 1), np.clip(J + O[a_, 1], 0, n - 1),
                                np.clip(K + O[a_, 2], 0, n - 1)], idx).ravel()
    while True:
        s2 = sk[sk]
        if np.array_equal(s2, sk): break
        sk = s2
    sk = sk.reshape(n, n, n)
    X, Y, Z = np.meshgrid(ctr, ctr, ctr, indexing='ij'); Rr = np.sqrt(X ** 2 + Y ** 2 + Z ** 2)
    cellof = lambda p: tuple(np.clip(((np.array(p) + B['Rmax']) / cell).astype(int), 0, n - 1))
    at = lambda s: np.array([ctr[j] for j in np.unravel_index(s, (n, n, n))])
    low = sk[cellof((0, 0, 0))]; mem = (sk == low) & (Rr < B['Rmax'] - 10)
    other = (sk != low) & (Rr < B['Rmax'] - 10); dd = np.where(other, Rr, np.inf)
    j = np.unravel_index(np.argmin(dd), dd.shape)
    hm = ismax & (Rr < B['Rmax'] - 15)
    return dict(low=at(low), vol=mem.sum() * cell ** 3, divide=dd[j], divide_at=np.array([X[j], Y[j], Z[j]]),
                other_low=at(sk[j]), highs=(np.stack([X[hm], Y[hm], Z[hm]], 1), B['share'][hm]),
                ends={k: at(sk[cellof(p)]) for k, p in places.items()}, mem=mem)


def lean_at(B, pts):
    return np.stack([RGI((B['ctr'],) * 3, B['lean'][k], bounds_error=False)(pts) for k in range(3)], -1)


def angle(a, b):
    return np.degrees(np.arccos(np.clip(a @ b / np.linalg.norm(a) / np.linalg.norm(b), -1, 1)))


def main():
    sgd = lambda l, b: gvec(l, b) @ RSG.T
    places = {'Milky Way': (0, 0, 0), 'Norma-Centaurus': (-4700 / H, 1300 / H, 500 / H),
              'Shapley': (-12300 / H, 7400 / H, -300 / H), 'Dipole Repeller': (11000 / H, -6000 / H, 10000 / H)}
    for k, (l, b, v) in {'Virgo': (283.8, 74.4, 1400), 'Coma': (58.1, 88.0, 7190), 'Perseus': (150.6, -13.3, 5000),
                         'Hydra': (269.6, 26.5, 4000), 'Centaurus': (302.4, 21.6, 3400)}.items():
        places[k] = tuple(sgd(l, b) * v / H)
    cf = rd(ROOT / 'flows/cf4/j_apj_944_94_groups.tsv')
    for c in ['Ngal', 'DMzp', 'e_DMzp', 'Vcmb', 'GLON', 'GLAT', 'Dist']:
        cf[c] = pd.to_numeric(cf[c], errors='coerce')
    cf = cf.dropna(subset=['DMzp', 'e_DMzp', 'Vcmb', 'Dist'])
    s = (cf.Dist > 20) & (cf.Dist < 150) & (cf.e_DMzp <= 0.2)
    print(f'nearby expansion rate read from CF4 (median Vcmb/Dist, {s.sum()} groups): {np.median(cf.Vcmb[s] / cf.Dist[s]):.2f}')
    gal, galF, lf = galaxies()
    print(f'2MRS galaxies {len(gal)}; K luminosity function M* {lf[0]:.2f}, alpha {lf[1]:.3f}')
    LG = sgd(276.0, 30.0)
    for lab, kw in [('base: reach 0.5 Mpc, strip filled', {}), ('reach 0.2', {'R': 0.2}), ('reach 1.0', {'R': 1.0}),
                    ('rooms (half nearest neighbour)', {'room': True}), ('strip not filled', {'fill': False}),
                    ('depth 160 Mpc', {'Rmax': 160.0}), ('smoothing 8', {'sig': 8.0}), ('weight cap 10', {'wcap': 10.0}),
                    ('smoothing 12', {'sig': 12.0}), ('smoothing 16', {'sig': 16.0})]:
        B = build(gal, galF, lf, **kw); A = analyse(B, places)
        r = np.linalg.norm(B['pos'], axis=1); ok = r > 2
        a0 = (GK * B['m'][ok, None] * B['pos'][ok] / r[ok, None] ** 3).sum(0)
        same = [k for k in ['Virgo', 'Hydra', 'Centaurus', 'Norma-Centaurus'] if np.allclose(A['ends'][k], A['low'])]
        print(f'{lab}: our low point {np.round(A["low"])}, volume {A["vol"]:.2e} Mpc^3, divide {A["divide"]:.0f} Mpc '
              f'toward the basin ending at {np.round(A["other_low"])}, lean at us {angle(a0, LG):.0f} deg from the '
              f'Local Group motion, same basin: {same}, Shapley ends at {np.round(A["ends"]["Shapley"])}')
        if lab.startswith('base'):
            base, Abase = B, A
    hp, hv = Abase['highs']
    i = np.argmin(hv); LV = np.array([np.cos(np.radians(72)) * np.cos(np.radians(191)),
                                       np.cos(np.radians(72)) * np.sin(np.radians(191)), np.sin(np.radians(72))])
    print(f'deepest high: {np.round(hp[i])} Mpc, {angle(hp[i], LV):.0f} deg from the Local Void direction')
    j = np.argmin(np.linalg.norm(hp - np.array(places['Dipole Repeller']), axis=1))
    print(f'high nearest the Dipole Repeller: {np.round(hp[j])}, {np.linalg.norm(hp[j] - places["Dipole Repeller"]):.0f} Mpc from it')
    # CF4 measured motions against the lean
    u = gvec(cf.GLON.values, cf.GLAT.values) @ RSG.T; cz = cf.Vcmb.values; d = cf.Dist.values; e = cf.e_DMzp.values
    with np.errstate(all='ignore'):
        vp = cz * np.log(cz / (H * d)); sv = cz * np.log(10) / 5 * e
    k = (cz / H > 15) & (cz / H < 120) & (e <= 0.2) & np.isfinite(vp)
    ar = (lean_at(base, u[k] * (cz[k] / H)[:, None]) * u[k]).sum(1); vp, sv = vp[k], sv[k]; w = 1 / sv ** 2
    print(f'CF4 groups {k.sum()}: plain correlation {np.corrcoef(ar, vp)[0, 1]:.3f}; weighted share with the sign of '
          f'the lean {np.sum(w * (np.sign(ar) == np.sign(vp))) / w.sum():.3f}')
    b = np.linalg.lstsq(np.stack([ar, np.ones_like(ar)], 1) * np.sqrt(w)[:, None], vp * np.sqrt(w), rcond=None)[0]
    res = vp - b[0] * ar - b[1]
    print(f'speed per lean {b[0] * 3.0857e19 / 3.156e16:.1f} Gyr at reach 0.5 Mpc; leftover chi2 per group {np.mean((res / sv) ** 2):.2f}')


if __name__ == '__main__':
    main()
