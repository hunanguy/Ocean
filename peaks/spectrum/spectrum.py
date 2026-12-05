"""The background's full spectrum with the Ocean's own content: the peaks' heights.

Runs with either standard spectrum code: CAMB (pip install camb; works on Windows) or CLASS
(Linux, Mac). Needs planck-lite-py; see README.md beside this file. Not yet run with either.

What goes in, all measured:
  light            T = 2.7255 K (FIRAS); three kinds of neutrino, massless, N_eff = 3.044
  helium           Y_p = 0.245 (measured in metal-poor regions; Aver et al. 2021: 0.2453 +- 0.0034)
  ordinary matter  omega_b = 0.0224 from the light elements alone (Fields et al. 2020)
  departures       pressureless, no scattering, falling freely, following the same density
                   differences (Eq. 39; v3.16 conditions 3 and 4); omega_d = Omega_g h^2 - omega_b
                   with the gathered share Omega_g from each shortfall fit (expansion/results.json)
  the spacing      100 theta* = 1.0411 +- 0.0003 (Planck 2018 VI)
  reionization     tau = 0.0506 +- 0.0086 from large-scale polarization alone (Planck 2018 VI, lowE);
                   held at 0.0506, since the high-l likelihood below does not constrain it
Left free, since the Ocean does not yet derive them: the size and tilt of the density differences
(A_s, n_s). They are fitted to the measured spectrum.

Two steps for each of the six shortfall fits:
  A. The Ocean's expansion rate today and its departures. The code gives z* and the sound distance r_s
     for omega_b and omega_d; the distance the light has travelled since, D_M, comes from the Ocean's
     own expansion history (expansion/model.py). Solve h so that 100 r_s/D_M = 1.0411.
  B. The spectrum, with omega_b and omega_d from A. Late on, the settled Ocean at its default
     (fixed energy per volume, w = -1) is the code's cosmological constant; that holds exactly before the
     shortfall's onset (z 0.10-0.23). The shortfall changes only D_M, so the code's h is set to put its own
     100 theta* at 1.0411 and the peaks fall where the Ocean puts them; this h is a numerical device,
     not reported. Left out: the late-time ISW effect at l < 30, the one place the shortfall would show.
     Then A_s (analytically, per n_s) and n_s are fitted to Planck 2018 TT,TE,EE at l >= 30 (plik_lite,
     binned, with its covariance, via planck-lite-py).
A reference run with the standard account's own best fit (Planck 2018 VI, TT,TE,EE+lowE+lensing)
checks the pipeline: it should give that fit's chi2. It is a check of the code, not a target.

Writes spectrum_results.json and spectrum.png beside this file.
Usage:  python spectrum.py [--quick] [--heights] [--code camb|class] [--planck-lite DIR]
        --heights: also read how much departure the peaks' heights alone want.
        --quick: one shortfall fit (DES-Dovekie 2026, w_u = 0) instead of six."""
import sys, json, argparse, math
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, minimize_scalar

HERE = Path(__file__).resolve().parent
EXP = HERE.parent.parent / 'expansion'
sys.path.insert(0, str(EXP))
from model import eps_history

C_KMS = 299792.458
TCMB, N_EFF, YHE = 2.7255, 3.044, 0.245
WB = 0.0224
THETA = 1.0411
TAU = 0.0506
AS0 = 2.1e-9
LMAX = 2508
WG = 2.4728e-5
WR = WG*(1 + 7/8*(4/11)**(4/3)*N_EFF)          # light + neutrinos

class ClassCode:
    """CLASS (Linux, Mac; on Windows only under WSL)."""
    name = 'CLASS'
    def __init__(self):
        from classy import Class
        self.Class = Class
    def _run(self, wb, wd, h, spectra, n_s=0.965):
        p = {'omega_b': wb, 'omega_cdm': wd, 'h': h, 'T_cmb': TCMB, 'N_ur': N_EFF, 'N_ncdm': 0, 'YHe': YHE}
        if spectra:
            p.update({'output': 'tCl,pCl,lCl', 'lensing': 'yes', 'l_max_scalars': LMAX + 500,
                      'tau_reio': TAU, 'A_s': AS0, 'n_s': n_s})
        M = self.Class(); M.set(p); M.compute(); return M
    def release(self, wb, wd, h):
        """z*, r_s(z*) in Mpc, 100 theta*"""
        M = self._run(wb, wd, h, False)
        d = M.get_current_derived_parameters(['z_star', 'rs_star', '100*theta_star']); M.struct_cleanup()
        return d['z_star'], d['rs_star'], d['100*theta_star']
    def spectra(self, wb, wd, h, n_s):
        M = self._run(wb, wd, h, True, n_s)
        cl = M.lensed_cl(LMAX); M.struct_cleanup(); ell = cl['ell']; f = ell*(ell + 1)/(2*np.pi)*(TCMB*1e6)**2
        return {k: f*cl[k] for k in ('tt', 'te', 'ee')}, ell

class CambCode:
    """CAMB (Windows, Linux, Mac: pip install camb)."""
    name = 'CAMB'
    def __init__(self):
        import camb
        self.camb = camb
    def _pars(self, wb, wd, h, n_s=0.965):
        P = self.camb.CAMBparams()
        P.set_cosmology(H0=100*h, ombh2=wb, omch2=wd, mnu=0.0, num_massive_neutrinos=0, nnu=N_EFF,
                        YHe=YHE, TCMB=TCMB, tau=TAU, omk=0.0)
        P.InitPower.set_params(As=AS0, ns=n_s)
        return P
    def release(self, wb, wd, h):
        R = self.camb.get_background(self._pars(wb, wd, h))
        d = R.get_derived_params()
        return d['zstar'], d['rstar'], d['thetastar']
    def spectra(self, wb, wd, h, n_s):
        P = self._pars(wb, wd, h, n_s); P.set_for_lmax(LMAX + 500, lens_potential_accuracy=1)
        R = self.camb.get_results(P)
        D = R.get_cmb_power_spectra(P, CMB_unit='muK', raw_cl=False)['total']   # columns TT, EE, BB, TE; from l = 0
        ell = np.arange(D.shape[0])[:LMAX + 1].astype(float)
        return {'tt': D[:LMAX + 1, 0], 'ee': D[:LMAX + 1, 1], 'te': D[:LMAX + 1, 3]}, ell

def pick_code(name):
    if name == 'class': return ClassCode()
    if name == 'camb': return CambCode()
    for k in (CambCode, ClassCode):
        try: return k()
        except ImportError: pass
    sys.exit('Neither CAMB nor CLASS is installed: pip install camb')

CODE = None

def dm_ocean(h, Om, eps0, a_on, w_u, zs):
    """Comoving distance to z* through the Ocean's own expansion history (Mpc)."""
    x = Om*eps0/(1 - Om)
    ag = np.linspace(1e-4, 1, 20001); eps, _ = eps_history(x, a_on, w_u, ag)
    Or = WR/h**2; norm = (x + eps0)/(1 - Or)
    E = lambda a: math.sqrt(Or/a**4 + (x/a**3 + (np.interp(a, ag, eps) if a > 1e-4 else 1.0))/norm)
    return quad(lambda a: C_KMS/(a*a*E(a)*100*h), 1/(1 + zs), 1, limit=400, points=[1e-3, 1e-2, 0.1])[0]

def step_a(fit):
    Om, e0, a_on, w_u = fit['Om'], fit['settled_today'], 1/(1 + fit['onset_z']), fit['w_u']
    def f(h):
        wd = Om*h*h - WB
        zs, rs, _ = CODE.release(WB, wd, h)
        return 100*rs/dm_ocean(h, Om, e0, a_on, w_u, zs) - THETA, zs, rs
    h = brentq(lambda h: f(h)[0], 0.60, 0.75, xtol=1e-5)
    _, zs, rs = f(h)
    return dict(H0=100*h, omega_d=Om*h*h - WB, departures_over_matter=(Om*h*h - WB)/WB, z_star=zs, r_s=rs)

class Like:
    def __init__(self, data_dir):
        root = str(Path(data_dir).resolve().parent)          # the cloned planck-lite-py folder holds planck_lite_py.py and data/
        if root not in sys.path: sys.path.insert(0, root)
        from planck_lite_py import PlanckLitePy
        self.L = PlanckLitePy(data_directory=data_dir, year=2018, spectra='TTTEEE', use_low_ell_bins=False)
    def chi2(self, D): return -2*self.L.loglike(D['tt'][2:], D['te'][2:], D['ee'][2:], 2)   # from l = 2: l(l+1) is 0 below

def spectrum_at(wb, wd, n_s, like, theta=THETA):
    """Shoot the code's own h onto theta, compute lensed D_l at A_s0, fit the amplitude by a 1D scan
    (D_l scale with A_s apart from lensing's small share)."""
    hC = brentq(lambda h: CODE.release(wb, wd, h)[2] - theta, 0.55, 0.85, xtol=1e-6)
    D, ell = CODE.spectra(wb, wd, hC, n_s)
    r = minimize_scalar(lambda s_: like.chi2({k: s_*v for k, v in D.items()}), bounds=(0.8, 1.2), method='bounded')
    return r.fun, r.x*AS0, {k: r.x*v for k, v in D.items()}, ell

def best(wb, wd, like):
    cache = {}
    def g(ns):
        cache[ns] = spectrum_at(wb, wd, ns, like); return cache[ns][0]
    r = minimize_scalar(g, bounds=(0.94, 0.99), method='bounded', options=dict(xatol=5e-4))
    chi2, As, D, ell = cache[r.x] if r.x in cache else spectrum_at(wb, wd, r.x, like)
    return dict(chi2=chi2, A_s=As, n_s=r.x), D, ell

def peaks(ell, y, lo=100, hi=1400):
    """TT peaks and troughs: positions and heights (muK^2), from the model curve."""
    m = (ell >= lo) & (ell <= hi); e, v = ell[m], y[m]
    i = [k for k in range(1, len(v) - 1) if v[k] > v[k-1] and v[k] >= v[k+1]]
    j = [k for k in range(1, len(v) - 1) if v[k] < v[k-1] and v[k] <= v[k+1]]
    return [(int(e[k]), float(v[k])) for k in i], [(int(e[k]), float(v[k])) for k in j]

def heights_reading(like, wd0):
    """How much departure the peaks' heights alone want, ordinary matter held at the light elements' 0.0224
    and the spacing at 1.0411: chi2 on a grid of omega_d (A_s, n_s refitted at each), parabola through it."""
    grid = wd0 + np.array([-0.004, -0.0025, -0.001, 0.0005, 0.002, 0.0035, 0.005])
    chi = []
    for wd in grid:
        r, _, _ = best(WB, wd, like); chi.append(r['chi2'])
        print(f"  departures {wd/WB:.3f} x matter (omega_d {wd:.4f}): chi2 {r['chi2']:.2f}, n_s {r['n_s']:.4f}")
    c2, c1, c0 = np.polyfit(grid, chi, 2); wbest = -c1/(2*c2); sig = 1/np.sqrt(c2)
    return dict(grid=grid.tolist(), chi2=chi, omega_d_best=wbest, omega_d_sigma=sig,
                departures_over_matter_best=wbest/WB, departures_over_matter_sigma=sig/WB, chi2_min=c0 - c1*c1/(4*c2))

def ratios(pk):
    r = lambda i: pk[i][1]/pk[0][1] if len(pk) > i else None
    return dict(peak2_over_peak1=r(1), peak3_over_peak1=r(2))

def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--quick', action='store_true')
    ap.add_argument('--planck-lite', default=str(HERE / 'planck-lite-py' / 'data'))
    ap.add_argument('--code', choices=['camb', 'class'], default=None, help='default: CAMB if installed, else CLASS')
    ap.add_argument('--heights', action='store_true', help="also read how much departure the peaks' heights alone want (about 10 min)")
    a = ap.parse_args()
    global CODE; CODE = pick_code(a.code); print('spectrum code:', CODE.name)
    like = Like(a.planck_lite)
    R = json.load(open(EXP / 'results.json'))
    fits = [dict(sample=s, w_u=int(k[-1]), **v) for s, d in R.items() if s != 'DESI DR2 alone'
            for k, v in d.items() if k.startswith('shortfall')]
    if a.quick: fits = [f for f in fits if f['sample'] == 'DES-Dovekie 2026' and f['w_u'] == 0]
    out = dict(code=CODE.name, inputs=dict(T_cmb=TCMB, N_eff=N_EFF, YHe=YHE, omega_b=WB, theta_star=THETA, tau=TAU), rows=[])
    # pipeline check: the standard account's own best fit (Planck 2018 VI, TT,TE,EE+lowE+lensing, Table 2)
    ref_wb, ref_wc = 0.02237, 0.1200
    rf, Dref, ell = best(ref_wb, ref_wc, like)
    out['reference'] = dict(omega_b=ref_wb, omega_cdm=ref_wc, **rf, note='pipeline check, not a target')
    print(f"reference (standard account's best fit): chi2 {rf['chi2']:.1f}, n_s {rf['n_s']:.4f}, A_s {rf['A_s']:.3e}")
    curves = {'reference': Dref}
    for f in fits:
        A = step_a(f)
        B, D, ell = best(WB, A['omega_d'], like)
        pk, tr = peaks(ell, D['tt'])
        row = dict(sample=f['sample'], w_u=f['w_u'], **A, **B, tt_peaks=pk[:3], tt_troughs=tr[:2], **ratios(pk))
        out['rows'].append(row); curves[f"{f['sample']} w_u={f['w_u']}"] = D
        print(f"{f['sample']:18s} w_u={f['w_u']}: H0 {A['H0']:.2f}, departures {A['departures_over_matter']:.3f} x matter "
              f"(omega_d {A['omega_d']:.4f}), z* {A['z_star']:.1f}, r_s {A['r_s']:.2f} Mpc; spectrum chi2 {B['chi2']:.1f} "
              f"(reference {rf['chi2']:.1f}), n_s {B['n_s']:.4f}; TT peaks " + ", ".join(f"l={l} {v:.0f}" for l, v in pk[:3]))
    if a.heights:
        print("the peaks' heights alone (ordinary matter at the light elements' value):")
        H = heights_reading(like, out['rows'][0]['omega_d']); out['heights_reading'] = H
        ocean = [r['departures_over_matter'] for r in out['rows']]
        print(f"heights want departures {H['departures_over_matter_best']:.3f} +- {H['departures_over_matter_sigma']:.3f} x matter "
              f"(omega_d {H['omega_d_best']:.4f} +- {H['omega_d_sigma']:.4f}); the expansion gives {min(ocean):.3f}-{max(ocean):.3f}, "
              f"{(H['departures_over_matter_best'] - np.mean(ocean))/H['departures_over_matter_sigma']:+.1f} sigma")
    pk, _ = peaks(ell, Dref['tt']); out['reference'].update(tt_peaks=pk[:3], **ratios(pk))
    json.dump(out, open(HERE / 'spectrum_results.json', 'w'), indent=1, default=float)
    try:
        import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
        fig, ax = plt.subplots(3, 1, figsize=(8, 10), sharex=True)
        for name, D in curves.items():
            for i, k in enumerate(('tt', 'te', 'ee')):
                ax[i].plot(ell[2:], D[k][2:], lw=1.4 if name == 'reference' else 0.8, ls='--' if name == 'reference' else '-', label=name if i == 0 else None)
        for i, k in enumerate(('TT', 'TE', 'EE')):
            p = HERE / f'COM_PowerSpect_CMB-{k}-binned_R3.0{1 if k == "TT" else 2}.txt'
            if p.exists():
                d = np.loadtxt(p); ax[i].errorbar(d[:, 0], d[:, 1], yerr=[d[:, 2], d[:, 3]], fmt='.', ms=2, color='k', lw=0.5)
            ax[i].set_ylabel(f'D_l {k} (muK^2)')
        ax[0].legend(fontsize=7); ax[2].set_xlabel('l'); fig.tight_layout(); fig.savefig(HERE / 'spectrum.png', dpi=130)
    except Exception as e:
        print('plot skipped:', e)
    print('wrote spectrum_results.json')

if __name__ == '__main__':
    main()
