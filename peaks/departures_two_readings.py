"""How much departure the Ocean carries, read two ways, and whether the two agree.

1. The expansion's reading. The shortfall fit of expansion/fit.py (DESI DR2 with each supernova sample,
   each thinning rule) has two free numbers: how much is gathered (x, against the settled Ocean's default)
   and when the shortfall begins. Here x is stepped across a range; at each step the onset is refitted
   (the same grid fit.py uses), and the gathered share it gives is turned into an amount of departures
   through the peaks' measured spacing (expansion_rate.py: h solved so that 100 theta* = 1.0411;
   omega_d = Omega_g h^2 - omega_b). This gives chi2 against omega_d: the expansion's reading with its
   own uncertainty, which expansion/results.json does not store.
2. The heights' reading. peaks/spectrum/spectrum.py --heights, run with CAMB on Keith's machine, 30 Nov
   2026 16:11: chi2 of Planck 2018 TT,TE,EE (l >= 30) against omega_d, ordinary matter at the light
   elements' 0.0224, the spacing at 1.0411, A_s and n_s refitted at each point. The seven points are
   below as measured; a parabola through them gives 0.1201 +- 0.0011.

Both hold ordinary matter at omega_b = 0.0224 (light elements alone). The two readings are added
(each from its own minimum), giving the amount both together want, what each pays for it, and the
size of the disagreement in standard deviations.

Needs the supernova data in expansion/data/ (see expansion/README.md). Without them it runs on DESI
alone, as a test only.  Usage: python departures_two_readings.py      (a few minutes)"""
import sys, json
from pathlib import Path
import numpy as np
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
EXP = HERE.parent / 'expansion'
for p in (str(EXP), str(HERE)):
    if p not in sys.path: sys.path.insert(0, p)
from model import model_E, chi2_of
from supernovae import Sample, DIRS
import expansion_rate as ER

WB = 0.0224
# the heights' reading, as run (spectrum.py --quick --heights, CAMB, Keith's machine, 30 Nov 2026 16:11)
HEIGHTS = [(0.1133, 620.34), (0.1148, 605.12), (0.1163, 593.81), (0.1178, 586.35),
           (0.1193, 582.69), (0.1208, 582.65), (0.1223, 586.21)]

def heights_parabola():
    w, c = np.array(HEIGHTS).T; c2, c1, c0 = np.polyfit(w, c, 2)
    return c2, c1, c0

def heights_chi2(wd):
    c2, c1, c0 = heights_parabola(); return c2*wd*wd + c1*wd + c0 - (c0 - c1*c1/(4*c2))

def omega_d_from(x, a_on, w_u):
    """Gathered share from the fit, settled Ocean today from the same history; h from the spacing."""
    z, E, Om, ex = model_E((x, a_on), 'ocean', w_u)
    e0 = ex['eps'][0]
    h = brentq(lambda h: ER.theta(h, Om, e0, a_on, w_u)[0] - ER.THETA_MEASURED, 0.55, 0.85)
    return Om*h*h - WB, Om, 100*h

def profile(sample, w_u, xs, zmax):
    tot = (lambda z, E: chi2_of(z, E)[0]) if sample is None else (lambda z, E: chi2_of(z, E)[0] + sample.chi2(z, E))
    rows = []
    for x in xs:
        best = None
        for zon in np.arange(0.01, zmax + 1e-9, 0.01):
            c = tot(*model_E((x, 1/(1 + zon)), 'ocean', w_u)[:2])
            if best is None or c < best[0]: best = (c, zon)
        wd, Om, H0 = omega_d_from(x, 1/(1 + best[1]), w_u)
        rows.append(dict(x=float(x), chi2=float(best[0]), onset_z=float(best[1]), Omega_g=float(Om), H0=H0, omega_d=float(wd)))
    m = min(r['chi2'] for r in rows)
    for r in rows: r['dchi2'] = r['chi2'] - m
    return rows

def read(rows):
    """Parabola through the points within dchi2 < 6 of the minimum: best omega_d and its 1-sigma."""
    pts = [(r['omega_d'], r['dchi2']) for r in rows if r['dchi2'] < 6]
    w, c = np.array(pts).T; c2, c1, c0 = np.polyfit(w, c, 2)
    wbest = -c1/(2*c2); return wbest, 1/np.sqrt(c2), (c2, c1, c0 - c1*c1/(4*c2))

def main():
    samples = []
    for name in DIRS:
        try: samples.append((name, Sample(name)))
        except OSError as e: print(f'{name}: data not found; skipped')
    if not samples:
        print('No supernova data: DESI alone, as a test only.'); samples = [('DESI DR2 alone', None)]
    R = json.load(open(EXP / 'results.json'))
    hw = -heights_parabola()[1]/(2*heights_parabola()[0]); hs = 1/np.sqrt(heights_parabola()[0])
    print(f"heights' reading: omega_d {hw:.4f} +- {hs:.4f} ({hw/WB:.3f} +- {hs/WB:.3f} x matter)")
    out = dict(heights=dict(points=HEIGHTS, omega_d=hw, sigma=hs), fits=[])
    for name, S in samples:
        for w_u in (0, 1):
            f = R[name][f'shortfall_wu{w_u}']
            x0 = f['Om']*f['settled_today']/(1 - f['Om'])
            xs = x0*np.linspace(0.85, 1.15, 13)
            rows = profile(S, w_u, xs, 0.70 if S is not None else 1.20)
            ew, es, (c2, c1, _) = read(rows)
            grid = np.linspace(min(ew - 4*es, hw - 4*hs), max(ew + 4*es, hw + 4*hs), 4001)
            tot = c2*(grid - ew)**2 + heights_chi2(grid)
            j = np.argmin(tot); wj = grid[j]
            row = dict(sample=name, w_u=w_u, expansion_omega_d=ew, expansion_sigma=es, joint_omega_d=wj,
                       joint_departures_over_matter=wj/WB, expansion_pays=float(c2*(wj - ew)**2),
                       heights_pay=float(heights_chi2(wj)), tension_sigma=float(np.sqrt(tot[j])),
                       gap_over_combined_sigma=float((hw - ew)/np.hypot(es, hs)), profile=rows)
            out['fits'].append(row)
            print(f"{name:18s} w_u={w_u}: expansion reads omega_d {ew:.4f} +- {es:.4f} ({ew/WB:.3f} +- {es/WB:.3f} x matter); "
                  f"together {wj:.4f} ({wj/WB:.3f} x matter), the expansion paying chi2 {row['expansion_pays']:.2f} and the heights "
                  f"{row['heights_pay']:.2f}; the two readings differ by {row['gap_over_combined_sigma']:.1f} sigma")
    json.dump(out, open(HERE / 'departures_two_readings.json', 'w'), indent=1, default=float)
    print('wrote departures_two_readings.json')

if __name__ == '__main__':
    main()
