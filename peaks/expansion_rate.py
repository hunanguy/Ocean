"""The expansion rate today from the Ocean's own content (v3.17, Section 5.1, "The expansion rate today").

Two routes, each for the six shortfall fits of expansion/results.json (three supernova samples,
two thinning rules):

1. The peaks' spacing.  theta* = r_s / D_M, where r_s is the distance sound travels in the light
   and the first matter before the light is set free (sound speed c/sqrt(3(1+R)), R = 3 rho_b/(4 rho_light)),
   and D_M the distance the light has travelled since, through the Ocean's own expansion history
   (expansion/model.py, eps_history; settled Ocean at its default before the onset).  Solved for the
   expansion rate that gives the measured 100 theta* = 1.0411 (Planck 2018 VI).
2. DESI's distances.  DESI DR2 measures distances in units of the sound distance at the drag epoch,
   r_d.  With r_d = 1.0184 r_s(z*) (the ratio of the two sound distances from full recombination
   physics, Planck 2018 VI Table 2, 147.09/144.43), the Ocean's own r_s turns DESI's scale into the
   expansion rate, solved self-consistently.

Content, all measured, none fitted here:
  light at 2.7255 K (omega_gamma = 2.4728e-5) with three kinds of neutrino (omega_r = 4.15e-5);
  ordinary matter omega_b = 0.0224 from the light elements alone (eta = 6.148e-10, Fields et al. 2020);
  gathered share Omega_m and settled Ocean today from the shortfall fits; departures = gathered
  minus ordinary matter.
Release redshift z* from the hydrogen-recombination fit of Hu & Sugiyama (1996).

Writes results.json beside this file; checks/check_ocean_math.py recomputes it live.
Usage: python3 expansion_rate.py"""
import sys, json
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
EXP = HERE.parent / 'expansion'
if str(EXP) not in sys.path: sys.path.insert(0, str(EXP))
from model import eps_history, model_E, chi2_of

c = 299792.458                        # km/s
wg, wr, wb = 2.4728e-5, 4.15e-5, 0.0224
THETA_MEASURED = 1.0411               # 100 theta*, Planck 2018 VI
RD_OVER_RS = 147.09/144.43            # Planck 2018 VI Table 2

def zstar(wb, wm):
    """Release redshift, Hu & Sugiyama (1996)."""
    g1 = 0.0783*wb**-0.238/(1 + 39.5*wb**0.763); g2 = 0.560/(1 + 21.1*wb**1.81)
    return 1048*(1 + 0.00124*wb**-0.738)*(1 + g1*wm**g2)

def theta(h, Om, eps0, a_on, w_u):
    """100 theta*, z*, r_s, D_M (Mpc) for expansion rate 100h and one shortfall fit."""
    x = Om*eps0/(1 - Om)                       # gathered / settled default
    ag = np.linspace(1e-4, 1, 20001)
    eps, _ = eps_history(x, a_on, w_u, ag)
    Or = wr/h**2
    norm = (x + eps0)/(1 - Or)                 # flat today, light included
    def E(a):
        e = np.interp(a, ag, eps) if a > 1e-4 else 1.0
        return np.sqrt(Or/a**4 + (x/a**3 + e)/norm)
    zs = zstar(wb, Om*h*h); a_s = 1/(1 + zs)
    Rb = lambda a: 3*wb/(4*wg)*a
    rs = quad(lambda a: c/np.sqrt(3*(1 + Rb(a)))/(a*a*E(a)*100*h), 1e-8, a_s, limit=400)[0]
    DM = quad(lambda a: c/(a*a*E(a)*100*h), a_s, 1, limit=400, points=[1e-3, 1e-2, 0.1])[0]
    return 100*rs/DM, zs, rs, DM

def rs_star(h, Om):
    """Sound distance to release (Mpc); the settled Ocean is negligible before it."""
    wm = Om*h*h; a_s = 1/(1 + zstar(wb, wm))
    return quad(lambda a: c/np.sqrt(3*(1 + 3*wb/(4*wg)*a))/(100*np.sqrt(wr + wm*a)), 1e-8, a_s)[0]

def fits(R):
    for s, d in R.items():
        if s == 'DESI DR2 alone': continue
        for k, v in d.items():
            if k.startswith('shortfall'): yield s, int(k[-1]), v

def run():
    R = json.load(open(EXP / 'results.json'))
    rows = []
    for s, w_u, v in fits(R):
        Om, e0, a_on = v['Om'], v['settled_today'], 1/(1 + v['onset_z'])
        h1 = brentq(lambda h: theta(h, Om, e0, a_on, w_u)[0] - THETA_MEASURED, 0.55, 0.85)
        _, zs, rs, DM = theta(h1, Om, e0, a_on, w_u)
        x = Om*e0/(1 - Om)
        z, E, _, _ = model_E((x, a_on), 'ocean', w_u)
        S = chi2_of(z, E)[1]                  # DESI's scale, c/(H0 r_d)
        h2 = brentq(lambda h: c/(100*h*RD_OVER_RS*rs_star(h, Om)) - S, 0.5, 0.9)
        rows.append(dict(sample=s, w_u=w_u, H0_spacing=100*h1, H0_desi=100*h2,
                         departures_over_matter=(Om*h1*h1 - wb)/wb, omega_d=Om*h1*h1 - wb,
                         z_star=zs, r_s=rs, r_d=RD_OVER_RS*rs_star(h2, Om),
                         theta_at_70=theta(0.70, Om, e0, a_on, w_u)[0], theta_at_73=theta(0.73, Om, e0, a_on, w_u)[0]))
    return dict(planck_check_rs=rs_star(0.674, 0.315), rows=rows)

if __name__ == '__main__':
    out = run()
    print(f"check: r_s(z*) at h 0.674, Omega_m 0.315 = {out['planck_check_rs']:.1f} Mpc (Planck 2018: 144.4)")
    for r in out['rows']:
        print(f"{r['sample']:18s} w_u={r['w_u']}: spacing gives {r['H0_spacing']:.1f}, DESI gives {r['H0_desi']:.1f}; "
              f"departures {r['departures_over_matter']:.2f} x matter (omega_d {r['omega_d']:.3f}); "
              f"z* {r['z_star']:.0f}, r_s {r['r_s']:.1f}, r_d {r['r_d']:.1f} Mpc; 100 theta* at 70: {r['theta_at_70']:.4f}, at 73: {r['theta_at_73']:.4f}")
    json.dump(out, open(HERE / 'results.json', 'w'), indent=1, default=float)
    print('wrote results.json')
