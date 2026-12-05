"""How much extra energy, present only before the light's release and gone after, would let the
peaks' measured spacing sit at the paper's H0 70-73?  Extra energy = f times everything else
present (light + matter + departures), for a > a_start up to the release.  Uses the Ocean's
DES-Dovekie w_u = 0 history (others alike)."""
from pathlib import Path as _P
_EXP = _P(__file__).resolve().parent.parent.parent / "expansion"
import sys, json, numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
sys.path.insert(0, str(_EXP)); sys.path.insert(0, str(_EXP.parent / 'peaks'))
from model import eps_history
from expansion_rate import zstar, wg, wr, wb, c
v = json.load(open(_EXP / 'results.json'))['DES-Dovekie 2026']['shortfall_wu0']
Om, e0, a_on = v['Om'], v['settled_today'], 1/(1+v['onset_z'])
x = Om*e0/(1-Om); ag = np.linspace(1e-4, 1, 20001); eps, _ = eps_history(x, a_on, 0, ag)
def theta(h, f, a_lo):
    Or = wr/h**2; norm = (x + e0)/(1 - Or)
    def E(a, early):
        e = np.interp(a, ag, eps) if a > 1e-4 else 1.0
        base = Or/a**4 + (x/a**3 + e)/norm
        return np.sqrt(base*(1 + f) if (early and a > a_lo) else base)
    zs = zstar(wb, Om*h*h); a_s = 1/(1+zs)
    rs = quad(lambda a: c/np.sqrt(3*(1+3*wb/(4*wg)*a))/(a*a*E(a, True)*100*h), 1e-8, a_s, limit=400, points=[a_lo])[0]
    DM = quad(lambda a: c/(a*a*E(a, False)*100*h), a_s, 1, limit=400, points=[1e-3, 1e-2, 0.1])[0]
    return 100*rs/DM
for a_lo, lab in ((1e-8, 'throughout the hot early beat'), (1/30000, 'from z = 30,000'), (1/10000, 'from z = 10,000')):
    for h in (0.70, 0.73):
        try:
            f = brentq(lambda f: theta(h, f, a_lo) - 1.0411, 0, 5)
            print(f'H0 {100*h:.0f}, extra {lab}: f = {f:.2f} of everything else present')
        except ValueError:
            print(f'H0 {100*h:.0f}, extra {lab}: no solution up to f = 5')
