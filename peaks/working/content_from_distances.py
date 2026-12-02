"""How much the departures carry, read from the Ocean's own expansion fit (v3.16 §5.1,
expansion/results.json) and the light elements (eta, Fields et al. 2020, ref [104] of v3.16)."""
from pathlib import Path as _P
_EXP = _P(__file__).resolve().parent.parent.parent / "expansion"
import json
r = json.load(open(_EXP / 'results.json'))
eta10, deta = 6.148, 0.191                  # light elements alone
wb, dwb = eta10/273.9, deta/273.9           # omega_b = Omega_b h^2  (T_CMB 2.7255 K)
print(f'omega_b from light elements: {wb:.4f} +- {dwb:.4f}')
Oms = [v['Om'] for s, d in r.items() if s != 'DESI DR2 alone'
       for k, v in d.items() if k.startswith('shortfall')]
print('Ocean fits with supernovae, gathered share today:', [round(x, 3) for x in Oms])
for h in (0.70, 0.73):
    Ob = wb/h**2
    lo, hi = min(Oms) - Ob, max(Oms) - Ob
    print(f'h={h}: Omega_b={Ob:.4f}  departures {lo:.3f}-{hi:.3f}  ratio {lo/Ob:.2f}-{hi/Ob:.2f}'
          f'  omega_d {lo*h*h:.3f}-{hi*h*h:.3f}  omega_gathered {min(Oms)*h*h:.3f}-{max(Oms)*h*h:.3f}')
