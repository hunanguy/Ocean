"""Would the settled Ocean's shortfall (onset 1.3-2.9 Gyr ago at 67) make the nearby measurement of H0
read high? Nearby measurements fit supernovae at 0.023 < z < 0.15 with a fixed shape
(q0 = -0.55, j0 = 1). Fit that shape to the Ocean's own distances and compare H0."""
from pathlib import Path as _P
_EXP = _P(__file__).resolve().parent.parent.parent / "expansion"
import sys, json, numpy as np
sys.path.insert(0, str(_EXP)); sys.path.insert(0, str(_EXP.parent / 'peaks'))
from model import model_E
from scipy.integrate import cumulative_trapezoid
R = json.load(open(_EXP / 'results.json'))
zz = np.linspace(0.023, 0.15, 60)
def cosmo(z, q0=-0.55, j0=1.0):
    return z*(1 + 0.5*(1-q0)*z - (1/6)*(1 - q0 - 3*q0**2 + j0)*z**2)
for s, d in R.items():
    if s == 'DESI DR2 alone': continue
    for k, v in d.items():
        if not k.startswith('shortfall'): continue
        Om, e0 = v['Om'], v['settled_today']; x = Om*e0/(1-Om)
        z, E, _, _ = model_E((x, 1/(1+v['onset_z'])), 'ocean', int(k[-1]))
        DM = np.concatenate([[0], cumulative_trapezoid(1/E, z)])
        dl = (1+zz)*np.interp(zz, z, DM)          # in units of c/H0_true
        ratio = np.mean(cosmo(zz)/dl)              # H0_fit/H0_true (equal weights in z)
        print(f'{s:18s} {k}: nearby H0 reads {100*(ratio-1):+.1f}% against the true value')
