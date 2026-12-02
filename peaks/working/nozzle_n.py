"""Which steepness n of the hand-off (power ~ flow^n, flow = expansion rate; the surplus over the
new settled Ocean's need built as departures everywhere alike) gives the measured amount, and
when are they made?  Integrated in ln a for accuracy; first builds at 1 MeV or 1 GeV."""
import numpy as np
from scipy.optimize import brentq
h = 0.67; Or = 4.15e-5/h**2; Ob = 0.0224/h**2; Od = 0.117/h**2; Om = Ob + Od; OL = 1 - Om - Or
P0 = 3*0.69; a_rec, a_bbn, a_eq = 1/1091, 3.6e-9, 1/3400
def made(n, a0, a1):
    x = np.linspace(np.log(a0), np.log(a1), 200001); a = np.exp(x)
    E = np.sqrt(Or/a**4 + Om/a**3 + OL)
    g = P0*(E**n - E)*a**3/E                  # per comoving volume per unit ln a
    return np.trapezoid(g, x)
for T0 in (1.0, 1000.0):
    a0 = 2.35e-10/T0
    n = brentq(lambda n: made(n, a0, a_rec) - Od, 2.0, 3.0)
    tot = made(n, a0, a_rec); bb = made(n, a0, a_bbn); eq = made(n, a0, a_eq)
    print(f'first builds {T0:g} MeV: n = {n:.3f}; made before light elements {bb/tot:.2f}, before '
          f'matter-light equality {eq/tot:.2f}; departures/light at the light elements {bb/a_bbn**3/(Or/a_bbn**4):.1e}')
