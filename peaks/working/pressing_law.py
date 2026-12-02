"""One hand-off law in terms of what presses on the dent (the contents' energy per volume, which
Eq. 38 counts at the dent's width): drive per volume = K * rho_c * (rho/rho_c)^p, with K the
§5.1 rate fitted today (gathered drives its own energy every 1.2-3.1 Gyr) and rho the energy per
volume of everything held (light, matter, departures). Today rho ~ rho_c x gathered share, so the
gentle end is close to the §5.1 linear form. Find p giving the measured departures by release,
and when they are made. Not derived: a target for the dent law."""
import numpy as np
from scipy.optimize import brentq
h = 0.67; Or = 4.15e-5/h**2; Ob = 0.0224/h**2; Od = 0.117/h**2; Om = Ob + Od; OL = 1 - Om - Or
H0_inv_gyr = 977.8/(100*h); a_rec, a_bbn, a_eq = 1/1091, 3.6e-9, 1/3400
def made(p, K, a0, a1):
    x = np.linspace(np.log(a0), np.log(a1), 200001); a = np.exp(x)
    E = np.sqrt(Or/a**4 + Om/a**3 + OL)
    rho = Or/a**4 + Om/a**3                    # held, in units of rho_c today
    g = K*rho**p*a**3/E                        # per comoving volume per ln a (units rho_c)
    return np.trapezoid(g, x)
for T in (1.2, 3.1):
    K = H0_inv_gyr/T
    for T0 in (1.0, 1000.0):
        a0 = 2.35e-10/T0
        p = brentq(lambda p: made(p, K, a0, a_rec) - Od, 1.0, 1.6)
        tot = made(p, K, a0, a_rec); bb = made(p, K, a0, a_bbn); eq = made(p, K, a0, a_eq)
        print(f'drive every {T} Gyr, first builds {T0:g} MeV: p = {p:.3f}; before light elements {bb/tot:.2f}, '
              f'before equality {eq/tot:.2f}; departures/light at light elements {bb/a_bbn**3/(Or/a_bbn**4):.1e}')
