"""Keith 11:15: flow increased through a fixed width (the dent) -> pressure on the dynamo rises ->
more power to the plexus. Test: dynamo power per volume P = P0 (H/H0)^n, P0 = today's minimum output
3 H0 eps_f (v3.16 §14). n = 1 is the minimum; a nozzle of fixed width passes power ~ flow^3 (n = 3).
Extra beyond the minimum goes to departures; integrate per unit of expanding volume to the light's
release and compare with the ~0.27 of critical needed. Also departures/light at the light elements (a~3e-9)."""
import numpy as np
from scipy.integrate import quad
h = 0.70; Or = 4.15e-5/h**2; Ob = 0.0224/h**2; Od = 0.27; Om = Ob + Od; OL = 1 - Om - Or
E = lambda a: np.sqrt(Or/a**4 + Om/a**3 + OL)
P0 = 3*0.69                                   # in units of rho_crit * H0
a_rec, a_bbn = 1/1091, 3.6e-9                 # light set free; light elements (~0.06 MeV)
kT_to_a = lambda T_MeV: 2.35e-10/T_MeV
for n in (1, 2, 2.5, 3):
    for T0 in (1.0, 1000.0):                   # first builds at 1 MeV or 1 GeV
        a0 = kT_to_a(T0)
        f = lambda a: P0*(E(a)**n - E(a))*a**3/(a*E(a))   # extra power, per comoving volume, dt = da/(a E)
        tot = quad(f, a0, a_rec, limit=500, points=[a_bbn])[0]
        by_bbn = quad(f, a0, a_bbn, limit=500)[0] if a_bbn > a0 else 0.0
        dep_light_bbn = by_bbn/a_bbn**3/(Or/a_bbn**4)
        print(f'n={n}, first builds {T0:g} MeV: departures by release = {tot/Od:.1e} x needed; '
              f'departures/light at the light elements = {dep_light_bbn:.1e}')
