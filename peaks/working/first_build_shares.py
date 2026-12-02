"""At the first builds: the settled Ocean's share against the light the pairs make, and
against the departures (v3.16 numbers: flow's energy 6.0-6.9e-10 J/m^3, Eq. 39 keeps it
fixed per volume; departures 3.3-3.7 eV and matter 0.575 eV per quantum of light)."""
import numpy as np
a_rad = 7.5657e-16          # J m^-3 K^-4
n_coef = 2.0287e7           # quanta of light per m^3 per K^3
eV = 1.602177e-19
for eps in (6.0e-10, 6.9e-10):
    print(f'flow energy {eps:.1e}: equals the light at T = {(eps/a_rad)**0.25:.1f} K')
for T, label in ((1e4, '1e4 K (~1 eV)'), (1.2e10, '1.2e10 K (~1 MeV)'), (1.2e13, '1.2e13 K (~1 GeV)')):
    light = a_rad*T**4; n = n_coef*T**3
    settled = 6.5e-10
    dep = 3.5*eV*n; mat = 0.575*eV*n
    print(f'T {label}: settled/light {settled/light:.1e}; departures/light {dep/light:.1e}; '
          f'departures/settled {dep/settled:.1e}; matter/settled {mat/settled:.1e}')
