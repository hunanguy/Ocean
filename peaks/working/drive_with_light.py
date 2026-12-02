"""If the drive against the dent grows in proportion to all gathered energy, light included,
at the late-time rate v3.16 measures (gathered drives its own energy every 1.2-3.1 Gyr):
energy driven per unit of expanding volume by the light's release, against the departures needed.
Radiation-dominated early expansion; light + neutrinos Omega_r h^2 = 4.15e-5."""
import numpy as np
from scipy.integrate import quad
for h in (0.70, 0.73):
    Or = 4.15e-5/h**2; Od = 0.27; Ob = 0.0224/h**2; Om = Od + Ob; OL = 1 - Om - Or
    H0_inv_gyr = 977.8/(100*h)
    E = lambda a: np.sqrt(Or/a**4 + Om/a**3 + OL)
    a_rec = 1/1091
    for T in (1.2, 3.1):
        K = H0_inv_gyr/T                         # drive rate in units of H0
        # driven energy per comoving volume (units of critical): int K*(Or/a^4+Ob/a^3)*a^3 dt, dt = da/(a E) /H0
        val = quad(lambda a: K*(Or/a + Ob)/(a*E(a)), 1e-9, a_rec)[0]
        print(f'h={h} T_drive={T} Gyr: driven/needed = {val/Od:.1e}')
