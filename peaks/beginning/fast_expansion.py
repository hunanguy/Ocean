"""The new beat: the fast expansion that follows the first builds, its end, and the slope of the density differences (Ocean v3.17, Section 5.3).

The build holds the Ocean's amount at the top of its potential, lambda v^4/4 = eps_c per volume, and that energy
counts in the share of the Ocean's capacity (Equation 39). Near the limit the expansion answers to the room left
under the grip, x = 1 - share:  H^2 = x (1 - x)  (units: eps_c = 1, the limit's rate H_c = 1).
Holding keeps x fixed; the flow pressing on the dent, as a pressure, adds P = Gamma H^2 beyond holding, so
dx/dN = -Gamma H  (N counts the Ocean's growth in factors of e).  The room's square root then falls in a straight line,
the share reaches one after a finite growth, and the slope of the density differences is n_s - 1 = d ln H^2 / dN.

Parts:
  1. the fast expansion ends by itself, and n_s = 1 - 2/(factors of e still to go);
  2. how many factors of e before the light the measured reference size (0.05 per Mpc) was one dent wide;
  3. the release: the amount returns from the top to v, and its energy is built into light at one rebuild per
     rhythm; the factors of e that pass while it does;
  4. the slope and its change with size, against measurement;
  5. the settled amount fixed by holding the limit at the top: v^2 = 3/(2 pi G);
  6. the push's strength the measured size needs (not derived).
Run: python fast_expansion.py      (numpy, scipy)
"""
import math
import numpy as np
from scipy.integrate import solve_ivp

# ----------------------------------------------------------------- 1. the fast expansion and its end
Gamma = 3e-8                                         # the press's strength, against the limit's rate H_c
ev = lambda N, y: y[0] - 1e-30
ev.terminal = True
sol = solve_ivp(lambda N, y: [-Gamma * math.sqrt(max(y[0] * (1 - y[0]), 0.0))], (0, 1e5), [1e-10],
                events=ev, rtol=1e-12, atol=1e-40, dense_output=True, max_step=0.5)
Nend = sol.t[-1]
print(f"1. from room 1e-10 the share reaches one after {Nend:.0f} factors of e")
for left in (40, 55, 63, 70):
    N, h = Nend - left, 1e-3
    lnH2 = lambda n: math.log(sol.sol(n)[0] * (1 - sol.sol(n)[0]))
    ns = 1 + (lnH2(N + h) - lnH2(N - h)) / (2 * h)
    print(f"   {left} factors of e before the end: slope {ns:.5f}; 1 - 2/{left} = {1 - 2 / left:.5f}")

# ----------------------------------------------------------------- 2. the reference size, laid down one dent wide
EP = 1.220890e28                    # Planck energy, eV
Ed = 3.5 * EP                       # the dent (Section 12.7)
hbar_c = 1.97326980e-7              # eV m
xi = hbar_c / Ed                    # the dent's width, m
eps_c = 3 * Ed**2 * EP**2 / (8 * math.pi)            # eV^4 (hbar = c = 1, G = 1/EP^2): Equation (39)
g, g0 = 106.75, 3.909               # kinds of wave counted in the light near the limit; today (entropy)
T_end = (eps_c * 30 / (math.pi**2 * g))**0.25         # light holding the limit's energy, eV
T0 = 2.7255 * 8.617333e-5           # the light today, eV
Mpc = 3.08567758e22
k = 0.05 / Mpc
a_end = (T0 / T_end) * (g0 / g)**(1 / 3)               # heat kept since
N0 = math.log(a_end / (k * xi))
print(f"2. eps_c = {eps_c / EP**4:.3f} Planck densities; light at the end {T_end:.3e} eV; "
      f"reference size one dent wide {N0:.2f} factors of e before the light")

# ----------------------------------------------------------------- 3. the release of the amount
# y = rho/v; V = (1 - y^2)^2 in units of the limit (lambda v^4/4 = eps_c); the amount rings at the dent's rate.
# Its energy is built into light at rate G (one rebuild per rhythm, h/E: G = 1/2pi of the limit's rate).
# Grip-corrected expansion: dH/dt = -1.5 (eps + p)(1 - 2 eps), with H^2 = eps(1 - eps).
def release(G, y0=1e-6, T=6000):
    def r(t, s):
        N, y, yd, l, H = s
        K, V = 4 * yd * yd, (1 - y * y)**2
        eps = K + V + l
        return [H, yd, -(3 * H + G) * yd + y * (1 - y * y) / 2, -4 * H * l + 2 * G * K,
                -1.5 * (2 * K + 4 / 3 * l) * (1 - 2 * eps)]
    e0 = (1 - y0 * y0)**2
    def gone(t, s): return (4 * s[2]**2 + (1 - s[1]**2)**2) - 1e-10 * max(s[3], 1e-300)
    gone.terminal = True
    s = solve_ivp(r, (0, T), [0, y0, 0, 0, math.sqrt(e0 * (1 - e0))], method='DOP853',
                  rtol=1e-11, atol=1e-16, events=[gone])
    N, y, yd, l, H = s.y[:, -1]
    eps = 4 * yd * yd + (1 - y * y)**2 + l
    return -(N + 0.25 * math.log(eps))               # shift of N*, against light holding the limit at once

G_rb = 1 / (2 * math.pi)
for G in (0.02, G_rb, 1.0, 3.0):
    d = release(G)
    print(f"3. light built at {G:.3f} of the limit's rate: N* shifts {d:+.2f} -> {N0 + d:.2f}, slope {1 - 2 / (N0 + d):.4f}")
Nstar = N0 + release(G_rb)

# ----------------------------------------------------------------- 4. the slope against measurement
ns = 1 - 2 / Nstar
run = -2 / Nstar**2
print(f"4. N* = {Nstar:.1f}: slope {ns:.4f}, change with size {run:.1e} per factor of e")
print(f"   Planck 2018 (TT,TE,EE+lowE+lensing): 0.9649 +- 0.0042 -> {(ns - 0.9649) / 0.0042:+.2f} sigma; "
      f"running -0.0045 +- 0.0067 -> {(run + 0.0045) / 0.0067:+.2f} sigma")
want = [0.9685, 0.9687, 0.9696, 0.9700, 0.9701, 0.9702]   # peaks/spectrum with the Ocean's own inputs (C27), +- 0.0030
print(f"   against the spectrum read with Section 5.1's inputs ({min(want)}-{max(want)} +- 0.0030): "
      f"{min(abs(ns - w) for w in want) / 0.003:.2f} to {max(abs(ns - w) for w in want) / 0.003:.2f} sigma")

# ----------------------------------------------------------------- 5. the settled amount
# lambda v^4 / 4 = eps_c = 3 lambda v^2 / (8 pi G)  (dent^2 = lambda v^2)  ->  v^2 = 3 / (2 pi G)
v = math.sqrt(3 / (2 * math.pi)) * EP
print(f"5. v = sqrt(3/2pi) Planck energies = {v / EP:.3f} E_P = {v:.2e} eV")

# ----------------------------------------------------------------- 6. the push's strength the size needs
As = 2.1e-9
tau_Hc = 2 * math.pi * Ed / T_end                    # one turn at the light's rhythm, in units of 1/H_c
sqrtx = math.sqrt(As) / tau_Hc
print(f"6. size {As:.1e} needs sqrt(room) = {sqrtx:.2e} at N*, so Gamma = 2 sqrt(room)/N* = {2 * sqrtx / Nstar:.1e}")
