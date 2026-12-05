"""Eq. 39 of v3.16 on an expanding, uniform Ocean: what the law fixes about a departure.
L = v^2 mu^2 - V0 + S (mu^2 - mu0^2), mu^2 = -grad(theta).grad(theta); FRW, theta = theta(t).
"""
import sympy as sp
t = sp.symbols('t', positive=True)
v, mu0, C = sp.symbols('v mu0 C', real=True)
a = sp.Function('a')(t); S = sp.Function('S')(t)
V0 = 2*v**2*mu0**2                       # the paper's choice: one number, v^2 mu0^2
# Varying S: mu = mu0. Varying theta: d/dt[a^3 (v^2+S) mu] = 0  =>  v^2 + S = C/a^3
LX = C/a**3                              # L_{mu^2} = v^2 + S on shell
L = v**2*mu0**2 - V0                     # L on shell (S term vanishes)
eps = sp.simplify(2*mu0**2*LX - L)       # energy per volume
p = sp.simplify(L)                       # pressure
print('energy  =', sp.expand(eps))
print('pressure=', p)
H = sp.diff(a, t)/a
print('continuity check (should be 0):', sp.simplify(sp.diff(eps, t) + 3*H*(eps + p)))
