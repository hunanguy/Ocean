"""Two things behind version 3.20's change to gravity and the families (Sections 12.7 and 12.9, item 5).
A. The sign of the count of waves that versions 3.12 to 3.19.1 took gravity's strength from (3.19.1's Equation (41), after Visser 2002).
B, C. Exactly three families without that count.
Needs numpy, scipy. Run: python3 families.py (a few seconds)"""
import math
from fractions import Fraction as F
import numpy as np
from scipy.integrate import quad
from scipy.special import erfc
print("A. 3.19.1's EQUATION (41): 1/G = -(1/2 pi) str E_d^2, str = -8 + 15/2 = -1/2")
st = 12*F(-2, 3)+45*F(1, 6)
# the source's own stop: every wave's w/2 is cut to (w/2) erfc(w/K) - K exp(-w^2/K^2)/(2 sqrt pi), on a closed round Ocean of radius 1.
# The carriers' sum starts at n = 2 (no wave at n = 0), which leaves a piece in K^1; a fit without that piece gives a false sign.
cut = lambda w, K: w/2*erfc(w/K)-K*np.exp(-(w/K)**2)/(2*math.sqrt(math.pi))
assert abs(cut(3., 5.)+quad(lambda u: 2/(4*math.sqrt(math.pi))*math.exp(-9/(u*u)), 1e-9, 5.)[0]) < 1e-9
def E(K, c=12, b=45):
    n = np.arange(1, int(12*K)+1, dtype=float); h = n-.5
    return c*np.sum(2*(n*n-1)*cut(n, K))-b*np.sum(2*(h*h-.25)*cut(h, K))
def bending(c, b, Ks, pw=(4, 2, 1, 0)):
    M = np.array([[K**p/Ks[-1]**p for p in pw] for K in Ks]); x = np.linalg.lstsq(M, np.array([E(K, c, b) for K in Ks]), rcond=None)[0]
    return -x[1]/Ks[-1]**2*4/(3*math.pi)                       # 1/G in units of K^2; attracts if positive
printed = -float(st)/(2*math.pi); say = lambda g: 'attracts' if g > 0 else 'repels'
print("   str = %s; as printed: 1/G = %+.4f: %s" % (st, printed, say(printed)))
for Ks in ((6., 8., 10., 12., 15.), (20., 30., 40., 50., 60.), (60., 80., 100., 130., 160.)):
    g = bending(12, 45, Ks); print("   the waves summed with that formula's own stop, %g to %g: 1/G = %+.4f: %s" % (Ks[0], Ks[-1], g, say(g)))
for nm, c, b, want in (('a carrier', 1, 0, F(-2, 3)), ('a half-angle build', 0, 1, F(1, 6))):
    g = bending(c, b, (20., 30., 40., 50., 60.)); print("   %-19s by itself %+.5f; its weight as tabulated, over 2 pi, %+.5f" % (nm, g, float(want)/(2*math.pi)))
assert say(bending(12, 45, (60., 80., 100., 130., 160.))) != say(printed)
print("   -> size and weights as printed, the sign the other way round. How the waves stop also changes the answer, so the count alone fixes neither.")
print("B. NO FEWER THAN THREE: differences between building and reclaiming that cannot be turned away, patterns with strong books")
for N in (2, 3): print("   %d families: %d" % (N, (N-1)*(N-2)//2))
print("C. NO MORE THAN THREE, from the empty setting not being built")
v0, mZ = 246.22, 91.1876
print("   The neutrino has no partner of its own, so it can join only its own reclaiming, and that takes the joining field twice: m = k v^2/(2M).")
print("   Escaping the Z's count takes m above %.1f GeV, so M/k below %.0f GeV." % (mZ/2, v0**2/mZ))
for nm, m in (("at least one known neutrino is 0.050 eV or more (oscillations)", .050), ("none is above 0.45 eV (KATRIN 2025)", .45)):
    print("   %-62s: M/k = %.1e GeV; a hidden fourth would have to join %.0e times as strongly" % (nm, v0**2/(2*m*1e-9), mZ/2/(m*1e-9)))
print("   The strengths with which patterns read the joining field run over %.0e (top against electron)." % (172.6/0.000511))
for nm, n, s in (("LEP, as first published", 2.9840, .0082), ("corrected (Janot and Jadach 2020)", 2.9963, .0074)):
    print("   The Z counts %.4f +- %.4f light neutrinos, %s: four is %.0f standard deviations off" % (n, s, nm, (4-n)/s))
