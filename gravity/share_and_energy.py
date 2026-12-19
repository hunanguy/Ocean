"""Why is the share of the Ocean's capacity in proportion to the energy built, and why does the pace divide in squares? (Section 12.7)
From the paper's own rules: outside a mass the share falls as one over the distance (Section 11.7, rules a and b, which say nothing of the
energy), and an even ball falling together is the same at every place in it.
Needs numpy, mpmath. Run: python3 share_and_energy.py (a few seconds)"""
import numpy as np
import mpmath as mp
G, c = 6.67430e-11, 299792458.
print("1. THE SHARE IS A FETCHING TIME OVER A CROSSING TIME. Fetching at the one rate c^5/2G = %.3g J/s; crossing at the one speed." % (c**5/(2*G)))
for n, M, r in (("the Earth, at its surface", 5.972e24, 6.371e6), ("the Earth, at the Moon", 5.972e24, 3.844e8),
                ("the Sun, at the Earth", 1.989e30, 1.496e11), ("Sagittarius A*, at its edge", 4.3e6*1.989e30, 2*G*4.3e6*1.989e30/c**2)):
    tf, tx = M*c*c/(c**5/(2*G)), r/c
    print("   %-28s fetch %.3g s, cross %.3g s, share %.3g" % (n, tf, tx, tf/tx))
print("2. MUST IT BE IN PROPORTION? An even ball falling in from rest far away, in 400 shells; the lean at each is k/(2 r^2), k = (energy within)^p.")
for p in (.8, .95, 1., 1.05, 1.2):
    r = np.linspace(.2, 1., 400); E = r**3
    x = (r**1.5-1.5*.3*E**(p/2))**(2/3)                        # r'' = -k/(2 r^2) from rest far away: r^(3/2) = r0^(3/2) - (3/2) sqrt(k) t; t = 0.3
    d = np.diff(E)/np.diff(x**3); d = d/d[-1]
    print("   p = %.2f: energy per volume, shell by shell, between %.3f and %.3f of the edge's%s" % (p, d.min(), d.max(), "   <- the ball stays even" if d.max()-d.min() < 1e-9 else ""))
print("3. IS THE TIME SIMPLY SUBTRACTED, OR DOES THE PACE DIVIDE IN SQUARES? Mercury's extra turning, seconds of arc a century (measured 42.98)")
mp.mp.dps = 40
m = mp.mpf(G)*mp.mpf('1.98841e30')/mp.mpf(c)**2; a = mp.mpf('5.7909e10'); e = mp.mpf('.20563'); r1, r2 = a*(1-e), a*(1+e)
def peri(f):                                                   # clocks run at sqrt(f); rulers those of the falling Ocean, as they are far from any mass
    L2 = (f(r1)-f(r2))/(f(r2)/r2**2-f(r1)/r1**2); E2 = f(r1)*(1+L2/r1**2)
    u1, u2 = 1/r2, 1/r1; mid, h = (u1+u2)/2, (u2-u1)/2; s = mp.mpf(10)**-12
    g = lambda t: (lambda u: h*mp.cos(t)*mp.sqrt(L2)/mp.sqrt(E2-f(1/u)*(1+L2*u*u)))(mid+h*mp.sin(t))
    phi = 2*mp.quad(g, [-mp.pi/2+s, -1, 0, 1, mp.pi/2-s])+4*s
    return float((phi-2*mp.pi)*mp.mpf('36525')/mp.mpf('87.9691')*180*3600/mp.pi)
print("   in squares, clock = sqrt(1 - share): %.2f" % peri(lambda r: 1-2*m/r))
print("   subtracted, clock = 1 - share/2    : %.2f" % peri(lambda r: (1-m/r)**2))
