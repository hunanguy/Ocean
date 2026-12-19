"""Do the paper's numbers for gravity follow from its own rules for the build (Section 12.7), with no count of waves?

Rules used, all the paper's:
 R1  energy uses a share of the Ocean's capacity, share = E/((c^4/2G) r), each part of it at its own distance, and to first order the
     shares add; the share turns travel, at (c^2/2) grad(share)                                              (Section 12.7, Equation (41))
 R2  the settled Ocean falls at sqrt(share) of the one speed                                                (Sections 8.1 and 11.9)
 R3  everything built runs at the one speed against the Ocean at its place; travel and rhythm share that speed   (Section 11.1, Figure 4)
Put in, not derived: the capacity, read from the measured G; and that the falling Ocean's own rulers are as they are far from any mass,
which the bending of light tests. The size of the dent is not used.
Needs numpy, scipy, mpmath. Run: python3 gravity_from_build.py (under a minute)"""
import math
import numpy as np
from mpmath import mp, mpf, quad, sqrt, pi
from scipy.integrate import solve_ivp
mp.dps = 40
G, c = 6.67430e-11, 299792458.
cap = c**4/(2*G)
Me, Re, Ms, Rs, Mb = 5.9722e24, 6.371e6, 1.98841e30, 6.957e8, 4.3e6*1.98841e30
share = lambda E, r: E/(cap*r)
def line(t, mine, paper): print(f"  {t:62s} {mine:>16s}   paper: {paper}")

print("1. WHICH WAY. Energy built is positive, so its share is positive and falls outward: every rebuild leans toward it. It cannot repel.")
print("2. OUTSIDE A MASS")
s = share(Me*c*c, Re)
line("Earth's surface, share", "%.2e" % s, "1.4e-9")
line("   a clock held there runs slow by", "%.1e" % (1-math.sqrt(1-s)), "7e-10")
line("   lean", "%.2f m/s^2" % (c*c/2*s/Re), "9.82 (the measured fall)")
line("   fall of the settled Ocean", "%.1f km/s" % (c*math.sqrt(s)/1e3), "11.2 km/s")
d = 3.844e8
line("Moon's distance, share", "%.2e" % share(Me*c*c, d), "2.3e-11")
line("   lean", "%.2e m/s^2" % (c*c/2*share(Me*c*c, d)/d), "2.70e-3")
line("Sun, fall of the settled Ocean at the Earth's distance", "%.0f km/s" % (c*math.sqrt(share(Ms*c*c, 1.496e11))/1e3), "42 km/s")
line("Sagittarius A*, the share reaches one at", "%.1f million km" % (Mb*c*c/cap/1e9), "2GM/c^2")

print("3. INSIDE A MASS: an even ball of the Earth's mass and size, every part of it added at its own distance, no formula for a ball used")
def summed(r, n=40000):                      # rings of every thin shell, the angle done exactly; r and the shells in units of the radius
    q = (np.arange(n)+.5)/n; rho = Me*c*c/(4/3*math.pi)
    return np.sum(rho*2*math.pi*q*q*((r+q)-np.abs(r-q))/(r*q))/n/(cap*Re)
for f in (.1, .25, .5, .75, 1.5):
    h = f*1e-3; lean = c*c/2*(summed(f+h)-summed(f-h))/(2*h*Re); want = -G*Me*min(1., f**3)/(f*Re)**2
    print("     at %.2f of the radius: share %.3e, lean %+.4f m/s^2 (the energy within alone: %+.4f)" % (f, summed(f), lean, want))
    assert abs(lean/want-1) < 1e-3
print("     What lies all round farther out adds the same share at every place within, and leans nowhere; only the energy within leans.")

print("4. SEVERAL BODIES, off one line: the shares added, against each body's turning added")
P = np.array([[0, 0, 0], [1.496e11, 0, 0], [-3e11, 7e11, 1e10]]); m = np.array([Ms, Me, 1.898e27]); x = np.array([1.2e11, 3e10, -2e10])
S = lambda y: np.sum(share(m*c*c, np.linalg.norm(P-y, axis=1)))
L = np.array([c*c/2*(S(x+1e5*e)-S(x-1e5*e))/2e5 for e in np.eye(3)])
N = sum(G*k*(p-x)/np.linalg.norm(p-x)**3 for p, k in zip(P, m))
print("    ", L, "\n    ", N); assert np.allclose(L, N, rtol=1e-5)

print("5. LIGHT AND ORBITS, from R2 and R3: energy seen from afar = fall.travel + sqrt(lowest^2 + travel^2), with the one speed = 1")
def turning(rg, r1, r2):                     # with u = 1/r the square root is of rg L^2 (u-a)(u-b)(u-u3), u3 = 1/rg - a - b
    a, b = 1/mpf(r2), 1/mpf(r1); u3 = 1/rg-a-b
    return quad(lambda t: 1/sqrt(rg*(u3-(a+b)/2-(b-a)/2*mp.sin(t))), mp.linspace(-pi/2, pi/2, 9))
rg = mpf(Ms*c*c/cap); a, e = mpf('5.790905e10'), mpf('0.205630')
adv = (2*turning(rg, a*(1-e), a*(1+e))-2*pi)*180*3600/pi*mpf(36525)/mpf('87.9691')
line("Mercury's extra turning, seconds of arc a century", "%.2f" % adv, "the measured 42.98")
def bend(r0, rg):
    b = r0/sqrt(1-rg/r0); g = lambda y: 2*y*b/r0/sqrt(1-(1-rg*(1-y*y)/r0)*b*b*(1-y*y)**2/r0**2)
    return mp.re(2*quad(g, [mpf("1e-15"), .5, 1]))-pi
line("light grazing the Sun, seconds of arc", "%.3f" % (bend(mpf(Rs), rg)*180*3600/pi), "the measured 1.75")
def rhs(t, y):                               # a second route: a wave followed step by step with the rule itself; edge width = 1
    x, z, px, pz = y; r = math.hypot(x, z); p = math.hypot(px, pz); v = r**-.5; k = x*px+z*pz
    return [-v*x/r+px/p, -v*z/r+pz/p, v*px/r-1.5*v*k*x/r**3, v*pz/r-1.5*v*k*z/r**3]
b0 = 40/math.sqrt(1-1/40)
for X in (1e4, 1e6, 1e8):
    v = X**-.5; A, B, C = 1-v*v, 2*v, b0*b0/X**2-1.
    pr = (-B-math.sqrt(B*B-4*A*C))/(2*A); pt = b0/X; th = math.asin(b0/X)
    x0, z0 = -X*math.cos(th), X*math.sin(th); er, et = (x0/X, z0/X), (z0/X, -x0/X)
    hit = lambda t, y: math.hypot(y[0], y[1])-X*1.0000001
    hit.terminal = True; hit.direction = 1
    y = solve_ivp(rhs, (0, 5*X), [x0, z0, pr*er[0]+pt*et[0], pr*er[1]+pt*et[1]], rtol=1e-12, atol=1e-12, method='DOP853', events=hit).y[:, -1]
    ang = abs(math.atan2(z0, x0)-math.atan2(y[1], y[0]))-(math.pi-2*math.asin(b0/X))
    print("     a wave followed in from %.0e edge-widths, closest at 40: bent %.5f; by the formula %.5f" % (X, ang, bend(mpf(40), mpf(1))))
u = np.linspace(.01, .999, 2000001); w = u*u*(1-u); k = w.argmax()
line("black hole: light's closed orbit; the shadow's radius, in edge radii", "%.3f; %.3f" % (1/u[k], 1/math.sqrt(w[k])), "1.5; 3 sqrt(3)/2 = %.3f" % (1.5*math.sqrt(3)))

print("6. AN OCEAN THE SAME AT EVERY PLACE: it leans nowhere; the energy within a distance, at that distance, gives the rate it flows apart")
Mpc = 3.0857e22; eps = 3*(67e3/Mpc)**2*c*c/(8*math.pi*G)
for D in (1, 1e3, 1e4):
    r = D*Mpc; H = c*math.sqrt(share(4/3*math.pi*r**3*eps, r))/r*Mpc/1e3
    print("     over %6.0f Mpc: %.2f km/s/Mpc (H^2 = (8 pi G/3c^2) eps, Section 11.9: 67.00); the flow there is %.2g of the one speed" % (D, H, H*D/(c/1e3)))

print("7. WHERE ADDING STOPS BEING EXACT: the clock at the middle of an even ball held up, General Relativity's exact answer beside the shares added")
for s in (1.39e-9, .01, .1, .3):
    print("     share %.3g at its surface: exact, slow by %.4g; added, %.4g" % (s, float(1-(3*sqrt(1-mpf(s))-1)/2), float(1-sqrt(1-mpf(1.5)*mpf(s)))))
