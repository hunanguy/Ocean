"""What in the paper depends on the dent's size, and does anything measured read it closely? (Sections 5.3, 7.5 and 12.7)
The formulas are the paper's (Sections 5.3 and 11.9; peaks/beginning/fast_expansion.py).
Run: python3 dent_reads.py"""
import math
EP, hc, T0, Mpc = 1.220890e28, 1.97326980e-7, 2.7255*8.617333e-5, 3.08567758e22
REL = -2.01                                            # the light not made all at once (fast_expansion.py); does not use the dent
def out(x):                                            # x = cost of a dent in Planck energies
    Ed = x*EP; eps = 3*x*x/(8*math.pi); T = (eps*30/(math.pi**2*106.75))**.25*EP
    N = math.log((T0/T)*(3.909/106.75)**(1/3)*Ed/(0.05/Mpc*hc))+REL
    return eps, T, N, 1-2/N, x*x*2*math.pi/3, 1/(2*x*x)
print("  dent/E_P    limit/rho_P   light starts, eV   factors of e   slope     lambda     full dent-wide place, in dents")
for x in (.511e6/EP, .035, .35, 3.5, 35., 350.):
    e, T, N, n, l, f = out(x); print("  %8.3g   %10.3g   %12.2e   %10.1f   %7.4f   %9.3g   %9.2g%s" % (x, e, T, N, n, l, f, '   <- taken in the paper' if x == 3.5 else '   <- a dent at the electron\'s energy' if x < 1e-9 else ''))
print("The settled amount is 0.69 Planck energies at every one of these (Section 5.3), so the dent is sqrt(lambda) times that.")
print("What the measured slope allows (the extremes of the six readings, 0.9685 to 0.9702, each +-0.0030):")
for k in (1, 2):
    lo = 2/(1-(.9685-k*.003)); hi = 2/(1-(.9702+k*.003)); N = out(1.)[2]
    f = lambda Nw: math.exp(2*(Nw-N)); print("   within %d standard deviation%s: dent from %.1e to %.1e Planck energies" % (k, 's'*(k > 1), f(lo), f(hi)))
