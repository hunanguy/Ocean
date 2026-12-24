"""
The small numbers of Section 12.11 ("What else the Ocean has") and Appendix D: how often one electron is rebuilt, by whose
clock, and how little anything else in the framework reaches its magnet.
Constants: CODATA 2018. Needs nothing beyond Python. Run: python3 one_electron_numbers.py (at once)
"""
import math
G,c,h,hbar,me,al=6.67430e-11,299792458.,6.62607015e-34,1.054571817e-34,9.1093837015e-31,1/137.035999206
share=lambda M,r: 2*G*M/(c*c*r)
print("HOW OFTEN IT IS REBUILT: once per rhythm, %.4g times a second on a clock beside it"%(me*c*c/h))
s=share(5.9722e24,6.371e6); print("  the Earth's share at its surface %.3g; a far clock counts fewer by %.2g"%(s,1-math.sqrt(1-s)))
s=share(1.98841e30,6.957e8); print("  at the Sun's surface, fewer by %.2g"%(1-math.sqrt(1-s)))
v=29.78e3; print("  a clock it passes, going round the Sun with the Earth, fewer by %.2g"%(1-math.sqrt(1-(v/c)**2)))
s=share(1.4*1.98841e30,12e3); print("  at a neutron star of 1.4 suns and 12 km, %.0f percent fewer"%(100*(1-math.sqrt(1-s))))
print("  passing at 0.99 of the one speed, %.0f percent fewer"%(100*(1-math.sqrt(1-.99**2))))
xi=hbar/(me*c); print("  its own share at %.0f fm: %.1e"%(xi*1e15,share(me,xi)))
k=3.5*1.220890e28/0.51099895e6; first=al/(2*math.pi)
print("WHAT ELSE REACHES ITS MAGNET (measured to 1.3e-13)")
print("  the stop at the dent's width: what is left out falls as 0.18/k^2 (light_once.py), k = %.2e: %.0e"%(k,.18*first/k**2))
print("    stopped smoothly instead, a third of (alpha/pi)/k^2: %.1e"%(al/math.pi/3/k**2))
print("  gravity's own share, of the order of G m^2/(hbar c) over 2 pi: %.0e"%(G*me*me/(hbar*c)/(2*math.pi)))
print("  the amount's ripple at the dent, taken at charge's full strength, of the order of (alpha/pi)(m/dent)^2: %.0e"%(al/math.pi/k**2))
print("  a build against its own reclaiming: below 1e-45 each rebuild (Section 12.3, step 4)")
print("  the Earth's load slows its circling and the turning of its magnet alike, so their ratio does not change")
