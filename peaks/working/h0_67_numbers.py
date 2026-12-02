"""v3.16's numbers that use H0 (§6, §12.7), recomputed for the H0 the peaks' spacing asks (66.4-67.4)
against the paper's 70-73. Settled Ocean's default share 0.727-0.764 (§5.1; shape fits, independent of H0)."""
import numpy as np
c, G, Mpc = 2.99792458e8, 6.6743e-11, 3.0857e22
gd = 1.20e-10
S = 1.5*gd**2/(8*np.pi*G)
for H0s in ((70, 73), (66.4, 67.4)):
    out = []
    for H0 in H0s:
        H = H0*1e3/Mpc
        rhoc_c2 = 3*H**2*c**2/(8*np.pi*G)
        eps = [rhoc_c2*f for f in (0.727, 0.764)]
        acc = [c*H*np.sqrt(f) for f in (0.727, 0.764)]
        out.append((eps, acc, c*H/(2*np.pi)))
    eps = [e for o in out for e in o[0]]; acc = [a for o in out for a in o[1]]; cH2pi = [o[2] for o in out]
    print(f'H0 {H0s}: flow energy {min(eps):.2e}-{max(eps):.2e} J/m3; one speed x steady rate {min(acc):.2e}-{max(acc):.2e}; '
          f'limit/that {gd/max(acc):.3f}-{gd/min(acc):.3f}; lendable = 1/{min(eps)/S:.1f} to 1/{max(eps)/S:.1f} of flow energy; '
          f'c0H0/2pi {min(cH2pi):.3e}-{max(cH2pi):.3e}')
print(f'lendable Ocean S = {S:.3e} J/m3 (independent of H0)')
