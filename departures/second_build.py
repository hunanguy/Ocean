"""What makes the phase's departures: the loans held at the second build (v3.17, Appendix C step 7; Section 13.2).

The first build draws on the normal fluid and makes pairs; its reclaiming hands them forward; the second
build builds the settled Ocean and rebuilds the pairs. Every build of a pattern borrows from the Ocean next
to it and returns the loan as it moves on (Section 12.2); at the second build there is no settled Ocean yet
to return to, so what the builds hold on loan there stays above the settled state: a departure at every
pattern. Every later loan returns where it came from.

Loan size, by v3.16's rules: the binding energy, set by the share of capacity at the build's own place,
share = energy / (capacity x distance), capacity c^4/2G (Section 11); the loan reaches the whole energy at
the point of no return (Appendix A); the Earth's is 0.36 x share x its mass (Section 12.2). A uniform
background lends nothing. A pattern of energy E reaching hbar c/E (or a wavelength) uses share 2 (E/E_P)^2
(or that over 2 pi), so its build's loan is kappa x share x E, kappa 0.36 to 1: it grows as E^3.

Measured: departures 5.32 x ordinary matter (the measured distances and the peaks' heights together,
peaks/departures_two_readings.json), omega_d = 0.1192 -> 3.06 eV per quantum of today's light. Patterns present
at the second build, if hotter than about 100 GeV with every measured kind present (28 boson and 90 fermion
states, disorder per volume kept): 1.75 per quantum of today's light. So about 1.75 eV per pattern.
One measured number, one unknown: this infers how much each pattern carried at the second build; through the
normal fluid's transition (well depth lambda v^4/4 with sqrt(lambda) v = 3.5 Planck energies) it gives lambda and v.
It becomes a test only if v is fixed independently.
Usage: python second_build.py"""
import numpy as np
EP = 1.2209e19                           # GeV
RHO_CRIT_H2 = 1.05375e-5*1e9             # eV per cm^3
N_GAMMA = 410.7                          # quanta of light per cm^3 today
OMEGA_D = 0.1192
G_HOT, G_NOW = 106.75, 3.909
G_N_HOT = 28 + 0.75*90

def run():
    per_quantum = OMEGA_D*RHO_CRIT_H2/N_GAMMA                       # eV
    patterns_per_quantum = (G_N_HOT/2)*(G_NOW/G_HOT)
    need = per_quantum/patterns_per_quantum*1e-9                    # GeV per pattern
    rows = []
    for kappa in (0.36, 1.0):
        for f in (1.0, 2*np.pi):
            E = (need*EP**2*f/(2*kappa))**(1/3)                     # GeV each pattern carried
            T = E/3.7                                               # light's temperature then
            rho = np.pi**2/30*G_HOT*(T/EP)**4                       # Planck energy densities
            lam = 3.5**4/(4*rho); v = 3.5/np.sqrt(lam)*EP
            rows.append(dict(kappa=kappa, reach=f, E=E, T=T, share=2*(E/EP)**2/f, lam=lam, v=v))
    return dict(per_quantum_eV=per_quantum, patterns_per_quantum=patterns_per_quantum, per_pattern_eV=need*1e9, rows=rows)

if __name__ == '__main__':
    r = run()
    print(f"departures today: {r['per_quantum_eV']:.2f} eV per quantum of light; {r['patterns_per_quantum']:.2f} patterns per quantum "
          f"at the second build; {r['per_pattern_eV']:.2f} eV per pattern")
    for x in r['rows']:
        print(f"kappa {x['kappa']:.2f}, reach {'hbar c/E' if x['reach'] == 1 else 'a wavelength'}: each pattern carried {x['E']:.1e} GeV "
              f"(share {x['share']:.0e}); light at {x['T']:.1e} GeV; lambda {x['lam']:.0e}; v {x['v']:.1f} GeV")
