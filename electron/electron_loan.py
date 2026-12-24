"""
The size of one electron's loan (Section 12.11, "The loan and the dent"; Appendix D, step 6).
The electron at rest lays light down and takes it up again; the in-between needs more than the electron carries, and the loan
covers it. Light's waves stop at the dent's width in the place's own rest frame (Section 12.9, item 7).
Units: the one speed = 1, hbar = 1, the electron's lowest energy m = 1.
    loan/m = 2 e^2/(2 pi)^4 * 4 pi * int_0^stop k^2 dk * inner(k),
    inner(k) = (2/k) int_0^inf du (1 + 3u^2)/((1 + u^2)(k^2 (1 + u^2)^2 + 4u^2))      [energies taken along the imaginary direction]
Taken from other work: light's in-between is summed over all four directions, the form quantum electrodynamics uses, and not
over the paper's two sideways waves. That choice changes only the constant below, about one percent of the result. The part
that grows, (3 alpha/2 pi) ln(stop), does not depend on it.
Needs numpy, scipy. Run: python3 electron_loan.py (a few seconds; a warning at very small k can be ignored, it enters every
row alike, inside the constant)
"""
import warnings
import numpy as np
from scipy import integrate
warnings.filterwarnings('ignore')
alpha_e=1/137.035999206; e2=4*np.pi*alpha_e
def inner(k):
    f=lambda u: (1+3*u*u)/((1+u*u)*(k*k*(1+u*u)**2+4*u*u))
    edges=sorted(set([0, min(1.0, 2/k), 1.0, 10.0]))+[np.inf]
    return 2/k*sum(integrate.quad(f,a,b,limit=400,epsabs=0,epsrel=1e-12)[0] for a,b in zip(edges[:-1],edges[1:]))
def loan(Lam):
    g=lambda lk: np.exp(3*lk)*inner(np.exp(lk))
    edges=np.linspace(np.log(1e-8),np.log(Lam),60)
    return 2*e2/(2*np.pi)**4*4*np.pi*sum(integrate.quad(g,a,b,limit=200,epsrel=1e-12)[0] for a,b in zip(edges[:-1],edges[1:]))
lead=lambda Lam: 3*alpha_e/(2*np.pi)*np.log(Lam)
if __name__=='__main__':
    for L in (1e4,1e8,1e12,1e16): v=loan(L); print("waves stopped at k = %.0e: loan %.6f of the electron's energy; less (3 alpha/2pi) ln k, %.8f"%(L,v,v-lead(L)))
    const=loan(1e16)-lead(1e16)
    for x,n in ((.35,'costing ten times less'),(3.5,'as the paper takes it'),(35.,'costing ten times more')):
        k=x*1.220890e28/0.51099895e6; v=lead(k)+const
        print("dent of %5.2f Planck energies (%s), k = %.2e: loan %.4f of its energy, %.1f keV"%(x,n,k,v,v*510.99895))
