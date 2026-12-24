"""
The electron's magnet, light laid down once (Section 12.11), from the paper's two laws.
1. The electron's forward waves solve the half-angle-wave law, two hands joined by the lowest energy (Section 12.9, item 5).
2. Light's two waves are sideways to their travel (item 2), its books kept with no extra direction.
3. The electron's build lays light down and light's own build makes it. The change goes at the strength of charge times the
   electron's current against light's wave, shared over the two builds' shares of the advance x and 1 - x, and divided by
   the loan the in-between needs: loan = (k^2 + m^2)/x + (k^2 + lam^2)/(1 - x) - m^2.
Builds are compared along a front advancing at the one speed; no reclaiming meets a build not its own.
Units: the one speed = 1, hbar = 1, m = 1. Strength of charge from rubidium's recoil, 1/137.035999206.
The sums stop light's waves at a chosen k; what is left out falls as 1/k^2, so the settled value is read off from three stops.
Needs numpy. Run: python3 light_once.py (under a minute)
"""
import numpy as np
I2=np.eye(2); Z2=np.zeros((2,2))
sx=np.array([[0,1],[1,0]],complex); sy=np.array([[0,-1j],[1j,0]]); sz=np.diag([1.,-1]).astype(complex)
g0=np.block([[I2,Z2],[Z2,-I2]]).astype(complex); gi=[np.block([[Z2,s],[-s,Z2]]) for s in (sx,sy,sz)]
beta=g0; alpha=[g0@g for g in gi]; gp=g0+gi[2]; gm=g0-gi[2]
chi={+1:np.array([1,0,1,0],complex)/np.sqrt(2), -1:np.array([0,1,0,-1],complex)/np.sqrt(2)}
def u(pp,p1,p2,mass,s): return (pp*np.eye(4)+beta*mass+alpha[0]*p1+alpha[1]*p2)@chi[s]/np.sqrt(pp)
def slash(vp,vm,v1,v2): return 0.5*(gp*vm+gm*vp)-gi[0]*v1-gi[1]*v2
M=m=1.0; laml=1e-6; alpha_e=1/137.035999206; e=np.sqrt(4*np.pi*alpha_e)
def amps(x,k1,k2,S):
    shp=x.shape; x=x.ravel(); k1=k1.ravel(); k2=k2.ravel()
    U=u(1.0,0,0,M,S); loan=(k1*k1+k2*k2+m*m)/x+(k1*k1+k2*k2+laml**2)/(1-x)-M*M; out={}
    for s in (1,-1):
        A=(x[:,None,None]*np.eye(4)+beta*m+alpha[0]*k1[:,None,None]+alpha[1]*k2[:,None,None])
        ub=((A@chi[s])/np.sqrt(x)[:,None]).conj()@g0
        for lam in (1,-1):
            e1,e2=-lam*np.array([1,1j*lam])/np.sqrt(2); em=2*(e1*(-k1)+e2*(-k2))/(1-x)
            Sl=0.5*(gp[None]*np.conj(em)[:,None,None])-gi[0][None]*np.conj(e1)-gi[1][None]*np.conj(e2)
            out[(s/2,lam)]=(e*np.einsum('ni,nij,j->n',ub,Sl,U)/np.sqrt(x*(1-x))/(-loan)).reshape(shp)
    return out
def F2(nx=160,nr=320,nth=16,kmax=400.0,q=1e-4):
    gx,wx=np.polynomial.legendre.leggauss(nx); x=0.5*(gx+1); wx=0.5*wx
    gt,wt=np.polynomial.legendre.leggauss(nr); t=0.5*(gt+1); r=kmax*t**3; wr=0.5*wt*3*kmax*t**2
    th=np.linspace(0,2*np.pi,nth,endpoint=False); wth=np.full(nth,2*np.pi/nth); total=0.0
    for xi,wxi in zip(x,wx):
        R,TH=np.meshgrid(r,th,indexing='ij'); X=np.full_like(R,xi); k1,k2=R*np.cos(TH),R*np.sin(TH); k1q=k1+(1-xi)*q
        U=amps(X,k1,k2,1); D=amps(X,k1,k2,-1); Uq=amps(X,k1q,k2,1); Dq=amps(X,k1q,k2,-1)
        val=sum(-np.conj(Uq[h])*D[h]/q+np.conj(Dq[h])*U[h]/q for h in U)*0.5
        total+=wxi*np.einsum('i,j,ij->',wr,wth,val.real*R/(16*np.pi**3))
    return 2*M*total
if __name__=='__main__':
    rng=np.random.default_rng(3); worst=0
    for _ in range(20):
        pp,p1,p2=rng.uniform(.2,3),*rng.normal(size=2); pm=(p1*p1+p2*p2+1)/pp
        for s in (1,-1): worst=max(worst,np.abs((slash(pp,pm,p1,p2)-np.eye(4))@u(pp,p1,p2,1.0,s)).max())
    print("the electron's waves solve the half-angle-wave law to %.0e"%worst)
    form=alpha_e/(2*np.pi); left=[]
    for k in (50.,100.,200.,400.):
        a=F2(kmax=k); left.append((1-a/form)*k*k); print("light's waves stopped at k = %3.0f electron energies: excess %.10e, short of alpha/2pi by %.2e of it"%(k,a,1-a/form))
    print("the shortfall times k^2 is %s: it falls as 1/k^2, and the sum settles at alpha/2pi = %.10e"%(', '.join('%.3f'%v for v in left),form))
    print("g/2 with light laid down once: %.9f"%(1+form))
    k=3.5*1.220890e28/0.51099895e6
    print("at the dent's width, k = %.2e, the stop would change the magnet by %.0e"%(k,left[2]*form/k/k))
