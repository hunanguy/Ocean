"""
The electron's magnet, light opening into a build and a reclaiming of the electron's kind (Section 12.11).
Inside the electron's rebuild, the light at its place can open into a build and a reclaiming that do not belong together,
below twice the lowest energy, and close again, the loan covering it. Two pieces, each from the paper's two laws:
 A. light laid down once (light_once.py), with light's build carrying an extra energy s in between: a1(s);
 B. how often light is such a pair, from the electron's forward waves (build) and backward waves (reclaiming):
    summed |current|^2 = 4 s (1 + 2 m^2/s); with the pair's share of phase, Im Pi(s) = e^2 * sum * beta / (48 pi s),
    beta = sqrt(1 - 4 m^2/s).
Together, over every s from the pair's threshold up: int ds/s (1/pi) Im Pi(s) a1(s). To keep charge's books and pick out no
frame, the pair can only act as light does, with its energy added to the loan; that fixes this form.
The same piece in exact form is in light_twice.py, 8.46413e-08; the grid here comes to it within a part in ten thousand.
Needs numpy. Run: python3 light_opens_into_a_pair.py (about a minute)
"""
import numpy as np
I2=np.eye(2); Z2=np.zeros((2,2))
sx=np.array([[0,1],[1,0]],complex); sy=np.array([[0,-1j],[1j,0]]); sz=np.diag([1.,-1]).astype(complex)
g0=np.block([[I2,Z2],[Z2,-I2]]).astype(complex); gi=[np.block([[Z2,s],[-s,Z2]]) for s in (sx,sy,sz)]
beta=g0; alpha=[g0@g for g in gi]; gp=g0+gi[2]; G=[g0]+gi; metric=np.diag([1.,-1,-1,-1])
chi={+1:np.array([1,0,1,0],complex)/np.sqrt(2), -1:np.array([0,1,0,-1],complex)/np.sqrt(2)}
def u(pp,p1,p2,mass,s): return (pp*np.eye(4)+beta*mass+alpha[0]*p1+alpha[1]*p2)@chi[s]/np.sqrt(pp)
M=m=1.0; alpha_e=1/137.035999206; e=np.sqrt(4*np.pi*alpha_e)
def amps(x,k1,k2,S,lam2):
    shp=x.shape; x=x.ravel(); k1=k1.ravel(); k2=k2.ravel()
    U=u(1.0,0,0,M,S); loan=(k1*k1+k2*k2+m*m)/x+(k1*k1+k2*k2+lam2)/(1-x)-M*M; out={}
    for s in (1,-1):
        A=(x[:,None,None]*np.eye(4)+beta*m+alpha[0]*k1[:,None,None]+alpha[1]*k2[:,None,None])
        ub=((A@chi[s])/np.sqrt(x)[:,None]).conj()@g0
        for lam in (1,-1):
            e1,e2=-lam*np.array([1,1j*lam])/np.sqrt(2); em=2*(e1*(-k1)+e2*(-k2))/(1-x)
            Sl=0.5*(gp[None]*np.conj(em)[:,None,None])-gi[0][None]*np.conj(e1)-gi[1][None]*np.conj(e2)
            out[(s/2,lam)]=(e*np.einsum('ni,nij,j->n',ub,Sl,U)/np.sqrt(x*(1-x))/(-loan)).reshape(shp)
    return out
def a_first(lam2,nx=120,nr=240,nth=16,q=1e-4):
    kmax=400.0+3*np.sqrt(lam2)
    gx,wx=np.polynomial.legendre.leggauss(nx); x=0.5*(gx+1); wx=0.5*wx
    gt,wt=np.polynomial.legendre.leggauss(nr); t=0.5*(gt+1); r=kmax*t**3; wr=0.5*wt*3*kmax*t**2
    th=np.linspace(0,2*np.pi,nth,endpoint=False); wth=np.full(nth,2*np.pi/nth); total=0.0
    for xi,wxi in zip(x,wx):
        R,TH=np.meshgrid(r,th,indexing='ij'); X=np.full_like(R,xi); k1,k2=R*np.cos(TH),R*np.sin(TH); k1q=k1+(1-xi)*q
        U=amps(X,k1,k2,1,lam2); D=amps(X,k1,k2,-1,lam2); Uq=amps(X,k1q,k2,1,lam2); Dq=amps(X,k1q,k2,-1,lam2)
        val=sum(-np.conj(Uq[h])*D[h]/q+np.conj(Dq[h])*U[h]/q for h in U)*0.5
        total+=wxi*np.einsum('i,j,ij->',wr,wth,val.real*R/(16*np.pi**3))
    return 2*M*total
def slashv(p): return sum(metric[i,i]*G[i]*p[i] for i in range(4))
def solutions(p,sign):
    P=slashv(p)+sign*m*np.eye(4); cols=[P@np.eye(4)[:,j] for j in range(4) if np.linalg.norm(P@np.eye(4)[:,j])>1e-9]
    B=np.array(cols[:2]).T; ev,evec=np.linalg.eigh(B.conj().T@g0@B); B=B@evec
    return [B[:,i]*np.sqrt(2*m/abs(ev[i])) for i in range(2)]
def pair_weight(s,ntheta=3):
    E=np.sqrt(s)/2; pm=np.sqrt(E*E-m*m); tot=0
    for ct in np.linspace(-0.9,0.9,ntheta):
        st=np.sqrt(1-ct*ct); p1=np.array([E,pm*st,0,pm*ct]); p2=np.array([E,-pm*st,0,-pm*ct])
        for ub in [w.conj()@g0 for w in solutions(p1,+1)]:
            for v in solutions(p2,-1):
                for pol in range(1,4): tot+=abs(ub@G[pol]@v)**2
    return tot/ntheta
if __name__=='__main__':
    for s in (4.5,10.,100.): print("light at s = %5.1f: how often it is a pair, summed %.6f; exact 4s(1 + 2/s) = %.6f"%(s,pair_weight(s),4*s*(1+2/s)))
    gt,wt=np.polynomial.legendre.leggauss(24); t=0.5*(gt+1); wt=0.5*wt
    vals=[a_first(4.0/ti)*e*e*pair_weight(4.0/ti)*np.sqrt(1-ti)/(48*np.pi*(4.0/ti))/np.pi/ti for ti in t]
    print("light opening into a pair of the electron's kind adds %.6e"%float(np.sum(wt*np.array(vals))))
