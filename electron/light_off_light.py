"""
Light off light (Section 12.11), from the paper's two laws, set beside ATLAS and CMS.
1. Two lights in, two out, through a build and a reclaiming of a charged kind that open and close again (Section 12.9, items 2, 3
   and 5; Section 12.11). The traces and the sums over the in-between are done here in exact fractions, in 4 - 2e directions, e -> 0.
2. The same in closed form (the standard one, for one charged half-angle kind), used for speed after part 1 gives the same numbers.
3. Every charged kind of the three families: the electron's three and the six quarks (three colors each). The weak carriers are left
   out: a pair of them needs twice 80 GeV, and nearly all the light measured here is far below that.
4. The light carried by two passing lead nuclei at 5.02 TeV per pair, from their measured charge shape (radius 6.624 fm, skin
   0.549 fm) and the chance that the nuclei do not strike each other (67.6 mb per pair of nucleons).
5. The cuts of ATLAS 2019, ATLAS 2021 and CMS 2025. The same light is also tried on making electron pairs, which CMS measured.
Writes light_off_light.json, which the math check reads. Needs numpy, scipy, python-flint. Run: python3 light_off_light.py
(about two minutes)
"""
import itertools, json
import numpy as np
from flint import fmpq
from scipy.special import k0, k1
from scipy.interpolate import RectBivariateSpline

def padd(a,b,c=1):
    for m,v in b.items():
        w=a.get(m,0)+c*v
        if w==0: a.pop(m,None)
        else: a[m]=w
    return a
def pmul(a,b):
    r={}
    for m,v in a.items():
        for n,w in b.items():
            t=tuple(x+y for x,y in zip(m,n)); s=r.get(t,0)+v*w
            if s==0: r.pop(t,None)
            else: r[t]=s
    return r
Z=(0,0,0,0,0)                 # exponents of D1..D4 and of k.n
def mon(i): x=[0]*5; x[i]=1; return tuple(x)
class Box:
    """one order of the four lights round the loop: lights a,b,c,e with momenta pa,pb,pc,pe; S=(pa+pb)^2, T=(pb+pc)^2"""
    def __init__(s,S,T,m2,d):
        s.S,s.T,s.m2,s.d=S,T,m2,d; U=-S-T; h=fmpq(1,2); s.rules=None
        # vectors: 0=k 1=pa 2=pb 3=pc 4=n ; pe=-(pa+pb+pc)
        g={(1,2):S*h,(2,3):T*h,(1,3):U*h}
        c=lambda v:{Z:v} if v!=0 else {}
        B={}
        for i in range(5):
            for j in range(i,5): B[(i,j)]={}
        for k,v in g.items(): B[k]=c(v)
        B[(4,4)]=c(fmpq(-1)); B[(0,4)]={mon(4):fmpq(1)}
        B[(0,0)]={mon(0):fmpq(1),Z:m2}
        B[(0,1)]={mon(1):h,mon(0):-h}
        B[(0,2)]={mon(2):h,mon(1):-h,Z:-S*h}
        B[(0,3)]={mon(3):h,mon(2):-h,Z:S*h}
        s.B=B; s.P={'a':(0,1,0,0,0),'b':(0,0,1,0,0),'c':(0,0,0,1,0),'e':(0,-1,-1,-1,0)}
        # sideways direction in the plane for each light: E_i = p_j/(p_i.p_j) - p_l/(p_i.p_l), normalised later
        s.K=[(1,0,0,0,0),(1,1,0,0,0),(1,1,1,0,0),(1,1,1,1,0)]; s.memo={}
    def dot(s,x,y):
        r={}
        for i,a in enumerate(x):
            for j,b in enumerate(y):
                if a!=0 and b!=0: padd(r,s.B[(min(i,j),max(i,j))],fmpq(1)*a*b)
        return r
    def tr(s,t):
        if len(t)==0: return {Z:fmpq(4)}
        if len(t)%2: return {}
        if t in s.memo: return s.memo[t]
        r={}; sg=1
        for j in range(1,len(t)):
            q=s.dot(s.V[t[0]],s.V[t[j]])
            if q: padd(r,pmul(q,s.tr(t[1:j]+t[j+1:])),sg)
            sg=-sg
        s.memo[t]=r; return r
    def numerator(s,ea,eb,ec,ee):
        """Tr[ea S(k) ee S(k-pe) ec S(k+pa+pb) eb S(k+pa)], numerators only"""
        s.V={'ea':ea,'eb':eb,'ec':ec,'ee':ee,'k0':s.K[0],'k1':s.K[1],'k2':s.K[2],'k3':s.K[3]}; s.memo={}
        r={}
        for ch in itertools.product((0,1),repeat=4):
            n=sum(ch)
            if n%2: continue
            t=[]
            for e,k,z in zip(('ea','ee','ec','eb'),('k0','k3','k2','k1'),ch):
                t.append(e); 
                if not z: t.append(k)
            padd(r,s.tr(tuple(t)),s.m2**(n//2))
        # across-plane average: (k.n)^2 -> -kperp^2/(d-3), (k.n)^4 -> 3 kperp^4/((d-3)(d-1))
        kp=s.kperp2(); out={}
        for m,c in r.items():
            j=m[4]; base={m[:4]+(0,):c}
            if j%2: continue
            if j==0: padd(out,base)
            elif j==2: padd(out,pmul(base,kp),-1/(s.d-3))
            elif j==4: padd(out,pmul(base,pmul(kp,kp)),3/((s.d-3)*(s.d-1)))
        return out
    def kperp2(s):
        S,T=s.S,s.T; U=-S-T; h=fmpq(1,2); G=[[0,S*h,U*h],[S*h,0,T*h],[U*h,T*h,0]]
        # inverse of a symmetric matrix with zero diagonal
        a,b,c=G[0][1],G[0][2],G[1][2]; det=2*a*b*c
        I=[[-c*c,b*c,a*c],[b*c,-b*b,a*b],[a*c,a*b,-a*a]]
        r=dict(s.B[(0,0)])
        for i in range(3):
            for j in range(3): padd(r,pmul(s.B[(0,i+1)],s.B[(0,j+1)]),-I[i][j]/det)
        return r
    # exact relations between the one-loop sums
    def reduce(s,num):
        if s.rules is None: s.solve()
        eq={}
        for m,c in num.items():
            a=tuple(1-x for x in m[:4]); eq[a]=eq.get(a,0)+c
        return s.red({k:v for k,v in eq.items() if v!=0 and any(x>0 for x in k)})
    @staticmethod
    def w(a):
        P=tuple(x>0 for x in a); r=sum(x for x in a if x>0); q=-sum(x for x in a if x<0)
        return (sum(P),P,r-sum(P)+q,r-sum(P),q,a)
    def red(s,eq):
        while True:
            hit=[b for b in eq if b in s.rules]
            if not hit: return eq
            b=max(hit,key=s.w); c=eq.pop(b)
            for m,v in s.rules[b].items():
                x=eq.get(m,0)+c*v
                if x==0: eq.pop(m,None)
                else: eq[m]=x
    def solve(s,dots=1,nums=4):
        s.rules={}
        ops=[]
        for own,v in ((True,(1,0,0,0,0)),(False,(0,1,0,0,0)),(False,(0,0,1,0,0)),(False,(0,0,0,1,0))):
            ops.append((s.d if own else fmpq(0),[{k[:4]:2*c for k,c in s.dot(s.K[i],v).items()} for i in range(4)]))
        for n in range(1,5):
            for P in itertools.product((0,1),repeat=4):
                if sum(P)!=n: continue
                pos=[i for i in range(4) if P[i]]; neg=[i for i in range(4) if not P[i]]; seeds=[]
                for x in itertools.product(range(dots+1),repeat=len(pos)):
                    if sum(x)>dots: continue
                    for y in itertools.product(range(nums+1),repeat=len(neg)):
                        if sum(y)>nums: continue
                        a=[0]*4
                        for i,t in zip(pos,x): a[i]=1+t
                        for i,t in zip(neg,y): a[i]=-t
                        seeds.append(tuple(a))
                for a in sorted(seeds,key=s.w):
                    for c0,ds in ops:
                        eq={}
                        if c0!=0: eq[a]=c0
                        for i in range(4):
                            if a[i]==0: continue
                            for m,c in ds[i].items():
                                b=list(a); b[i]+=1
                                for j in range(4): b[j]-=m[j]
                                b=tuple(b)
                                if any(z>0 for z in b): eq[b]=eq.get(b,0)-a[i]*c
                        eq=s.red({k:v for k,v in eq.items() if v!=0})
                        if not eq: continue
                        b=max(eq,key=s.w); c=eq.pop(b); s.rules[b]={m:-v/c for m,v in eq.items()}

# ---- basic sums and the closed form ----
xg,wg=np.polynomial.legendre.leggauss(400)
def L(s,m2):
    s=np.asarray(s,float); 
    r=np.empty(s.shape,complex); b2=1-4*m2/s
    a=s<0; r[a]=np.log((np.sqrt(b2[a])+1)/(np.sqrt(b2[a])-1))
    c=(s>0)&(s<4*m2); q=np.sqrt(-b2[c]); r[c]=-2j*np.arctan(1/q)      # i*q root
    e=s>=4*m2; q=np.sqrt(b2[e]); r[e]=np.log((1+q)/(1-q))-1j*np.pi
    return r
def B0(s,m2): return 2-np.sqrt(1-4*m2/(s+0j))*L(s,m2)      # the 1/e piece and ln m2 cancel in the sum
def C0(s,m2): return L(s,m2)**2/(2*s)

def D0(s,t,m2):
    s=np.asarray(s,float)[...,None]; t=np.asarray(t,float)[...,None]
    # y on (0,1/2), doubled; split where s y(1-y)=m2 when that happens
    smax=np.maximum(s,t); y0=np.where(smax>4*m2, 0.5*(1-np.sqrt(np.clip(1-4*m2/np.where(smax>0,smax,1),0,1))), 0.25)
    tot=0
    for a,b in ((0*y0,y0),(y0,0*y0+0.5)):
        # squeeze points towards both ends, where the logs are steep
        z=0.5*(xg+1); w=0.5*wg; p=z**5*(126-420*z+540*z**2-315*z**3+70*z**4); dp=630*z**4*(1-z)**4
        y=a+(b-a)*p; x=y*(1-y)
        def lg(v):
            r=1-v*x/m2; return np.log(np.abs(r)+1e-300)-1j*np.pi*(r<0)
        tot=tot+np.sum(w*dp*(b-a)*(lg(s)+lg(t))/(s*t*x-m2*(s+t)),-1)
    return 2*tot

def F(s,t,u,m2):
    """closed form, one charged spin-half kind of unit charge; amplitude / alpha^2"""
    s,t,u=np.broadcast_arrays(*map(lambda v:np.atleast_1d(np.asarray(v,float)),(s,t,u)))
    D={'st':D0(s,t,m2),'su':D0(s,u,m2),'tu':D0(t,u,m2)}
    def pp(s,t,u,Dst,Dsu,Dtu):
        return (-8+8*(1+2*u/s)*B0(u,m2)+8*(1+2*t/s)*B0(t,m2)-8*((t*t+u*u)/s**2-4*m2/s)*(t*C0(t,m2)+u*C0(u,m2))
            +8*m2*(s-2*m2)*(Dst+Dsu)-4*(4*m2**2-(2*s*m2+t*u)*(t*t+u*u)/s**2+4*m2*t*u/s)*Dtu)
    A=pp(s,t,u,D['st'],D['su'],D['tu']); B=pp(t,s,u,D['st'],D['tu'],D['su']); C=pp(u,t,s,D['tu'],D['su'],D['st'])
    sd=D['st']+D['su']+D['tu']; sc=s*C0(s,m2)+t*C0(t,m2)+u*C0(u,m2)
    G=8-16*m2**2*sd
    H=G-8*m2*s*t*u*(D['st']/u**2+D['su']/t**2+D['tu']/s**2)+16*m2*(1/s+1/t+1/u)*sc
    return np.array([A,B,C,G,H])

def tot(f): return 2*((abs(f[:4])**2).sum(0)+4*abs(f[4])**2)

ep=fmpq(1,10**12)
def q2f(v): return int(v.p)/int(v.q)

def ours(s,t,m2):
    u=-s-t; dt=lambda i,j:{frozenset((1,2)):s,frozenset((3,4)):s,frozenset((2,3)):t,frozenset((1,4)):t}.get(frozenset((i,j)),u)/2
    part={1:(2,3),2:(1,4),3:(4,1),4:(3,2)}; nm=abs(q2f(s*u/(4*t)))
    combos=[''.join(c) for c in itertools.product('EN',repeat=4) if c.count('N')%2==0]; amp={c:0 for c in combos}; pole={c:fmpq(0) for c in combos}
    n=(0,0,0,0,1)
    for order,(S,T) in {(1,2,3,4):(s,t),(1,2,4,3):(s,u),(1,3,2,4):(u,t)}.items():
        bx=Box(S,T,m2,4-2*ep); nam=dict(zip(order,'abce')); SS,TT,mm=map(q2f,(S,T,m2)); f1=lambda g,x:g(np.array([x]),mm)[0]
        E={i:tuple(a/dt(i,part[i][0])-b/dt(i,part[i][1]) for a,b in zip(bx.P[nam[part[i][0]]],bx.P[nam[part[i][1]]])) for i in (1,2,3,4)}
        fin={(0,1,0,1):f1(B0,TT)-np.log(mm),(1,0,1,0):f1(B0,SS)-np.log(mm),(1,1,1,0):f1(C0,SS),(1,0,1,1):f1(C0,SS),(0,1,1,1):f1(C0,TT),(1,1,0,1):f1(C0,TT),
             (1,1,1,1):D0(np.array([SS]),np.array([TT]),mm)[0],(0,0,0,1):mm*(1-np.log(mm))}
        res={(0,1,0,1):fmpq(1),(1,0,1,0):fmpq(1),(0,0,0,1):m2}
        for c in combos:
            pol={i:(E[i] if c[i-1]=='E' else n) for i in (1,2,3,4)}
            for k,v in bx.reduce(bx.numerator(*[pol[i] for i in order])).items():
                amp[c]=amp[c]+2*q2f(v)*fin[k]; pole[c]+=2*v*res.get(k,0)
    return {c:(amp[c]+q2f(pole[c]/ep))*nm**(c.count('E')/2) for c in combos}, max(abs(q2f(v)) for v in pole.values())

al=1/137.035999206; hc=0.1973269804; Zn=82; gam=5020/2/0.9315; NB=0.3893794e6
kinds=[(0.000510999,1),(0.1056584,1),(1.77693,1)]+[(0.005,3*(2/3)**4),(0.005,3*(1/3)**4),(0.1,3*(1/3)**4),(1.27,3*(2/3)**4),(4.18,3*(1/3)**4),(172.5,3*(2/3)**4)]
mgrid=np.exp(np.linspace(np.log(4.5),np.log(100),90)); cg=np.linspace(0,0.995,60)
def ampl(sel):
    r=0; S=(mgrid**2)[:,None]*np.ones(len(cg)); T=-S*(1-cg)/2; U=-S*(1+cg)/2
    for i,(m,w) in enumerate(kinds):
        if i in sel: r=r+w*F(S,T,U,m*m)
    return al**4*tot(r)/4/(64*np.pi**2*S)*NB*2*np.pi/2     # nb, per unit cos(theta) over -1..1, two alike lights

def glauber(R0,a0,sNN=6.76):
    r=np.linspace(0,25,2000); rho=1/(1+np.exp((r-R0)/a0)); rho*=208/np.trapezoid(4*np.pi*r*r*rho,r)
    z=np.linspace(-20,20,801); bb=np.linspace(0,20,201); TA=np.array([np.trapezoid(np.interp(np.hypot(x,z),r,rho),z) for x in bb])
    x=np.linspace(-20,20,161); X,Y=np.meshgrid(x,x); B=np.linspace(0,40,161)
    TAA=np.array([np.sum(np.interp(np.hypot(X,Y),bb,TA,right=0)*np.interp(np.hypot(X-q,Y),bb,TA,right=0))*(x[1]-x[0])**2 for q in B])
    return lambda b:np.exp(-sNN*np.interp(b,B,TAA,right=0))
def flux_ff(R0=6.624,a0=0.549):
    """light of a nucleus with its measured charge shape (radius, skin); inside the nucleus too; only the no-strike chance kept"""
    keep=glauber(R0,a0); w=np.exp(np.linspace(np.log(0.05),np.log(1500),70))
    r=np.linspace(0,20,1500); rho=1/(1+np.exp((r-R0)/a0)); rho/=np.trapezoid(4*np.pi*r*r*rho,r)
    b=np.exp(np.linspace(np.log(0.02),np.log(60),260))
    # enclosed charge seen from the side (thickness integrated): exact when q b/gamma is small, as it is wherever the shape matters
    z=np.linspace(-20,20,801); T=np.array([np.trapezoid(np.interp(np.hypot(x,z),r,rho),z) for x in r]); enc=np.concatenate([[0],np.cumsum((T[1:]*r[1:]+T[:-1]*r[:-1])/2*np.diff(r))*2*np.pi]); enc/=enc[-1]
    lb,wl=np.polynomial.legendre.leggauss(140); ph=np.pi*(np.arange(48)+.5)/48; lo=np.log(0.05); out=np.zeros((70,70))
    def nodes(q): hi=np.log(8+18*gam*hc/q); u=lo+(hi-lo)*(lb+1)/2; return np.exp(u),np.exp(2*u)*wl*(hi-lo)/2
    def n(b,q): x=q*b/(gam*hc); return Zn**2*al/np.pi**2/b**2*x*x*(k1(x)**2+k0(x)**2/gam**2)*np.interp(b,r,enc,right=1)**2
    for i,q1 in enumerate(w):
        b1,w1=nodes(q1); g1=n(b1,q1)*w1
        for j,q2 in enumerate(w[:i+1]):
            b2,w2=nodes(q2); g2=n(b2,q2)*w2
            P=keep(np.sqrt(np.maximum(b1[:,None,None]**2+b2[None,:,None]**2-2*b1[:,None,None]*b2[None,:,None]*np.cos(ph),0))).mean(-1)
            out[i,j]=out[j,i]=(2*np.pi)**2*g1@P@g2
    return RectBivariateSpline(np.log(w),np.log(w),np.log(np.maximum(out,1e-300)),kx=1,ky=1)
def fid(ds,fl,ET,eta,mmin):
    Sp=RectBivariateSpline(np.log(mgrid),cg,np.log(ds),kx=3,ky=3)
    ml=np.linspace(np.log(mmin),np.log(100),160); Y=np.linspace(-eta,eta,121); c=(np.arange(400)+.5)/400*0.995; tot_=0
    dN=[]
    st=np.sqrt(1-c*c); eta1=np.arctanh(c)
    for l in ml:
        m=np.exp(l); d=np.exp(Sp(l,c)[0]); ok=(m/2*st>ET)
        f=np.exp(fl.ev(np.log(m/2)+Y,np.log(m/2)-Y))          # dL / dlnw1 dlnw2 ; dlnw1 dlnw2 = 2 dln m dY
        acc=((abs(Y[:,None]+eta1)<eta)&(abs(Y[:,None]-eta1)<eta)&ok)
        dN.append(2*np.trapezoid(f*(acc*d*2).sum(1)*0.995/400,Y))
    return np.trapezoid(dN,ml)

cuts={'ATLAS 2019':(3,2.4,6),'ATLAS 2021':(2.5,2.4,5),'CMS 2025':(2,2.2,5)}          # each light's E_T >, |eta| <, pair mass > (GeV)
meas={'ATLAS 2019':(78,(13**2+7**2+3**2)**.5),'ATLAS 2021':(120,(17**2+13**2+4**2)**.5),'CMS 2025':(107,(24**2+13**2)**.5)}
if __name__=='__main__':
    print('1. our own sums against the closed form (sum over all twists of |amplitude|^2)')
    for s,t,m2 in ((1,'-3/10','1/2'),(1,'-1/5','3/10'),(1,'-1/2','1/10'),(1,'-1/20','1/6'),(1,'-3/10','1/50')):
        s,t,m2=fmpq(s),fmpq(*map(int,t.split('/'))),fmpq(*map(int,m2.split('/')))
        a,p=ours(s,t,m2); f=F(q2f(s),q2f(t),q2f(-s-t),q2f(m2)); x=sum(abs(v)**2 for v in a.values())
        print('   s/m^2 = %6.3f  t/s = %5.2f   ours %.10g   closed form %.10g   differ by %.0e'%(1/q2f(m2),q2f(t),x,tot(f)[0],abs(x/tot(f)[0]-1)))
    w0=.01; c,w=np.polynomial.legendre.leggauss(60); s0=4*w0*w0
    sg=np.sum(w*al**4*tot(F(s0*np.ones(60),-s0*(1-c)/2,-s0*(1+c)/2,1.))/4/(64*np.pi**2*s0))*np.pi
    print('   far below the electron\'s threshold, over the exact limit 973 a^4 w^6/(10125 pi m^8): %.5f'%(sg/(973*al**4*w0**6/(10125*np.pi))))
    ds=ampl(range(9)); fx=flux_ff(); S=(mgrid**2)[:,None]*np.ones(len(cg)); ee=2*np.pi*al**2/S*(1+cg**2)/(1-cg**2)*NB
    out={}
    print('2. light off light in lead passing lead, nanobarns')
    for n,c in cuts.items():
        v=float(fid(ds,fx,*c)); m,e=meas[n]; print('   %-11s calculated %5.1f   measured %5.0f +- %2.0f   apart by %.1f of the measurement\'s errors'%(n,v,m,e,(m-v)/e)); out[n]=dict(calculated_nb=round(v,2),measured_nb=m,measured_error_nb=round(e,2))
    print('   electron pairs, CMS cuts: %.0f microbarns before any light the pair gives off'%(float(fid(ee,fx,*cuts['CMS 2025']))/1000))
    json.dump(out,open('light_off_light.json','w'),indent=1)
