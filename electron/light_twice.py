"""
The electron's magnet, light laid down twice (Section 12.11), from the paper's two laws: the half-angle wave (Section 12.9,
item 5) and light keeping charge's books (item 2).
The electron's build lays light down, that light is made by its own build, and before it is taken up the electron's build lays
light down again. Two orders: one light inside the other, and the two crossed. The electron's own energy and strength of charge
are the measured ones, so what light does to them is taken out.
METHOD (a way of doing the sums, not a step of physics): sums in d = 4 - 2 eps directions, eps -> 0, in exact fractions, reduced
to four basic sums by exact relations; three have exact forms, the fourth is integrated. Light's in-between is summed over all
four directions and written three ways (xi = 0, 1, -3/2); the books of charge make the three agree.
RESULT: the coefficient of (alpha/pi)^2 is -0.3441663874383. The published value, for comparison, is -0.344166387438.
Needs python-flint, mpmath (pip install python-flint mpmath). Run: python3 light_twice.py (about a minute)
"""
# The electron's magnet, light laid down twice. Units on the spot: one speed = 1, hbar = 1, electron's energy m = 1.
# From the paper's two laws only: the half-angle wave (hands joined by m) and light keeping charge's books.
# S(P) = (Pslash + 1)/(P^2 - 1) holds the electron's forward waves (build) and backward waves (reclaiming);
# light's in-between is gamma_a ... gamma^a / k^2. Sums are kept finite by working in d = 4 - 2 eps directions, eps -> 0.
from flint import fmpq
from functools import lru_cache
from collections import defaultdict
VEC={'p':(1,0,0),'P1':(1,-1,0),'P2':(1,-1,-1),'P3':(1,0,-1)}   # in p, k, l
H=fmpq(1,2); E0=(0,0,0,0,0)
def e(i): t=[0]*5; t[i-1]=1; return tuple(t)
BASE={(0,0):{E0:fmpq(1)},(1,1):{e(1):fmpq(1)},(2,2):{e(2):fmpq(1)},
      (0,1):{e(1):H,e(3):-H},(0,2):{e(2):H,e(4):-H},(1,2):{e(5):H,e(3):-H,e(4):-H}}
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
@lru_cache(None)
def dot(a,b):
    r={}
    for i,x in enumerate(VEC[a]):
        for j,y in enumerate(VEC[b]):
            if x*y: padd(r,BASE[(min(i,j),max(i,j))],fmpq(x*y))
    return r
class Alg:
    def __init__(s,d): s.d=d; s.memo={}
    def tr(s,t):
        # canonical names for summed directions
        ren={}; u=[]
        for x in t:
            if isinstance(x,int): x=ren.setdefault(x,len(ren))
            u.append(x)
        t=tuple(u)
        if t in s.memo: return s.memo[t]
        r=s._tr(t); s.memo[t]=r; return r
    def _tr(s,t):
        n=len(t)
        if n==0: return {E0:fmpq(4)}
        if n%2: return {}
        # equal neighbours
        for i in range(n-1):
            if t[i]==t[i+1]:
                q=s.tr(t[:i]+t[i+2:])
                f={E0:s.d} if isinstance(t[i],int) else dot(t[i],t[i])
                return pmul(q,f)
        idx=[i for i,x in enumerate(t) if isinstance(x,int)]
        if idx:
            best=None
            for a in idx:
                for b in idx:
                    if b>a and t[a]==t[b] and (best is None or b-a<best[1]-best[0]): best=(a,b)
            a,b=best; x=t[a+1]         # g_a x R g_a = 2 R x - x g_a R g_a
            r={}
            padd(r,s.tr(t[:a]+t[a+2:b]+(x,)+t[b+1:]),2)
            padd(r,s.tr(t[:a]+(x,t[a])+t[a+2:]),-1)
            return r
        r={}; sg=1
        for j in range(1,n):
            padd(r,pmul(dot(t[0],t[j]),s.tr(t[1:j]+t[j+1:])),sg); sg=-sg
        return r
# an expression is a list of (coefficient polynomial, tokens)
MU,NU=900,901
def project(A,V,T):
    """strength of the magnet's excess from the vertex: V (no q) and T (first order in q, direction NU). V,T: lists (poly,tokens)."""
    d=A.d; r={}; n=fmpq(1)/(2*(d-1)*(d-2))
    def sub(t,a,b): return tuple(b if x==a else x for x in t)
    for c,t in V:
        x=dict(A.tr((MU,)+t))
        padd(x,A.tr(('p',)+sub(t,MU,'p')),-d)
        padd(x,A.tr(sub(t,MU,'p')),-(d-1))
        padd(r,pmul(c,x),n*(d-2)/2)
    for c,t in T:
        for a in ((),('p',)):
            for b in ((),('p',)):
                padd(r,pmul(c,A.tr(a+(NU,MU)+b+t)),-n/4); padd(r,pmul(c,A.tr(a+(MU,NU)+b+t)),n/4)
    return r

# --- the electron's line with an outside field touching it once ---------------------------------------------------
# line: list of elements, ('g',n) = light laid down or taken up (n names the light), ('S',P) = the electron in between
# DEN: which denominator belongs to each momentum
DEN={'P1':3,'P2':5,'P3':4}
def inv(P,n):  t=[0]*5; t[DEN[P]-1]=-n; return tuple(t)      # negative exponent = denominator
def line_terms(line,ins):
    """outside field put on the ins-th electron piece; returns V and T lists"""
    opts=[[({E0:fmpq(1)},(),0)]]
    seen=-1
    def S(P,side):
        one=fmpq(1)
        out=[({inv(P,1):one},(P,),0),({inv(P,1):one},(),0)]                      # S
        sg=fmpq(side,2)
        out+=[({inv(P,1):sg},(NU,),1),({inv(P,2):-2*sg},(P,'nu_'+P),1),({inv(P,2):-2*sg},('nu_'+P,),1)]   # q/2 shift, first order
        return out
    k=-1; els=[]
    for x in line:
        if x[0]=='g': els.append([({E0:fmpq(1)},(x[1],),0)])
        else:
            k+=1
            if k==ins: els+= [S(x[1],+1),[({E0:fmpq(1)},(MU,),0)],S(x[1],-1)]
            else: els.append(S(x[1],+1 if k<ins else -1))
    acc=[({E0:fmpq(1)},(),0)]
    for o in els:
        acc=[(pmul(c,c2),t+t2,n+n2) for c,t,n in acc for c2,t2,n2 in o if n+n2<=1]
    V=[(c,t) for c,t,n in acc if n==0]; T=[]; Tv=[]
    for c,t,n in acc:
        if n==1:
            v=[x for x in t if isinstance(x,str) and x.startswith('nu_')]
            if v: Tv.append((c,tuple(x for x in t if not(isinstance(x,str) and x.startswith('nu_'))),v[0][3:]))
            else: T.append((c,t))
    return V,T,Tv
def project_full(A,V,T,Tv):
    r=project(A,V,T); d=A.d; n=fmpq(1)/(2*(d-1)*(d-2))
    for c,t,P in Tv:                       # direction NU carried by a momentum: g_nu -> Pslash in the projector
        for a in ((),('p',)):
            for b in ((),('p',)):
                padd(r,pmul(c,A.tr(a+(P,MU)+b+t)),-n/4); padd(r,pmul(c,A.tr(a+(MU,P)+b+t)),n/4)
    return r
def vertex(A,line,dens):
    """sum over where the outside field touches; dens = exponents of light's denominators"""
    n=sum(1 for x in line if x[0]=='S'); r={}
    for i in range(n): padd(r,project_full(A,*line_terms(line,i)))
    return pmul({dens:fmpq(1)},r)

# --- exact relations between the sums over two lights (total-derivative relations), solved with exact fractions ----
def bil(u,v):
    r={}
    for i in range(3):
        for j in range(3):
            if u[i]*v[j]: padd(r,BASE[(min(i,j),max(i,j))],fmpq(u[i]*v[j]))
    return r
DK=[(0,2,0),(0,0,0),(-2,2,0),(0,0,0),(-2,2,2)]      # dD_i/dk in (p,k,l)
DL=[(0,0,0),(0,0,2),(0,0,0),(-2,0,2),(-2,2,2)]
def relations(d):
    rel=[]
    for D,own in ((DK,1),(DL,2)):
        for v,vec in ((0,(1,0,0)),(1,(0,1,0)),(2,(0,0,1))):
            rel.append((d if v==own else fmpq(0),[bil(D[i],vec) for i in range(5)]))
    return rel
def nonzero(a):          # a sum with no scale of its own vanishes
    P=[x>0 for x in a]; big=P[2]+P[3]+P[4]
    return big>=2 or (big==1 and P[4] and P[0] and P[1])
def weight(a):
    P=[x>0 for x in a]; n=sum(P); r=sum(x for x in a if x>0); s=-sum(x for x in a if x<0)
    return (n,tuple(P),r-n+s,r-n,s,a)
def canon(a):
    b=(a[1],a[0],a[3],a[2],a[4]); return min(a,b,key=weight)
def to_int(r):
    eq={}
    for m,c in r.items():
        a=tuple(-x for x in m)
        if nonzero(a): a=canon(a); eq[a]=eq.get(a,0)+c
    return {k:v for k,v in eq.items() if v!=0}
def equations(d,dots,nums):
    import itertools
    rel=relations(d)
    for n in range(2,6):
        for P in itertools.product((0,1),repeat=5):
            if sum(P)!=n or not nonzero(P): continue
            pos=[i for i in range(5) if P[i]]; neg=[i for i in range(5) if not P[i]]
            seeds=[]
            for x in itertools.product(range(dots+1),repeat=len(pos)):
                if sum(x)>dots: continue
                for y in itertools.product(range(nums+1),repeat=len(neg)):
                    if sum(y)>nums: continue
                    a=[0]*5
                    for i,t in zip(pos,x): a[i]=1+t
                    for i,t in zip(neg,y): a[i]=-t
                    seeds.append(tuple(a))
            seeds.sort(key=weight)
            for a in seeds:
                for c0,ds in rel:
                    eq={}
                    if c0!=0: eq[a]=c0
                    for i in range(5):
                        if a[i]==0: continue
                        for m,c in ds[i].items():
                            b=list(a); b[i]+=1
                            for j in range(5): b[j]-=m[j]
                            b=tuple(b); w=eq.get(b,0)-a[i]*c; eq[b]=w
                    e2={}
                    for b,c in eq.items():
                        if c!=0 and nonzero(b):
                            b=canon(b); w=e2.get(b,0)+c
                            if w==0: e2.pop(b,None)
                            else: e2[b]=w
                    if e2: yield e2
def solve(d,dots,nums):
    rules={}
    def reduce(eq):
        while True:
            hit=[b for b in eq if b in rules]
            if not hit: return eq
            b=max(hit,key=weight); c=eq.pop(b)
            for m,v in rules[b].items():
                w=eq.get(m,0)+c*v
                if w==0: eq.pop(m,None)
                else: eq[m]=w
    for eq in equations(d,dots,nums):
        eq=reduce(dict(eq))
        if not eq: continue
        b=max(eq,key=weight); c=eq.pop(b); rules[b]={m:-v/c for m,v in eq.items()}
    return rules,reduce

# --- the basic sums ------------------------------------------------------------------------------------------------
from mpmath import mp, mpf, gamma, rgamma, exp as mexp, sinh, cosh, pi, factorial
import itertools
def F(c): return mpf(int(c.p))/int(c.q)
def one_loop(a,b,eps):
    if b<=0: return mpf(0)
    d=4-2*eps
    return (-1)**(a+b)*gamma(a+b-d/2)*gamma(d-2*a-b)*rgamma(b)*rgamma(d-a-b)
def nodes(h,n):
    out=[]
    for j in range(-n,n+1):
        u=pi/2*sinh(j*h); x=1/(1+mexp(-2*u)); w=h*pi*cosh(j*h)*x*(1/(1+mexp(2*u)))
        if w>mpf(10)**(-mp.dps): out.append((x,w))
    return out
def three_heavy(a,eps,h=mpf(1)/16,n=80):
    """sum over two lights with the three electron pieces only, powers a, electron at rest; finite cases only"""
    d=4-2*eps; N=sum(a); X=nodes(h,n); tot=mpf(0)
    for p in set(itertools.permutations(a)):
        mult=sum(1 for q in itertools.permutations(a) if q==p)
        L,M,S=p; es=M+S-1-d/2; I=mpf(0)
        for s,ws in X:
            fs=ws*s**es
            I+=fs*sum(wt*t**(S-1)*(1+t+s*t)**(N-3*d/2)*((1+t+s*t)*(1+s+s*t)-s*t)**(d-N) for t,wt in X)
        tot+=mult*I
    return (-1)**N*gamma(N-d)*tot/(gamma(a[0])*gamma(a[1])*gamma(a[2]))
def basics(eps,heavy):
    T=-gamma(-1+eps); G=gamma(eps)*gamma(1-eps)**2*rgamma(2-2*eps)
    S=-G*gamma(-1+2*eps)*gamma(3-4*eps)*rgamma(3-3*eps)
    return {(0,0,0,1,1):T*T,(0,0,1,1,0):T*T,(1,1,0,0,1):S,(0,0,1,1,1):heavy}

# --- check: light's in-between written differently (g -> g - xi k k / k^2); the books of charge make xi drop out ----
VEC['k']=(0,1,0); VEC['l']=(0,0,1)
def total(den,xi,h=mpf(1)/14,n=70):
    ee=fmpq(1,den); eps=mpf(1)/den; d=4-2*ee; A=Alg(d); rules,red=solve(d,3,3)
    def light(line,names):                       # each light: contracted pair, or -xi times its own momentum at both ends
        out=[(fmpq(1),[])]; tot={}
        for ch in itertools.product((0,1),repeat=len(names)):
            c=fmpq(1); den_=[0]*5; L=[]
            sub={}
            for (nm,vec,i),z in zip(names,ch):
                den_[i]=-(1+z); c*=(-xi if z else 1); sub[nm]=vec if z else nm
            L=[('g',sub[x[1]]) if x[0]=='g' else x for x in line]
            padd(tot,vertex(A,L,tuple(den_)),c)
        return tot
    two=[(1,'k',0),(2,'l',1)]; one_=[(1,'k',0)]
    rain=light([('g',1),('S','P1'),('g',2),('S','P2'),('g',2),('S','P1'),('g',1)],two)
    cros=light([('g',1),('S','P1'),('g',2),('S','P2'),('g',1),('S','P3'),('g',2)],two)
    B=basics(eps,None); a=(0,0,2,2,1); x=red({canon(a):fmpq(1)})
    hv=(three_heavy((2,2,1),eps,h,n)-sum(F(c)*B[k] for k,c in x.items() if k!=(0,0,1,1,1)))/F(x[(0,0,1,1,1)])
    B=basics(eps,hv); eq=to_int(rain); 
    for k,v in to_int(cros).items(): eq[k]=eq.get(k,0)+v
    tw=sum(F(c)*B[k] for k,c in red({k:v for k,v in eq.items() if v!=0}).items())
    one=lambda r: sum(F(c)*one_loop(-m[0],-m[2],eps) for m,c in r.items())
    dm=gamma(1+eps)*(3-2*eps)/(eps*(1-2*eps))
    f1=one(light([('g',1),('S','P1'),('g',1)],one_)); ct=-dm*one(light([('g',1),('S','P1'),('S','P1'),('g',1)],one_))
    return (tw+ct-dm*f1)/16

if __name__=='__main__':
    from mpmath import quad, sqrt
    A=Alg(fmpq(37,10)); h=fmpq(1,2); q=fmpq(1,4); u={E0:fmpq(1)}
    print('checks of the magnet reading: want 0, -1, 1:',project(A,[(u,(MU,))],[]),
          project(A,[({E0:h},(MU,'p')),({E0:h},('p',MU))],[]),project(A,[],[({E0:q},(NU,MU)),({E0:-q},(MU,NU))]))
    mp.dps=50; C={}
    for xi in (fmpq(0),fmpq(1),fmpq(-3,2)):
        C[str(xi)]=2*total(2*10**8,xi)-total(10**8,xi); print('xi =',xi,' coefficient',mp.nstr(C[str(xi)],16))
    mp.dps=30
    a1=lambda s: quad(lambda x: x*x*(1-x)/(x*x+(1-x)*s),[0,1])
    P=quad(lambda t: (1+t/2)*sqrt(1-t)/3*a1(4/t)/t,[0,0.01,0.1,0.5,1])
    x=1/mpf('137.035999206')/pi; meas=mpf('0.00115965218059'); parts=(x/2,P*x**2,C['0']*x**2); tot=sum(parts)
    for n,v in zip(('light once','light opening into a pair','light twice','sum','measured','sum - measured'),parts+(tot,meas,tot-meas)):
        print('%-28s %s'%(n,mp.nstr(v,14)))
