"""
The electron's magnet from the paper's two laws alone (Section 12.11, "The magnet from the two laws").
Does the half-angle wave with its two hands joined by its lowest energy (Section 12.9, item 5), with light entering
wherever charge's books are turned from place to place (item 2), give g/2 = 1 exactly?
Units: the one speed = 1, hbar = 1, the electron's lowest energy m = 1; b = |charge| x field strength.
A. A local turning of the books changes the wave's law unless light enters where the wave changes.
B. One electron alone in an even magnetic field: its levels, and g/2 - 1 read as (split of each would-be pair) /
   (step between pairs). The same for the backward solution, the reclaiming. An added direct term of size 0.00116,
   which is not in the paper, is put in only to show that the check would see an excess.
The finite basis leaves one spurious state at E = +-1 on its edge; it is found and dropped.
Needs numpy, pandas. Run: python3 two_laws_alone.py (under a minute)
"""
import numpy as np, pandas as pd
s0=np.eye(2); sx=np.array([[0,1],[1,0]],complex); sy=np.array([[0,-1j],[1j,0]]); sz=np.diag([1.,-1]).astype(complex)
Z=np.zeros((2,2))
alpha=[np.block([[-s,Z],[Z,s]]) for s in (sx,sy,sz)]      # left and right hands
beta=np.block([[Z,s0],[s0,Z]])                             # mass joins the two hands
Sig_z=np.block([[sz,Z],[Z,sz]])

# A. keeping charge's books
L=40.0; n=512; x=np.linspace(-L/2,L/2,n,endpoint=False); k=2*np.pi*np.fft.fftfreq(n,L/n)
d=lambda f: np.fft.ifft(1j*k*np.fft.fft(f))
psi=np.exp(-x**2/8)*(1+0.3*np.sin(x)); theta=0.7*np.sin(2*np.pi*x/L)+0.2*np.cos(4*np.pi*x/L)
A=0.3*np.cos(2*np.pi*x/L); psi2=np.exp(1j*theta)*psi; A2=A+d(theta).real
bare=lambda p: -1j*d(p); withlight=lambda p,a: -1j*d(p)-a*p
print("A. change under a local turning: without light %.2e, with light %.2e" % (
    np.abs(bare(psi2)-np.exp(1j*theta)*bare(psi)).max()/np.abs(bare(psi)).max(),
    np.abs(withlight(psi2,A2)-np.exp(1j*theta)*withlight(psi,A)).max()/np.abs(withlight(psi,A)).max()))

# B. one electron in an even magnetic field
def levels_v(b,kappa=0.0,N=300):
    l=1/np.sqrt(b); a=np.diag(np.sqrt(np.arange(1,N)),1)
    X=(a+a.T)/np.sqrt(2)*l; P=1j*(a.T-a)/(np.sqrt(2)*l)
    H=np.kron(alpha[0],P)+np.kron(alpha[1],b*X)+np.kron(beta,np.eye(N))
    if kappa: H=H+kappa*(b/2)*np.kron(beta@Sig_z,np.eye(N))
    E,V=np.linalg.eigh(H)
    top=(np.abs(V.reshape(4,N,-1))**2)[:,N-5:,:].sum(axis=(0,1))
    return E,top
rows=[]
for b in (1e-3,1e-1):
    for kappa in (0.0,0.00116):
        E,top=levels_v(b,kappa)
        drop=set()
        for sgn in (1,-1):
            near=np.where(np.abs(E-sgn)<5*kappa*b+1e-9)[0]
            drop.add(int(near[np.argmax(top[near])]))
        keep=np.array([j not in drop for j in range(len(E))])
        Ep=np.sort(E[(E>0)&keep])[:7]; En=-np.sort(-E[(E<0)&keep])[:7]
        def read(Ev,sign):
            pairs=[(Ev[1],Ev[2]),(Ev[3],Ev[4]),(Ev[5],Ev[6])]
            split=[abs(p[1]-p[0]) for p in pairs]; cent=[np.mean(p) for p in pairs]
            return max(split)/(sign*(cent[1]-cent[0]))
        exact=np.abs(Ep[[0,1,3,5]]-np.sqrt(1+2*b*np.arange(4))).max() if kappa==0 else np.nan
        rows.append(dict(field_b=b,added_direct_term=kappa,g_half_minus_1_electron=read(Ep,1),
                         g_half_minus_1_backward_solution=read(En,-1),levels_vs_exact=exact))
print("B. one electron in an even magnetic field"); print(pd.DataFrame(rows).to_string(index=False))
