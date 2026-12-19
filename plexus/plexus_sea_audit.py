"""v3.19 audit (10 Dec 2026, Keith 09:28: "Double check and rerun everything related to it for drift and/or corruption").
Independent re-derivation of claude/plexus_sea.py (1 Nov) and claude/v3.19-scripts/plexus_sea_spectrum.py and
plexus_sea_recheck.py (9 Dec), written from v3.18's statements, not copied from those scripts.
Record: claude/v3.19-research.md, section 6.  Needs numpy, pandas.  One speed = 1.
A. Traveler: a sea the same in every direction in the Ocean's local rest frame, energy per wave e(w); I/w^3 = e/w is the same
   for every observer; direction profile at traveler frequency 1, exact.
B. Proportional sea stopped at Omega = 1 in the Ocean's local rest frame; a traveler that takes in energy only at its own
   frequency (v3.18 Section 9.3 (3)); net push along travel per absorbed energy.
C. Places: e(U w)/U = e(w) for every clock rate U, tested for e = w^p.
D. The 1 Nov grain arithmetic (3.19.1; from 3.20 the paper has no grain) against the bounds in references/auger-liv-2022.note.md and lhaaso-grb221009a-liv-2024.note.md.
E. The 9 Dec entry "at 0.83 of the cut: push -0.005 at speed 0.1": single frequency against the script's band.
F. A wave falling through Eq. (35)'s geometry, written fresh (finer grid, shorter wave than 9 Dec).
"""
import numpy as np, pandas as pd

def I_trav(wp, mup, v, e):
    g = 1/np.sqrt(1-v*v); w = wp*g*(1+v*mup)
    return wp**3 * e(w)/w

seas = {"e ~ w^0": lambda w: np.ones_like(w), "e ~ w^1": lambda w: w, "e ~ w^2": lambda w: w**2,
        "w^1, 10% ripple": lambda w: w*(1+0.1*np.sin(2*np.log(w))), "thermal T=1": lambda w: w/np.expm1(w)}
mup = np.linspace(-1, 1, 2001)
rows = []
for v in (370e3/299792458, 0.1, 0.5, 0.9):
    for k, e in seas.items():
        prof = I_trav(1.0, mup, v, e); prof = prof/np.trapezoid(prof, mup)*2
        rows.append(dict(speed=v, sea=k, head_on=prof[0], side=prof[1000], from_behind=prof[-1],
                         largest_departure=np.max(np.abs(prof-1))))
print("A."); print(pd.DataFrame(rows).to_string(index=False, float_format=lambda x: f"{x:.6f}"))

def push_band(lo, hi, v, nm=4001, nw=4001):
    g = 1/np.sqrt(1-v*v); m = np.linspace(-1, 1, nm); lw = np.linspace(np.log(lo), np.log(hi), nw); w = np.exp(lw)
    M, W = np.meshgrid(m, w, indexing='ij'); I = W**4*np.where(W*g*(1+v*M) < 1.0, 1.0, 0.0)
    E = np.trapezoid(np.trapezoid(I, lw, axis=1), m); F = np.trapezoid(np.trapezoid(I*M, lw, axis=1), m)
    return F/E if E > 0 else np.nan

def push_line(w0, v, n=200001):
    g = 1/np.sqrt(1-v*v); m = np.linspace(-1, 1, n); I = np.where(w0*g*(1+v*m) < 1.0, 1.0, 0.0)
    E = np.trapezoid(I, m); return np.trapezoid(I*m, m)/E if E > 0 else np.nan

rows = []
for v in (370e3/299792458, 0.01, 0.1, 0.5, 0.9):
    edge = 1/((1/np.sqrt(1-v*v))*(1+v))
    for f in (0.1, 0.5, 0.9, 0.999, 1.001, 1.01, 1.05):
        rows.append(dict(speed=v, w0_over_stop=f*edge, w0_over_lopsided_start=f, push=push_line(f*edge, v)))
print("\nB."); print(pd.DataFrame(rows).to_string(index=False, float_format=lambda x: f"{x:.6g}"))

print("\nC.")
for p in (0, 1, 2):
    print(f"   p={p}:", [round(U**p/U, 6) for U in (0.999999999, 0.7071, 0.5774, 0.1)])

EP = 1.22e28; dent = 3.5*EP
print("\nD. dent", f"{dent:.3e} eV; linear coefficient <", round(dent/1.0e29, 3), "; quadratic photons passes by",
      f"{dent/6.9e20:.2e}", "; protons", round(dent/np.sqrt(1/1e-57), 3), "in energy,",
      round((dent/np.sqrt(1/1e-57))**2, 3), "in coefficient")

print("\nE.")
for v in (0.1, 0.5):
    g = 1/np.sqrt(1-v*v)
    print(f"v={v}: lopsided start {1/(g*(1+v)):.4f}; single frequency 25/30: {push_band(25/30*0.99999, 25/30*1.00001, v):+.4f}; "
          f"band 25/30 x e^(+-0.10): {push_band(25/30*np.exp(-0.1), 25/30*np.exp(0.1), v):+.4f}")

M = 1.0; dr = 0.002; r = np.arange(0.75, 24.0, dr); rh = 0.5*(r[1:]+r[:-1])
U = lambda x: (1-M/(2*x))/(1+M/(2*x)); psi = lambda x: 1+M/(2*x)
Ar = U(r)/(psi(r)**6*r**2); Bh = U(rh)*psi(rh)**2*rh**2
dt = 0.7*dr/(U(r)/psi(r)**2).max()
def lap(p):
    F = Bh*np.diff(p)/dr; a = np.zeros_like(p); a[1:-1] = Ar[1:-1]*np.diff(F)/dr; return a
r0, s, k = 18.0, 0.4, 25.0
phi = np.exp(-(r-r0)**2/(2*s*s))*np.cos(k*(r-r0))/r
prev = phi - dt*(U(r)/psi(r)**2)*np.gradient(r*phi, dr)/r + 0.5*dt*dt*lap(phi)
def readings(p, pt):
    pr = np.diff(p)/dr
    Efar = 4*np.pi*dr*(np.sum(0.5*pt**2*psi(r)**6*r**2/U(r)) + np.sum(0.5*pr**2*Bh))
    Espot = 4*np.pi*dr*(np.sum(0.5*(pt/U(r))**2*psi(r)**6*r**2) + np.sum(0.5*(pr/psi(rh)**2)**2*psi(rh)**6*rh**2))
    w = 0.5*pt**2*psi(r)**6*r**2/U(r); return Efar, Espot, np.sum(r*w)/np.sum(w)
probes = [16.0, 8.0, 4.0, 2.0, 1.2]; pid = [int(round((x-r[0])/dr)) for x in probes]; rec = {x: [] for x in probes}
E0 = None; out = []; targets = list(probes); n = 0
while n < 400000:
    nxt = 2*phi - prev + dt*dt*lap(phi)
    for x, i in zip(probes, pid): rec[x].append(phi[i])
    if n % 40 == 0:
        Efar, Espot, rc = readings(phi, (nxt-prev)/(2*dt))
        if E0 is None: E0 = Efar
        if targets and rc <= targets[0]:
            out.append((targets[0], rc, 1-U(rc)**2, U(rc), Efar/E0, Espot/Efar)); targets.pop(0)
        if rc < 1.0: break
    prev, phi = phi, nxt; n += 1
def fq(sr):
    sr = np.array(sr); env = np.abs(sr) > 0.3*np.abs(sr).max(); i0 = np.argmax(env); i1 = len(sr)-np.argmax(env[::-1]); seg = sr[i0:i1]
    z = np.where(np.signbit(seg[:-1]) != np.signbit(seg[1:]))[0]; tz = z + seg[z]/(seg[z]-seg[z+1]); return np.pi/(np.mean(np.diff(tz))*dt)
f0 = fq(rec[probes[0]])
print(f"\nF. {n} steps; probe, r, share, U, far energy kept, spot/far energy, 1/U, far frequency kept, (spot E/spot f)/(far)")
for (p, rc, sh, u, ek, sf) in out:
    ff = fq(rec[p])/f0
    print(f" {p:5.1f} {rc:6.2f} {sh:7.4f} {u:8.4f} {ek:14.9f} {sf:10.5f} {1/u:9.5f} {ff:10.6f} {sf*u/ff:10.5f}")
