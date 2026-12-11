"""v3.19 research (9 Dec 2026, 20:21): the plexus-sea calculation done again by other methods.
Record: claude/v3.19-research.md, section 5.  First run: claude/v3.19-scripts/plexus_sea_spectrum.py.
A. Travelers, by waves of a field summed on a grid (no packets, no random numbers), and the algebra at random points.
B. Travelers, packets again with a new seed.
C. Places, by a wave falling through the paper's geometry (Eq. 35), no rays.
Needs numpy, pandas.  Units: one speed = 1, G M = 1."""
import numpy as np, pandas as pd

# ---------------- A. field waves on a grid ----------------
# A wave of frequency w and direction cosine mu has, for a traveler at speed v, frequency w' = g w (1 - v mu) and
# direction mu' = (mu - v)/(1 - v mu).  The field's value at an event is the same for everyone, so the wave's energy
# in the traveler's frame is (w'/w)^2 times its energy in the Ocean's frame.  Sea: energy per wave e(w), w^2 dw dmu waves.
seas = {
    "energy per wave ~ w^0": lambda w: w**0,
    "energy per wave ~ w^1": lambda w: w,
    "energy per wave ~ w^2": lambda w: w**2,
    "w^1 with a 10% ripple": lambda w: w * (1 + 0.1 * np.sin(2 * np.log(w))),
    "thermal (temperature 1)": lambda w: w / np.expm1(w),
}
lw = np.linspace(-3, 3, 20001); lw = 0.5 * (lw[1:] + lw[:-1]); w = np.exp(lw)
mu_edges = np.linspace(-1, 1, 4001); mus = 0.5 * (mu_edges[1:] + mu_edges[:-1])
bins = np.linspace(-1, 1, 21); hband = 0.02
rowsA = []
for v in (370e3 / 299792458, 0.1, 0.5, 0.9):
    g = 1 / np.sqrt(1 - v * v); acc = {k: np.zeros(20) for k in seas}
    for mu in mus:
        D = g * (1 - v * mu); mup = (mu - v) / (1 - v * mu); ib = min(int((mup + 1) / 0.1), 19)
        ws = w[np.abs(lw + np.log(D)) < hband]
        for k, e in seas.items():
            acc[k][ib] += np.sum(e(ws) * ws**3) * D * D
    for k in seas:
        h = acc[k]; mean = h.mean()
        rowsA.append(dict(speed=round(v, 6), sea=k, ahead=h[0] / mean, side=0.5 * (h[9] + h[10]) / mean,
                          behind=h[-1] / mean, largest_departure=np.max(np.abs(h / mean - 1))))
tA = pd.DataFrame(rowsA); tA.to_csv("recheck_travelers_field.csv", index=False)
print("A. field waves on a grid"); print(tA.to_string(index=False, float_format=lambda x: f"{x:.6f}"))

# The algebra: energy per direction per frequency for the traveler = e(w) (w'/w)^2 w^2 |d(w,mu)/d(w',mu')|,
# with w = w' Dt, Dt = g (1 + v mu'), mu = (mu' + v)/(1 + v mu').  Claim: the Jacobian is 1/Dt, so the result is
# [e(w)/w] w'^3, free of direction only if e(w)/w is one constant.
rng = np.random.default_rng(20261209)
worst = 0.0
for _ in range(2000):
    v = rng.uniform(0.001, 0.95); g = 1 / np.sqrt(1 - v * v); wp = np.exp(rng.uniform(-2, 2)); mp = rng.uniform(-0.99, 0.99)
    f = lambda a, b: np.array([a * g * (1 + v * b), (b + v) / (1 + v * b)])
    h1, h2 = 1e-6 * wp, 1e-6
    J = np.column_stack([(f(wp + h1, mp) - f(wp - h1, mp)) / (2 * h1), (f(wp, mp + h2) - f(wp, mp - h2)) / (2 * h2)])
    worst = max(worst, abs(abs(np.linalg.det(J)) * g * (1 + v * mp) - 1))
print(f"Jacobian times Dt minus 1, worst of 2000 random cases: {worst:.2e}")

# ---------------- B. packets, new seed ----------------
def packets(v, e, n=6_000_000, chunks=10):
    g = 1 / np.sqrt(1 - v * v); h = np.zeros(20)
    for _ in range(chunks):
        mu = rng.uniform(-1, 1, n); l = rng.uniform(-1.2, 1.2, n); ww = np.exp(l); D = g * (1 - v * mu)
        sel = np.abs(l + np.log(D)) < 0.10; mup = (mu[sel] - v) / (1 - v * mu[sel])
        h += np.histogram(mup, bins, weights=e(ww[sel]) * ww[sel]**3 * D[sel]**2)[0]
    return h / h.mean()
rowsB = []
for k in ("energy per wave ~ w^1", "energy per wave ~ w^0", "w^1 with a 10% ripple"):
    h = packets(0.5, seas[k])
    rowsB.append(dict(sea=k, ahead=h[0], side=0.5 * (h[9] + h[10]), behind=h[-1], largest_departure=np.max(np.abs(h - 1))))
tB = pd.DataFrame(rowsB); tB.to_csv("recheck_travelers_packets.csv", index=False)
print("\nB. packets, new seed, speed 0.5"); print(tB.to_string(index=False, float_format=lambda x: f"{x:.4f}"))

# ---------------- C. a wave falling through the paper's geometry ----------------
# One-speed wave equation on the rulers and clocks of Eq. (35) (isotropic radius r):
#   phi_tt = U/(psi^6 r^2) d/dr( r^2 U psi^2 dphi/dr ).
# Energy read from afar: E = 4 pi sum U e_spot psi^6 r^2 dr, e_spot = (phi_t/U)^2/2 + (phi_r/psi^2)^2/2 the energy per
# volume that a clock and ruler on the spot read.
m = 1.0; dr = 0.001; r = np.arange(0.70, 30.0, dr); rh = r[:-1] + dr / 2
U = lambda x: (1 - m / (2 * x)) / (1 + m / (2 * x)); psi = lambda x: 1 + m / (2 * x)
cspd = U(r) / psi(r)**2; A = U(r) / (psi(r)**6 * r**2); Bh = rh**2 * U(rh) * psi(rh)**2
Ur, P6r2 = U(r), psi(r)**6 * r**2; e_grad_w = psi(rh)**2 * rh**2
dt = 0.8 * dr / cspd.max()
r0, sig, k0 = 20.0, 0.5, 20.0
phi = np.exp(-(r - r0)**2 / (2 * sig**2)) * np.cos(k0 * (r - r0)) / r
def acc_(p):
    F = Bh * (p[1:] - p[:-1]) / dr; a = np.zeros_like(p); a[1:-1] = A[1:-1] * (F[1:] - F[:-1]) / dr; return a
phit = cspd * np.gradient(r * phi, dr) / r          # ingoing
phi_prev = phi - dt * phit + 0.5 * dt * dt * acc_(phi)
probes = {"r=17": 17.0, "r=6.6": 6.6, "r=3.17": 3.17, "r=1.6": 1.6, "r=1.0": 1.0}
pidx = {k: int(round((x - r[0]) / dr)) for k, x in probes.items()}; rec = {k: [] for k in probes}
def energies(p, pt):
    pr = (p[1:] - p[:-1]) / dr
    kin = 0.5 * pt**2 * P6r2 / Ur; grad = 0.5 * pr**2 * Bh
    Efar = 4 * np.pi * dr * (kin.sum() + grad.sum())
    Espot = 4 * np.pi * dr * ((0.5 * (pt / Ur)**2 * P6r2).sum() + (0.5 * pr**2 * e_grad_w).sum())
    rc = (r * kin).sum() / kin.sum(); width = np.sqrt(((r - rc)**2 * kin).sum() / kin.sum())
    return Efar, Espot, rc, width
snap = []; nstep = 0; targets = list(probes.values()); ti = 0; E0 = None; rc = r0
while rc > 0.88 and nstep < 200000:
    phi_next = 2 * phi - phi_prev + dt * dt * acc_(phi)
    for k, i in pidx.items(): rec[k].append(phi[i])
    if nstep % 50 == 0:
        Efar, Espot, rc, width = energies(phi, (phi_next - phi_prev) / (2 * dt))
        if E0 is None: E0 = Efar
        if ti < len(targets) and rc <= targets[ti]:
            snap.append(dict(probe=list(probes)[ti], packet_at_r=rc, packet_width=width, share=1 - U(rc)**2,
                             clock_rate=U(rc), far_energy_kept=Efar / E0, spot_energy_over_far=Espot / Efar,
                             one_over_clock_rate=1 / U(rc)))
            ti += 1
    phi_prev, phi = phi, phi_next; nstep += 1
tC = pd.DataFrame(snap)
def freq(series):
    s = np.array(series); env = np.abs(s) > 0.3 * np.abs(s).max(); i0, i1 = np.argmax(env), len(s) - np.argmax(env[::-1])
    seg = s[i0:i1]; zc = np.where(np.signbit(seg[:-1]) != np.signbit(seg[1:]))[0]
    tz = zc + seg[zc] / (seg[zc] - seg[zc + 1]); return np.pi / (np.mean(np.diff(tz)) * dt)
fr = {k: freq(v) for k, v in rec.items()}
tC["far_frequency_over_first_probe"] = [fr[p] / fr["r=17"] for p in tC.probe]
tC["energy_per_frequency_on_the_spot_over_far"] = (tC.spot_energy_over_far * tC.clock_rate) / tC.far_frequency_over_first_probe
tC.to_csv("recheck_places_wave.csv", index=False)
print(f"\nC. wave through the geometry: {nstep} steps, frequency at the first probe {fr['r=17']:.4f}")
print(tC.to_string(index=False, float_format=lambda x: f"{x:.5f}"))
