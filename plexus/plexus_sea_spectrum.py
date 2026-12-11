"""v3.19 research (9 Dec 2026): which sea of one-speed waves looks the same to every traveler and at every place.
Record: claude/v3.19-research.md, section 4.  Needs numpy, pandas, scipy.  Writes three CSV tables beside itself.
Part 1 puts in no intensity law: it moves wave packets one by one into the traveler's frame.
Part 2 sends rays through the paper's geometry outside a resting mass (Eq. 35) and reads the sea on the spot.
Units: one speed = 1, G M = 1."""
import numpy as np, pandas as pd
from scipy.integrate import solve_ivp

rng = np.random.default_rng(31919)

# ---------------- Part 1: a sea of one-speed waves, seen by a traveler ----------------
# Ocean frame: packets uniform in space, every direction alike, energy spectrum rho(w) per unit w.
# Each packet carries energy and momentum in the one-speed ratio; nothing else is assumed.
# Traveler at speed v along +x: frequency w' = g w (1 - v mu); direction mu' = (mu - v)/(1 - v mu);
# packets per volume x g (1 - v mu); energy per packet x w'/w.
spectra = {
    "energy per wave ~ w^0  (rho ~ w^2)": lambda w: w**2,
    "energy per wave ~ w^1  (rho ~ w^3)": lambda w: w**3,
    "energy per wave ~ w^2  (rho ~ w^4)": lambda w: w**4,
    "w^1 with a 10% ripple": lambda w: w**3 * (1 + 0.1 * np.sin(2 * np.log(w))),
    "thermal (temperature 1)": lambda w: w**3 / np.expm1(w),
    "w^1 cut off above w=30": lambda w: np.where(w < 30, w**3, 0.0),
}
lw_min, lw_max = np.log(1e-3), np.log(1e3)
bands = {"w'=1": 0.0, "w'=25": np.log(25.0)}
half = 0.10                       # half-width of the frequency band in ln w'
mu_bins = np.linspace(-1, 1, 21)  # 20 direction bins


def run(v, nchunk=12, n=4_000_000):
    g = 1 / np.sqrt(1 - v * v)
    acc = {k: {b: np.zeros(20) for b in bands} for k in spectra}
    push = {k: {b: np.zeros(2) for b in bands} for k in spectra}
    for _ in range(nchunk):
        mu = rng.uniform(-1, 1, n); lw = rng.uniform(lw_min, lw_max, n); w = np.exp(lw)
        dop = g * (1 - v * mu); lwp = lw + np.log(dop); mup = (mu - v) / (1 - v * mu)
        for b, c0 in bands.items():
            sel = np.abs(lwp - c0) < half
            mups, ws, dops = mup[sel], w[sel], dop[sel]
            for k, f in spectra.items():
                wt = f(ws) * ws * dops**2      # energy per volume in the traveler's frame
                acc[k][b] += np.histogram(mups, mu_bins, weights=wt)[0]
                push[k][b] += np.array([np.sum(wt * mups), np.sum(wt)])
    return acc, push


rows = []
for v in (0.1, 0.5, 0.9):
    acc, push = run(v)
    for k in spectra:
        for b in bands:
            h = acc[k][b]
            if h.max() == 0:
                continue
            mean = h.mean()   # mu' near -1: waves met head-on (from ahead); 0: from the side; +1: from behind
            rows.append(dict(speed=v, sea=k, band=b, ahead=h[0] / mean, side=0.5 * (h[9] + h[10]) / mean,
                             behind=h[-1] / mean, net_push=push[k][b][0] / push[k][b][1]))
t1 = pd.DataFrame(rows); t1.to_csv("plexus_sea_traveler.csv", index=False)
print("PART 1  energy per direction in the traveler's frame, over the mean of all directions")
print(t1.round(4).to_string(index=False))
for v in (370e3 / 299792458, 0.1, 0.5):
    g = 1 / np.sqrt(1 - v * v)
    print(f"v={v:.6g}: Doppler factors from {g*(1-v):.6f} to {g*(1+v):.6f}")

# ---------------- Part 2: places with different loads ----------------
# Eq. (35), isotropic radius r: clocks U = (1 - a)/(1 + a), rulers psi = 1 + a, a = m/2r;
# light's speed seen from afar c(r) = U/psi^2.  Rays: frequency seen from afar H = c(r) |p|.
m = 1.0
def U(r): a = m / (2 * r); return (1 - a) / (1 + a)
def c(r): a = m / (2 * r); return (1 - a) / (1 + a)**3
def dc(r): a = m / (2 * r); return (4 - 2 * a) * a / (r * (1 + a)**4)
def rhs(t, y):
    x, p = y[:3], y[3:]; r = np.sqrt(x @ x); pn = np.sqrt(p @ p)
    return np.concatenate([c(r) * p / pn, -dc(r) * pn * x / r])
def flow(y0, T): return solve_ivp(rhs, (0, T), y0, rtol=1e-10, atol=1e-12, method="DOP853").y[:, -1]
def share_event(target):
    def ev(t, y): r = np.sqrt(y[:3] @ y[:3]); return (1 - U(r)**2) - target
    ev.terminal = True; ev.direction = 1; return ev

rows2 = []
for b_imp, stop in [(2.0, 0.9), (5.5, None), (8.0, None), (40.0, None)]:   # stop at a share, or run past the mass
    y0 = np.array([-200.0, b_imp, 0.3, 1.0, 0.0, 0.0])
    if stop is None:
        T = 212.0
    else:
        s = solve_ivp(rhs, (0, 400), y0, rtol=1e-10, atol=1e-12, method="DOP853", events=share_event(stop))
        T = float(s.t_events[0][0])
    yT = flow(y0, T); r0 = np.sqrt(y0[:3] @ y0[:3]); rT = np.sqrt(yT[:3] @ yT[:3])
    H0 = c(r0) * np.sqrt(y0[3:] @ y0[3:]); HT = c(rT) * np.sqrt(yT[3:] @ yT[3:])
    J = np.zeros((6, 6))
    for i in range(6):
        h = 1e-5 if i > 2 else 1e-4
        d = np.zeros(6); d[i] = h
        J[:, i] = (flow(y0 + d, T) - flow(y0 - d, T)) / (2 * h)
    rows2.append(dict(impact=b_imp, r_end=rT, share_end=1 - U(rT)**2, far_frequency_kept=HT / H0,
                      phase_volume_kept=np.linalg.det(J)))
t2 = pd.DataFrame(rows2); t2.to_csv("plexus_sea_rays.csv", index=False)
print("\nPART 2a  rays through the paper's geometry"); print(t2.round(7).to_string(index=False))

# On the spot at a place with clock rate U: frequency w_loc = w_far/U, energy per wave x 1/U, waves per mode kept.
# So energy per wave on the spot: e_loc(w) = e_far(U w)/U.
eps_far = {"e ~ w^0": lambda w: w**0, "e ~ w^1": lambda w: w, "e ~ w^2": lambda w: w**2,
           "thermal": lambda w: w / np.expm1(w)}
places = [("Earth's surface", 1.4e-9), ("Milky Way's eddy near the Sun", 3e-6), ("share one half", 0.5),
          ("where light orbits a hole", 2 / 3), ("share 0.9", 0.9), ("share 0.99", 0.99)]
rows3 = []
for name, s in places:
    u = np.sqrt(1 - s); r = dict(place=name, share=s, clock_rate=u)
    for k, f in eps_far.items():
        r[k] = f(u * 1.0) / u / f(1.0)   # on the spot at local frequency 1, over the far-away value at frequency 1
    rows3.append(r)
t3 = pd.DataFrame(rows3); t3.to_csv("plexus_sea_places.csv", index=False)
print("\nPART 2b  energy per wave read on the spot at frequency 1, over the same far away")
print(t3.to_string(index=False, float_format=lambda x: f"{x:.10g}"))
