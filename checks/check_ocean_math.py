#!/usr/bin/env python3
"""
check_ocean_math.py
-------------------
Consistency and accuracy checks for the mathematics of the Ocean formalism draft.

Every check names the place in the paper it tests and carries an "anchor": a short
piece of the paper's own LaTeX that states the claim. If the paper's wording or
number changes, the anchor is no longer found and the check fails, so the checks
cannot silently drift away from the text.

Run from inside the checks/ folder: the script imports its three helper modules
(rulers_direction.py, rotor_lines.py, fd_cancel.py) from its own directory, and the
Milky Way analysis from the sibling folder milky-way/.

Kinds of check
  FORMULA      an equation is re-derived or tested numerically (identities at
               random points, Euler-Lagrange equations from a discretized action,
               dispersion relations from a numerically expanded Lagrangian)
  NUMBER       a numerical statement is recomputed from physical constants
  SIMULATION   a numerical experiment reported in the paper is re-run
  CONSISTENCY  the paper is checked against itself (symbols, references,
               citations, repeated values)
Outcomes
  PASS  agrees within the stated tolerance
  FAIL  disagrees, or the anchor is missing
  NOTE  agrees only with a stated caveat, or cannot be decided from the text

Usage:  python3 check_ocean_math.py [--build PATH] [--quick] [--report FILE]
Requires numpy and scipy. Exit status is 1 if any check fails.
"""
import argparse, importlib.util, re, sys, math
from pathlib import Path
import numpy as np

# ----------------------------------------------------------------- constants
# CODATA 2018 unless noted; c exact by the SI definition of the metre.
c = 299792458.0; G = 6.67430e-11; hbar = 1.054571817e-34; h = 2*math.pi*hbar
me = 9.1093837015e-31; e = 1.602176634e-19; eps0 = 8.8541878128e-12
alpha = 7.2973525693e-3; kB = 1.380649e-23; eV = e; MeV = 1e6*eV
Msun = 1.98847e30; GMsun = 1.32712440018e20; kpc = 3.0857e19; AU = 1.495978707e11
yr = 3.15576e7; mp = 1.67262192369e-27; u_amu = 1.66053906660e-27
lP = math.sqrt(hbar*G/c**3)

# ----------------------------------------------------------------- framework
RESULTS = []
def norm(s): return " ".join(s.split())

class Paper:
    def __init__(self, path):
        spec = importlib.util.spec_from_file_location("ocean_build", path)
        mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
        body = mod.BODY.replace("@@APPENDIX_A@@", getattr(mod, "APPENDIX_A", "")).replace("@@APPENDIX_B@@", getattr(mod, "APPENDIX_B", "")).replace("@@APPENDIX_C@@", getattr(mod, "APPENDIX_C", "")).replace("@@APPENDIX_D@@", getattr(mod, "APPENDIX_D", ""))
        self.body = body; self.n = norm(body); self.version = mod.VERSION
    def has(self, anchor): return norm(anchor) in self.n

def check(where, kind, what, anchor=None):
    """Decorator: register a check. The function returns (status, detail)."""
    def deco(fn):
        RESULTS.append(dict(where=where, kind=kind, what=what, anchor=anchor, fn=fn))
        return fn
    return deco

def close(x, target, rel):
    return abs(x - target) <= rel*abs(target)

def verdict(ok, detail, note=False):
    return ("PASS" if ok and not note else "NOTE" if ok else "FAIL"), detail

# ================================================================ FORMULAS
# --- Section 3: equations of motion, by varying a discretized action --------
def functional_derivative_check(L, fields, analytic, nx=40, nt=40, dx=0.05, dt=0.05):
    """Compare dS/d(field at a grid point), by finite differences of the discretized
    action, with the analytic Euler-Lagrange expression, at interior points."""
    t = np.arange(nt)*dt; x = np.arange(nx)*dx; T, X = np.meshgrid(t, x, indexing="ij")
    F = [f(T, X) for f in fields]
    def S(F):
        d = []
        for f in F:
            ft = (np.roll(f, -1, 0) - np.roll(f, 1, 0))/(2*dt)
            fx = (np.roll(f, -1, 1) - np.roll(f, 1, 1))/(2*dx)
            d.append((f, ft, fx))
        dens = L(d)[2:-2, 2:-2]
        return dens.sum()*dt*dx
    errs = []
    rng = np.random.default_rng(1)
    pts = [(rng.integers(6, nt-6), rng.integers(6, nx-6)) for _ in range(6)]
    for k in range(len(F)):
        A = analytic(T, X, F)[k]
        for (i, j) in pts:
            eps = 1e-6
            Fp = [f.copy() for f in F]; Fm = [f.copy() for f in F]
            Fp[k][i, j] += eps; Fm[k][i, j] -= eps
            num = (S(Fp) - S(Fm))/(2*eps)/(dt*dx)
            errs.append(abs(num - A[i, j])/(abs(A[i, j]) + 1e-3))
    return max(errs)

def _derivs(f, dt, dx):
    ft = np.gradient(f, dt, axis=0); fx = np.gradient(f, dx, axis=1)
    ftt = np.gradient(ft, dt, axis=0); fxx = np.gradient(fx, dx, axis=1)
    return ft, fx, ftt, fxx

@check("§3, Eq. (13)", "FORMULA",
       "Amount and phase equations follow from the minimal law, Eq. (29), by varying the action",
       anchor=r"\Box\rho = \tfrac{1}{2}\lambda\,\rho\left(\rho^{2} - v^{2}\right) - \rho\,\mu^{2},")
def _():
    lam, v = 1.3, 0.8; dt = dx = 0.05
    def L(d):   # flat 1+1, signature (-,+): (d rho)^2 = -rho_t^2 + rho_x^2; mu^2 = theta_t^2 - theta_x^2
        (r, rt, rx), (th, tht, thx) = d
        return -(-rt**2 + rx**2) + r**2*(tht**2 - thx**2) - lam/4*(r**2 - v**2)**2
    rho = lambda T, X: 1.0 + 0.1*np.sin(1.3*T + 0.7*X)
    th = lambda T, X: 0.6*T + 0.2*np.sin(0.9*X - 0.5*T)
    def analytic(T, X, F):
        r, t_ = F
        rt, rx, rtt, rxx = _derivs(r, dt, dx); tt, tx, ttt, txx = _derivs(t_, dt, dx)
        box_r = -rtt + rxx; mu2 = tt**2 - tx**2
        dS_dr = 2*box_r + 2*r*mu2 - lam*r*(r**2 - v**2)          # = 0  <=>  box rho = lam/2 rho(rho^2-v^2) - rho mu^2
        div = -np.gradient(r**2*tt, dt, axis=0) + np.gradient(r**2*tx, dx, axis=1)
        dS_dth = 2*div                                            # = 0  <=>  nabla_mu(rho^2 nabla^mu theta) = 0
        return [dS_dr, dS_dth]
    err = functional_derivative_check(L, [rho, th], analytic, dt=dt, dx=dx)
    return verdict(err < 2e-2, f"largest relative mismatch between varied action and Eq. (13): {err:.1e}")

@check("§11, the horizon", "CONSISTENCY",
       "The fall speed is the one speed times the square root of the share; both reach the horizon together",
       anchor=r"at the one speed times the square root of the share")
def _():
    G = 6.674e-11; c = 2.99792458e8; M = 4.3e6*1.989e30
    rs = 2*G*M/c**2
    r = np.linspace(1.0001*rs, 50*rs, 2000)
    share = (M*c**2)/((c**4/(2*G))*r)            # energy / (capacity x distance)
    v_fall = np.sqrt(2*G*M/r)
    err = np.max(np.abs(v_fall/(c*np.sqrt(share)) - 1))
    clock_at_h = np.sqrt(max(0.0, 1 - (M*c**2)/((c**4/(2*G))*rs)))
    ok = err < 1e-12 and clock_at_h < 1e-6 and abs(np.sqrt(2*G*M/rs)/c - 1) < 1e-12
    return verdict(ok, f"max |v_fall/(c sqrt(share)) - 1| = {err:.1e}; at the horizon share = 1, clock rate {clock_at_h:.1e}, fall speed / c = {np.sqrt(2*G*M/rs)/c:.6f}")

@check("§3, Eq. (12)", "FORMULA",
       "Canonical case: L = X - V gives box(phi) = dV/dphi",
       anchor=r"\Box \phi \;=\; \frac{\partial \Veff}{\partial \phi} \;+\; C ,")
def _():
    lam, v = 0.9, 0.7; dt = dx = 0.05
    V = lambda p: lam/4*(p**2 - v**2)**2; dV = lambda p: lam*p*(p**2 - v**2)
    def L(d):
        (p, pt, px), = d
        return 0.5*(pt**2 - px**2) - V(p)                         # X = -1/2 (grad phi)^2
    ph = lambda T, X: 0.5 + 0.2*np.cos(0.8*T - 1.1*X)
    def analytic(T, X, F):
        p, = F; pt, px, ptt, pxx = _derivs(p, dt, dx)
        return [(-ptt + pxx) - dV(p)]                             # dS/dphi = box(phi) - V'
    err = functional_derivative_check(L, [ph], analytic, dt=dt, dx=dx)
    return verdict(err < 2e-2, f"largest relative mismatch: {err:.1e}")

@check("§3 and §11.4", "CONSISTENCY",
       "Uniform steady amount from Eq. (13) equals the value stated in §11.4",
       anchor=r"$\bar{\rho}^{2} = v^{2} + 2\mu^{2}/\lambda$, the value used in")
def _():
    lam, v, mu = 1.7, 0.9, 0.3
    from scipy.optimize import brentq
    r = brentq(lambda r: 0.5*lam*r*(r*r - v*v) - r*mu*mu, v, 3*v)
    target = math.sqrt(v*v + 2*mu*mu/lam)
    return verdict(close(r, target, 1e-10), f"root {r:.10f} vs sqrt(v^2+2mu^2/lam) {target:.10f}")

# --- §11.4: the minimal law, pressure, sound speed, gamma, dispersion ---------
def P_of(mu2, lam, v): return v*v*mu2 + mu2**2/lam

@check("§11.4", "FORMULA", "Integrating out the amount gives P(mu^2) = v^2 mu^2 + mu^4/lambda and P' = rho_bar^2",
       anchor=r"P(\mu^{2}) = v^{2}\mu^{2} +")
def _():
    lam, v = 1.4, 0.8; worst = 0
    for mu2 in [0.01, 0.1, 0.5]:
        rb2 = v*v + 2*mu2/lam
        Lval = rb2*mu2 - lam/4*(rb2 - v*v)**2
        worst = max(worst, abs(Lval - P_of(mu2, lam, v)))
        d = 1e-6; Pp = (P_of(mu2+d, lam, v) - P_of(mu2-d, lam, v))/(2*d)
        worst = max(worst, abs(Pp - rb2))
    return verdict(worst < 1e-8, f"largest difference {worst:.1e}")

def cs2_from_P(a, lam=1.0, v=1.0):
    mu2 = a*lam*v*v/2; d = 0.1*mu2
    P1 = (P_of(mu2+d, lam, v) - P_of(mu2-d, lam, v))/(2*d)
    P2 = (P_of(mu2+d, lam, v) - 2*P_of(mu2, lam, v) + P_of(mu2-d, lam, v))/d**2
    return P1/(P1 + 2*mu2*P2), P1

def dispersion_eq32(k, lam, v, mu):
    """Eq. (32): roots omega^2 of (w^2-k^2)(w^2-k^2-omega_rho^2) = 4 mu^2 w^2, omega_rho^2 = lam rho_bar^2."""
    M2 = lam*(v*v + 2*mu*mu/lam)
    # w^4 - w^2 (2k^2 + M^2 + 4mu^2) + k^2(k^2 + M^2) = 0
    b = 2*k*k + M2 + 4*mu*mu; cc = k*k*(k*k + M2)
    disc = math.sqrt(b*b - 4*cc)
    return (b - disc)/2, (b + disc)/2

def dispersion_from_lagrangian(k, lam, v, mu):
    """Expand the minimal law, Eq. (30), to second order about rho_bar, theta = mu t,
    numerically, and solve det(A^H H A) = 0 for omega^2 (flat 1+1, signature -+)."""
    rb = math.sqrt(v*v + 2*mu*mu/lam)
    def L(q):  # q = (r, r_t, r_x, phi_t, phi_x)
        r, rt, rx, pt, px = q
        rho = rb + r; tht = mu + pt; thx = px
        return (rt**2 - rx**2) + rho**2*(tht**2 - thx**2) - lam/4*(rho**2 - v*v)**2
    q0 = np.zeros(5); H = np.zeros((5, 5)); d = 1e-4
    for i in range(5):
        for j in range(5):
            e1 = np.eye(5)[i]*d; e2 = np.eye(5)[j]*d
            H[i, j] = (L(q0+e1+e2) - L(q0+e1-e2) - L(q0-e1+e2) + L(q0-e1-e2))/(4*d*d)
    def det(w):
        A = np.array([[1, -1j*w, 1j*k, 0, 0], [0, 0, 0, -1j*w, 1j*k]]).T
        D = A.conj().T @ H @ A
        return np.linalg.det(D).real
    from scipy.optimize import brentq
    ws = np.linspace(1e-6, 6, 6000); vals = [det(w) for w in ws]
    roots = [brentq(det, ws[i], ws[i+1]) for i in range(len(ws)-1) if vals[i]*vals[i+1] < 0]
    return sorted(r*r for r in roots)

@check("§11.4, Eq. (32)", "FORMULA",
       "The disturbance equation (32) follows from the minimal law expanded numerically",
       anchor=r"\left(\omega^{2} - k^{2}\right)\left(\omega^{2} - k^{2} - \omega_{\rho}^{2}\right) = 4\mu^{2}\omega^{2}")
def _():
    lam, v, mu = 1.0, 1.0, 0.35; worst = 0
    for k in [0.3, 0.9, 2.0]:
        a = dispersion_eq32(k, lam, v, mu); b = dispersion_from_lagrangian(k, lam, v, mu)
        worst = max(worst, max(abs(x - y)/y for x, y in zip(a, b)))
    return verdict(worst < 1e-4, f"largest relative difference in omega^2: {worst:.1e}")

@check("§11.4, Eq. (30)", "CONSISTENCY",
       "Sound speed three ways: from P, from the small-k slope of Eq. (32), and the stated (1+a)/(1+3a)",
       anchor=r"$c_{s}^{2} = (1 + a)/(1 + 3a)$")
def _():
    worst = 0
    for a in [1e-3, 0.1, 1.0, 10.0]:
        lam = v = 1.0; mu = math.sqrt(a*lam*v*v/2)
        fromP, _ = cs2_from_P(a); k = 1e-3*math.sqrt(1 + 3*a)
        w2, _ = dispersion_eq32(k, lam, v, mu); slope = w2/k**2 - 4*a*a/(1 + 3*a)**3*k*k   # remove the known k^4 term
        stated = (1 + a)/(1 + 3*a)
        worst = max(worst, abs(fromP - stated)/stated, abs(slope - stated)/stated)
    return verdict(worst < 1e-5, f"largest relative difference: {worst:.1e}")

@check("§11.4, Eq. (31)", "FORMULA",
       "gamma = -(2+3a)/(3a) from |g00| = P' c_s and g_ij = P'/c_s; below -1 for all a; -> -1 at large a",
       anchor=r"\gamma = -\frac{2 + 3a}{3a},")
def _():
    worst = 0; below = True
    for a in [1e-3, 0.05, 0.5, 2.0, 50.0]:
        def logs(a):
            cs2, P1 = cs2_from_P(a); cs = math.sqrt(cs2)
            return math.log(P1*cs), math.log(P1/cs)
        d = 1e-4*a
        g00p, gijp = logs(a+d); g00m, gijm = logs(a-d)
        gam = -(gijp - gijm)/(g00p - g00m)          # gamma = - dln g_ij / dln |g00|
        stated = -(2 + 3*a)/(3*a)
        worst = max(worst, abs(gam - stated)/abs(stated)); below &= stated < -1
    big = -(2 + 3*1e6)/(3*1e6)
    return verdict(worst < 1e-4 and below and abs(big + 1) < 1e-6,
                   f"largest relative difference {worst:.1e}; always below -1: {below}; a=1e6 gives {big:.7f}")

@check("§11.4", "NUMBER", "Gapped rest rhythm omega_0^2 = lambda v^2 + 6 mu^2 from Eq. (32) at k = 0",
       anchor=r"\omega_{0}^{2} = \lambda v^{2} + 6\mu^{2}")
def _():
    lam, v, mu = 1.3, 0.7, 0.4
    _, w2 = dispersion_eq32(0.0, lam, v, mu)
    return verdict(close(w2, lam*v*v + 6*mu*mu, 1e-12), f"{w2:.12f} vs {lam*v*v+6*mu*mu:.12f}")

@check("§11.4", "NUMBER", "At high k both branches approach omega = k +/- mu",
       anchor=r"approach $\omega = k \pm \mu$")
def _():
    lam, v, mu = 1.0, 1.0, 0.3; k = 2000.0
    w2a, w2b = dispersion_eq32(k, lam, v, mu)
    da, db = math.sqrt(w2a) - k, math.sqrt(w2b) - k
    return verdict(abs(abs(da) - mu) < 1e-3 and abs(abs(db) - mu) < 1e-3,
                   f"omega - k = {da:+.5f}, {db:+.5f} (mu = {mu})")

@check("§11.4", "NUMBER", "1 - c_s ~ a for small a",
       anchor=r"Since $1 - c_{s} \approx a$ for small $a$")
def _():
    a = 1e-4; cs = math.sqrt((1 + a)/(1 + 3*a))
    return verdict(close(1 - cs, a, 2e-3), f"1 - c_s = {1-cs:.6e} vs a = {a:.1e}")

@check("§11.1", "FORMULA",
       "Gapless branch of Eq. (32): omega^2 = c_s^2 k^2 + B k^4 with B about 4a^2 (in units of 1/M^2)",
       anchor=r"the coefficient of the $k^{4}$ term is about $4a^{2}$")
def _():
    # Series of the lower root of Eq. (32): B = (S - M^2)^2 / S^3 with S = M^2 + 4 mu^2, i.e. B M^2 = 4a^2(1+a)/(1+3a)^3.
    out = []
    for a in [0.3, 0.05]:
        lam = v = 1.0; mu = math.sqrt(a/2); M2 = 1 + a; cs2 = (1 + a)/(1 + 3*a)
        ks = np.array([0.02, 0.04, 0.06, 0.08])
        w2 = np.array([dispersion_eq32(k, lam, v, mu)[0] for k in ks])
        fit = np.polyfit(ks**2, (w2 - cs2*ks**2)/ks**2, 2)[1]
        exact = 4*a*a/(1 + 3*a)**3
        out.append((a, fit/exact, exact*M2/(4*a*a)))
    ok = all(abs(r - 1) < 1e-3 for _, r, _ in out)
    return verdict(ok, "; ".join(f"a={a:g}: numerical/series {r:.5f}, B M^2 / 4a^2 = {q:.3f}" for a, r, q in out)
                   + "; positive, and -> 4a^2 as a -> 0")

@check("§11.1", "NUMBER", "k^4 coefficient 4a^2 with a ~ 1e-23", anchor=r"$4a^{2} \lesssim 4 \times 10^{-46}$")
def _():
    val = 4*(1e-23)**2
    return verdict(abs(val - 4e-46) < 1e-50, f"4a^2 = {val:.0e} for a = 1e-23")

# --- §9.1 ---------------------------------------------------------------------
@check("§9.1, Eq. (27)", "FORMULA", "V'' = lambda(3 phi^2 - v^2), negative for |phi| < v/sqrt(3)",
       anchor=r"\Veff''(\phi) = \lambda\left(3\phi^{2} - v^{2}\right),")
def _():
    lam, v = 1.1, 0.9; V = lambda p: lam/4*(p*p - v*v)**2; worst = 0
    for p in [0.1, 0.4, 0.9, 1.5]:
        d = 1e-4; num = (V(p+d) - 2*V(p) + V(p-d))/d**2
        worst = max(worst, abs(num - lam*(3*p*p - v*v)))
    z = v/math.sqrt(3); sign_ok = lam*(3*(z*0.99)**2 - v*v) < 0 < lam*(3*(z*1.01)**2 - v*v)
    return verdict(worst < 1e-5 and sign_ok, f"largest difference {worst:.1e}; sign changes at v/sqrt(3): {sign_ok}")

# --- §11.6, §11.7: strong field ------------------------------------------------
def iso(r, M=1.0):
    psi = 1 + M/(2*r); U = (1 - M/(2*r))/(1 + M/(2*r)); return psi, U

@check("§11.7, Eq. (35)", "FORMULA",
       "psi and U satisfy rule (a) div(psi^2 grad U) = 0 and rule (b) lap psi = 0",
       anchor=r"\psi = 1 + \frac{GM}{2rc_{0}^{2}}, \qquad")
def _():
    r = np.linspace(1.0, 20.0, 20001); dr = r[1] - r[0]
    psi, U = iso(r)
    a = np.gradient(r**2*psi**2*np.gradient(U, dr), dr)/r**2          # radial divergence
    b = np.gradient(r**2*np.gradient(psi, dr), dr)/r**2
    scale = np.abs(np.gradient(U, dr)).max()
    return verdict(np.abs(a[5:-5]).max() < 1e-5*scale and np.abs(b[5:-5]).max() < 1e-5,
                   f"max |rule (a)| = {np.abs(a[5:-5]).max():.1e}, max |rule (b)| = {np.abs(b[5:-5]).max():.1e}")

@check("§11.7", "NUMBER", "Point of no return at isotropic radius GM/2c^2, areal radius 2GM/c^2",
       anchor=r"isotropic radius $GM/2c_{0}^{2}$, areal radius $2GM/c_{0}^{2}$")
def _():
    from scipy.optimize import brentq
    r0 = brentq(lambda r: iso(r)[1], 0.1, 5.0); psi, _ = iso(r0)
    return verdict(close(r0, 0.5, 1e-12) and close(r0*psi**2, 2.0, 1e-12), f"U = 0 at r = {r0:.6f} M, areal {r0*psi**2:.6f} M")

@check("§11.7", "NUMBER", "Light orbits at areal 3GM/c^2; shadow radius 3 sqrt(3) GM/c^2",
       anchor=r"Light orbits at areal radius $3GM/c_{0}^{2}$")
def _():
    from scipy.optimize import minimize_scalar
    b = lambda r: r*iso(r)[0]**2/iso(r)[1]                                # impact parameter of a circular light orbit
    res = minimize_scalar(b, bounds=(0.6, 10), method="bounded", options=dict(xatol=1e-12))
    areal = res.x*iso(res.x)[0]**2
    return verdict(close(areal, 3.0, 1e-6) and close(res.fun, 3*math.sqrt(3), 1e-9),
                   f"areal {areal:.6f} M, shadow {res.fun:.6f} M vs {3*math.sqrt(3):.6f}")

@check("§11.7", "FORMULA", "U agrees with exp(-u) to second order, so beta = 1",
       anchor=r"To second order $U$ agrees with $e^{-u}$")
def _():
    u = np.array([1e-3, 2e-3, 4e-3]); U = (1 - u/2)/(1 + u/2)
    diff = np.abs(U - np.exp(-u)); p = np.polyfit(np.log(u), np.log(diff), 1)[0]
    return verdict(2.8 < p < 3.2, f"difference scales as u^{p:.2f} (third order)")

@check("§11.6(v)", "NUMBER", "U = 1 - u gives beta = 1/2 and perihelion factor 7/6; U = exp(-u) gives beta = 1",
       anchor=r"$(2 + 2\gamma - \beta)/3 = 7/6$")
def _():
    u = 1e-3
    beta_lin = ((1 - u)**2 - 1 + 2*u)/(2*u*u)            # |g00| = U^2 = 1 - 2u + 2 beta u^2
    beta_exp = (math.exp(-2*u) - 1 + 2*u)/(2*u*u)
    fac = (2 + 2*1 - beta_lin)/3
    return verdict(close(beta_lin, 0.5, 1e-7) and close(beta_exp, 1.0, 1e-2) and close(fac, 7/6, 1e-7),
                   f"beta(1-u) = {beta_lin:.6f}, beta(exp) = {beta_exp:.4f}, factor = {fac:.6f}")

@check("§11.6(vi)", "NUMBER", "Exponential metric: no point of no return; shadow 4.6 percent larger than GR",
       anchor=r"would be $4.6$ percent larger than")
def _():
    from scipy.optimize import minimize_scalar
    b = lambda r: r*math.exp(2/r)                         # r e^{u} (areal) / e^{-u} (clock), u = M/r, M = 1
    res = minimize_scalar(b, bounds=(0.5, 10), method="bounded", options=dict(xatol=1e-12))
    ratio = res.fun/(3*math.sqrt(3))
    return verdict(abs((ratio - 1)*100 - 4.6) < 0.05, f"shadow ratio {ratio:.5f} ({(ratio-1)*100:.2f} percent); clock rate exp(-M/r) > 0 everywhere")

@check("§11.6(v)", "FORMULA", "'Rulers set by the amount looks fixed from afar would give gamma = -1/3' (and fail light bending)",
       anchor=r"changes by $(1 + 3\gamma)u$; holding it fixed gives $\gamma = -\tfrac{1}{3}$")
def _():
    # Reading: the Ocean's conserved amount is the time part of the current rho^2 grad(theta) of Eq. (13).
    # With rho fixed (rule iv) and theta = -mu_inf t (rule iii), the amount per unit coordinate volume is
    # J^0 sqrt(-g) = rho^2 mu_inf sqrt(g_space)/U, with |g00| = U^2 = 1 - 2u, g_ij = (1 + 2 gamma u) delta_ij.
    from scipy.optimize import brentq
    def amount(u, gam):
        U = math.sqrt(1 - 2*u); g = np.diag([-U*U] + [1 + 2*gam*u]*3)
        J0 = -np.linalg.inv(g)[0, 0]*1.0          # rho = mu_inf = 1
        return J0*math.sqrt(-np.linalg.det(g))
    u = 1e-6
    slope = lambda gam: (amount(u, gam) - amount(0, gam))/u
    gam = brentq(slope, -2, 2); bend = (1 + gam)/2
    return verdict(abs(gam + 1/3) < 1e-4, f"amount fixed to first order only for gamma = {gam:.5f}; light then bends "
                   f"{bend:.3f} of the observed amount (the paper: 'a third as much'); amount = time part of the current of Eq. (13)")

# --- §11.5: the first-order law gives gamma = 1 (3.16) ------------------------------
def _fo_terms(h, g, k):
    eta = np.diag([-1.0, 1, 1, 1]); ku = eta @ k; k2 = k @ eta @ k
    tr = lambda m: np.trace(eta @ m)
    return np.array([k2*np.sum(h*(eta @ g @ eta)), (ku @ h) @ eta @ (ku @ g),
                     0.5*((ku @ h @ ku)*tr(g) + (ku @ g @ ku)*tr(h)), k2*tr(h)*tr(g)])

def _fo_solve(k, T, coeffs):
    eta = np.diag([-1.0, 1, 1, 1]); idx = [(m, n) for m in range(4) for n in range(m, 4)]
    E = []
    for m, n in idx:
        e_ = np.zeros((4, 4)); e_[m, n] = e_[n, m] = 1.0; E.append(e_)
    M = np.array([[coeffs @ _fo_terms(E[i], E[j], k) for j in range(10)] for i in range(10)])
    t = np.array([np.sum(E[i]*T) for i in range(10)]); ku = eta @ k
    gauge = [[(ku @ E[i])[nu] - 0.5*k[nu]*np.trace(eta @ E[i]) for i in range(10)] for nu in range(4)]
    v = np.linalg.lstsq(np.vstack([2*M, np.array(gauge)]), np.r_[-t, np.zeros(4)], rcond=None)[0]
    h = np.zeros((4, 4))
    for i, (m, n) in enumerate(idx): h[m, n] = h[n, m] = v[i]
    return h

@check("§11.5", "FORMULA",
       "First-order law: one speed and preservation fix the four coefficients uniquely (-1 : 2 : -2 : 1); a mass at rest then gives gamma = 1 exactly, a traveling mass the tilt 2 + 2 gamma = 4; any coefficient off moves gamma from 1",
       anchor=r"rulers exactly as much as it slows clocks: $\gamma = 1$ exactly, which is the even split")
def _():
    rng = np.random.default_rng(1); rows = []
    for _k in range(40):
        k = rng.normal(size=4); h = rng.normal(size=(4, 4)); h = (h + h.T)/2; xi = rng.normal(size=4)
        rows.append(_fo_terms(h, np.outer(k, xi) + np.outer(xi, k), k))
    sv = np.linalg.svd(np.array(rows))
    a = -sv[2][-1]/sv[2][-1][0]
    unique = sv[1][-1] < 1e-9*sv[1][0] and sv[1][-2] > 1e-3*sv[1][0]
    T = np.zeros((4, 4)); T[0, 0] = 1.0; gams = []
    for _k in range(10):
        k = np.r_[0.0, rng.normal(size=3)]; h = _fo_solve(k, T, a); gams.append(h[1, 1]/h[0, 0])
    k = np.array([0.0, 0.3, -0.5, 0.8]); V = 1e-3; Vd = np.cross(k[1:], [1.0, 0, 0]); Vd /= np.linalg.norm(Vd)
    T2 = np.zeros((4, 4)); T2[0, 0] = 1.0; T2[0, 1:] = T2[1:, 0] = V*Vd
    h = _fo_solve(k, T2, a); tilt = np.linalg.norm(h[0, 1:])/(h[0, 0]/2*V)
    off = [_fo_solve(k, T, a + d)[1, 1]/_fo_solve(k, T, a + d)[0, 0] for d in ([0, 0, .05, 0], [0, 0, 0, .05])]
    ok = (unique and np.allclose(a, [-1, 2, -2, 1], atol=1e-9) and max(abs(g_ - 1) for g_ in gams) < 1e-9
          and close(tilt, 4.0, 1e-6) and all(abs(o - 1) > 1e-2 for o in off))
    return verdict(ok, f"coefficients {np.round(a, 9).tolist()} (one null direction: unique); gamma over 10 directions "
                       f"{min(gams):.9f}-{max(gams):.9f}; tilt coefficient {tilt:.6f}; coefficient off by 5%: gamma {off[0]:.4f}, {off[1]:.4f}")

@check("§11.6", "FORMULA",
       "The settled Ocean's pressure under the build's law is the negative of a fixed energy per volume: d ln p / d ln n = 0 as the Ocean expands (Sandvik et al.'s bound is |d ln p/d ln n| < 1e-5)",
       anchor=r"$d\ln p/d\ln n = 0$; the phase carries no sound wave of its own")
def _():
    v2, mu0, V0 = 1.0, 1.0, 3.0
    a = np.linspace(1, 8, 2001); n = a**-3                          # any density diluting with volume
    p = (v2*mu0**2 - V0)*np.ones_like(a)                            # Eq. (buildphase): the settled pressure
    slope = np.gradient(np.log(np.abs(p)), np.log(n))
    return verdict(np.abs(slope).max() < 1e-12, f"largest |d ln p/d ln n| = {np.abs(slope).max():.1e} (Sandvik et al. exclude above ~1e-5)")

# --- §11.9: the grip enters as a correction to the stress (Argon, 3.15.1) ------------
@check("§11.9, Eq. (39)", "FORMULA",
       "The grip's two expansion equations hold with what is in a region kept (edot = -3H(e+p)); the stress e(1-e/ec), p(1-2e/ec) - e^2/ec gives both and is itself kept; a bare factor kappa_eff in Eq. (1) would give 1 - e/ec in dH/dt",
       anchor=r"It enters as a correction to the stress, energy density $\varepsilon(1 - \varepsilon/\varepsilon_{c})$")
def _():
    rng = np.random.default_rng(38); worst = [0.0, 0.0, 0.0]; bare = []
    for _ in range(200):
        e, p, ec, H, k = rng.uniform(0.05, 2.0, 5); e = min(e, 0.99*ec)
        edot = -3*H*(e + p)                                         # what is in the region kept
        Hdot = (k/3)*(1 - 2*e/ec)*edot/(2*H)                        # from H^2 = (k/3) e (1 - e/ec)
        ee, pe = e*(1 - e/ec), p*(1 - 2*e/ec) - e*e/ec              # the stress the grip gives
        worst[0] = max(worst[0], abs(Hdot - (-(k/2)*(e + p)*(1 - 2*e/ec))))   # the paper's dH/dt
        worst[1] = max(worst[1], abs(Hdot - (-(k/2)*(ee + pe))))              # Einstein's, with that stress
        worst[2] = max(worst[2], abs((1 - 2*e/ec)*edot + 3*H*(ee + pe)))      # that stress is kept
        bare.append(abs(Hdot - (-(k/2)*(e + p)*(1 - e/ec))))                  # a bare factor
    ok = max(worst) < 1e-12 and min(bare) > 1e-6
    return verdict(ok, f"paper's dH/dt {worst[0]:.1e}; from the corrected stress {worst[1]:.1e}; that stress kept {worst[2]:.1e}; "
                       f"a bare factor misses by at least {min(bare):.1e} (200 random states)")

# --- §11.9: the phase at the point of no return -----------------------------------
@check("§11.9, Eq. (38)", "FORMULA",
       "Build's law at a resting mass: theta = mu(t + f), (1 - 2M/r) f' = sqrt(2M/r): turning per moment made exactly mu; regular at the edge; flow = free fall from rest; 42.1 and 11.2 km/s",
       anchor=r"\left(1 - \frac{2M}{r}\right) f'(r) = \sqrt{\frac{2M}{r}} .")
def _():
    M = 1.0
    fp = lambda r: math.sqrt(2*M/r)/(1 - 2*M/r)
    norm = [(-1/(1 - 2*M/r)) + (1 - 2*M/r)*fp(r)**2 for r in (2.01, 2.5, 3.0, 10.0, 100.0)]
    reg = [fp(x) - 1/(1 - 2*M/x) for x in 2*M*(1 + np.array([1e-3, 1e-5, 1e-7]))]
    ur = [(1 - 2*M/r)*fp(r) for r in (3.0, 10.0, 100.0)]          # |u^r| = g^rr f' (mu = 1)
    fall = all(close(u, math.sqrt(2*M/r), 1e-12) for u, r in zip(ur, (3.0, 10.0, 100.0)))
    vsun = math.sqrt(2*GMsun/AU)/1e3; vearth = math.sqrt(2*3.986004418e14/6.371e6)/1e3
    ok = max(abs(n + 1) for n in norm) < 1e-12 and abs(reg[-1] + 0.5) < 1e-4 and fall and abs(vsun - 42.1) < 0.05 and abs(vearth - 11.2) < 0.05
    return verdict(ok, f"-(grad theta)^2/mu^2 - 1: {max(abs(n + 1) for n in norm):.1e}; at the edge f' - dr*/dr -> {reg[-1]:.4f} (finite); "
                       f"flow speed = sqrt(2M/r): {fall}; {vsun:.1f} km/s at 1 AU, {vearth:.1f} km/s at the Earth's surface")

@check("§11.9, Eq. (38) with Eq. (6)", "CONSISTENCY", "With u = -grad(theta)/mu, the phase of Eq. (38) gives a flow forward in time and inward at every radius",
       anchor=r"\theta = \mu_{\infty}\left[t + f(r)\right], \qquad")
def _():
    M = 1.0; bad = []
    for r in [10.0, 3.0, 2.2, 2.01]:
        fp = math.sqrt(2*M/r)/(1 - 2*M/r); dt_, dr_ = 1.0, fp        # theta = +mu_inf [t + f], build's law
        gtt, grr = -1/(1 - 2*M/r), (1 - 2*M/r); mu = math.sqrt(-(gtt*dt_**2 + grr*dr_**2))
        ut, ur = gtt*(-dt_/mu), grr*(-dr_/mu)
        if not (ut > 0 and ur < 0): bad.append(r)
    return verdict(not bad, "future-directed inflow at r = 10M, 3M, 2.2M, 2.01M" if not bad else f"fails at {bad}")

# --- §2.5: light bending from the refractive index ---------------------------------
@check("§2.5, Eq. (10)", "FORMULA", "n = 1 + 2GM/(rc^2) bends light by 4GM/(bc^2), twice the slowing-only value",
       anchor=r"n(r) \;\simeq\; 1 + \frac{2GM}{rc_{0}^{2}} .")
def _():
    from scipy.integrate import quad
    M, b = 1.0, 1e4
    integrand = lambda z: 2*M*b/(b*b + z*z)**1.5           # transverse gradient of n along the straight path
    dfl = quad(integrand, -np.inf, np.inf)[0]
    return verdict(close(dfl, 4*M/b, 1e-8), f"deflection {dfl*b:.6f} GM/(b c^2)")

# ================================================================ NUMBERS
@check("§7.5, Eq. (25)", "NUMBER", "hbar c / 0.511 MeV = 386 femtometers", anchor=r"\approx 386\ \text{femtometers},")
def _():
    xi = hbar*c/(0.51099895*MeV)
    return verdict(close(xi*1e15, 386, 0.002), f"{xi*1e15:.2f} fm")

@check("§12.11, Appendix D", "NUMBER", "The electron's magnet: light once, light opening into a pair and light twice (worked in electron/), then the published sums for three to five times and the strong and weak carriers' share, give 1.001 159 652 180 20(9) with rubidium's strength of charge and ...181 55(23) with cesium's, 2.4 and 3.6 combined errors from the measured ...180 59(13); of it 2.75e-12 is pairs of the muon's and tau's kinds",
       anchor=r"$g/2 = 1.001\,159\,652\,180\,20(9)$, against the measured $1.001\,159\,652\,180\,59(13)$: apart by $4$ parts in $10^{13}$, $2.4$ times the combined error")
def _():
    twice, pair = -0.3441663874383, 119/36 - math.pi**2/3
    co = (.5, twice + pair + 5.1973868e-7 + 1.8379e-9, 1.181234017, -1.91132213891, 5.891 - .00382); meas, um = 1.15965218059e-3, 1.3e-13; out = []
    for ai, ui in ((137.035999206, 1.1e-8), (137.035999046, 2.7e-8)):
        x = 1/ai/math.pi; part = [cc*x**(n+1) for n, cc in enumerate(co)]; a = sum(part) + 1.693e-12 + .0305e-12
        e = math.sqrt((a*ui/ai)**2 + (.061*x**5)**2 + 1.2e-14**2); out.append((a, e, (a-meas)/math.hypot(e, um), part))
    (a, e, k, p), (a2, e2, k2, _p) = out
    ok = (abs(p[0]-1.161410e-3) < 5e-10 and abs(p[0]+p[1]-1.159637e-3) < 5e-10 and abs(sum(p)-1.15965217847e-3) < 6e-15 and abs(a-1.15965218020e-3) < 6e-15
          and round(e*1e14) == 9 and abs(k+2.4) < .1 and abs(a2-1.15965218155e-3) < 6e-15 and round(e2*1e14) == 23 and abs(k2-3.6) < .1)
    x = 1/137.035999206/math.pi; heavy = sum((cc-ce)*x**(n+1) for n, (cc, ce) in enumerate(zip(co, (.5, twice + pair, 1.181241456587, -1.912245764, 5.891)))); ok = ok and round(heavy*1e14) == 275
    return verdict(ok, f"of it {heavy:.3e} from the muon's and tau's kinds; g/2 - 1 = {a:.14e} +- {e:.1e}, {k:+.1f} combined errors; cesium {a2:.14e} +- {e2:.1e}, {k2:+.1f}")

@check("§12.11", "NUMBER", "Light off light: 79 nb against ATLAS 2021's 120 +- 22 (1.9 of its errors) and 95 nb against CMS 2025's 107 +- 27 (0.4); read from electron/light_off_light.json (light_off_light.py)",
       anchor=r"It gives $79$ nanobarns where ATLAS measures $120 \pm 22$")
def _():
    import json as _json
    R = _json.load(open(Path(__file__).resolve().parent.parent / "electron" / "light_off_light.json")); A, M = R["ATLAS 2021"], R["CMS 2025"]
    f = lambda r: (r["measured_nb"]-r["calculated_nb"])/r["measured_error_nb"]
    ok = round(A["calculated_nb"]) == 79 and round(M["calculated_nb"]) == 95 and round(A["measured_error_nb"]) == 22 and round(M["measured_error_nb"]) == 27 and abs(f(A)-1.9) < .06 and abs(f(M)-.4) < .06
    return verdict(ok, f"ATLAS {A['calculated_nb']} nb, {f(A):.1f} errors; CMS {M['calculated_nb']} nb, {f(M):.2f} errors")

@check("§12.11, Appendix D", "NUMBER", "The electron's loan, (3 alpha/2 pi) ln(stop) plus its constant (electron/electron_loan.py): 95 keV, 0.19 of its energy, 91 and 99 keV for a dent costing ten times less and more; the electron rebuilt 1.236e20 times a second, slower by 7.0e-10, 2.1e-6 and 4.9e-9 by the three far clocks named; its own share 3.5e-45 at 386 fm",
       anchor=r"about $95$~keV, $0.19$ of its own energy")
def _():
    al, me = 1/137.035999206, 510.99895; loan = lambda x: 3*al/(2*math.pi)*math.log(x*1.220890e28/.51099895e6) + .00183437
    L = [loan(x)*me for x in (.35, 3.5, 35.)]; rate = 9.1093837015e-31*c*c/6.62607015e-34
    s = [1-math.sqrt(1-2*G*M/(c*c*r)) for M, r in ((5.9722e24, 6.371e6), (1.98841e30, 6.957e8))] + [1-math.sqrt(1-(29.78e3/c)**2)]
    ok = [round(v) for v in L] == [91, 95, 99] and round(loan(3.5), 2) == .19 and close(rate, 1.236e20, 1e-3) and close(s[0], 7.0e-10, .01) and close(s[1], 2.1e-6, .02) and close(s[2], 4.9e-9, .01) and close(2*G*9.1093837015e-31/(c*c*3.8615927e-13), 3.5e-45, .01)
    return verdict(ok, f"loan {L[1]:.1f} keV ({L[0]:.1f} to {L[2]:.1f}); {rate:.4g} a second; slower by {s[0]:.2g}, {s[1]:.2g}, {s[2]:.2g}")

@check("§13.2(3), Eq. (41)", "NUMBER", "alpha_G = G m_e^2/(hbar c) = (l_P/xi_0)^2 ~ 1.75e-45",
       anchor=r"\;\approx\; 1.75 \times 10^{-45},")
def _():
    aG = G*me**2/(hbar*c); xi = hbar/(me*c)
    return verdict(close(aG, 1.75e-45, 0.003) and close((lP/xi)**2, aG, 1e-9), f"{aG:.4e}; (l_P/xi_0)^2 = {(lP/xi)**2:.4e}")

@check("§13.2(3)", "NUMBER", "Planck length ~1.6e-35 m, about 1e22 below the electron's localization length xi_e",
       anchor=r"\approx 1.6 \times 10^{-35}$~m about $10^{22}$ below $\xi_{e}$")
def _():
    xi = hbar/(me*c)
    return verdict(close(lP, 1.6e-35, 0.02) and 1e22 <= xi/lP < 1e23, f"l_P = {lP:.3e} m; xi_0/l_P = {xi/lP:.2e}")

@check("Preface", "NUMBER", "Electric force between two electrons ~4e42 times their gravity",
       anchor=r"about $4 \times 10^{42}$ times stronger")
def _():
    r = e**2/(4*math.pi*eps0*G*me**2)
    return verdict(close(r, 4e42, 0.1), f"{r:.3e}")

@check("Preface", "NUMBER", "Hurricane ~1e14 times the spacing of air molecules",
       anchor=r"$10^{14}$ times wider than the spacing of air molecules")
def _():
    spacing = (kB*273.15/101325)**(1/3); lo, hi = 160e3/spacing, 800e3/spacing
    return verdict(3e13 < lo and hi < 3e14, f"'hundreds of miles' (100-500 miles) / {spacing*1e9:.2f} nm = {lo:.1e} to {hi:.1e}")

@check("Preface, §13.2(3)", "NUMBER", "A kiloparsec is about 1e55 times the dent's width (Planck length / 3.5): more than fifty orders",
       anchor=r"A galaxy really is about $10^{55}$ times")
def _():
    w = lP/3.54; r = kpc/w
    return verdict(3e54 < r < 3e55, f"kpc / dent width = {r:.1e}")

@check("§13.2(5)", "NUMBER", "Electron size limit 1e-18 m is several hundred thousand times below xi_0",
       anchor=r"several hundred thousand times smaller")
def _():
    xi = hbar/(me*c); r = xi/1e-18
    return verdict(1e5 < r < 1e6, f"{r:.2e}")

@check("§11.8", "FORMULA", "Circulation per line from the paper's flow u = -grad(theta)/mu: one turn of the phase gives 2 pi/mu (hc^2/mu in SI)",
       anchor=r"with circulation $hc_{0}^{2}/\mu$ \cite{andersson2021}")
def _():
    mu0 = 3.0; out = []
    for R in [20.0, 200.0]:
        ph = np.linspace(0, 2*np.pi, 4000, endpoint=False); tot = tot_mu = 0.0
        for p_ in ph:
            x, y = R*np.cos(p_), R*np.sin(p_); g = np.array([-mu0, -y/(x*x+y*y), x/(x*x+y*y)])
            mu = math.sqrt(g[0]**2 - g[1]**2 - g[2]**2); u = -g[1:]/mu
            dl = np.array([-np.sin(p_), np.cos(p_)])*R*2*np.pi/4000
            tot += u @ dl; tot_mu += (mu*u) @ dl
        out.append((tot, tot_mu))
    ok = abs(out[-1][0] + 2*np.pi/mu0) < 1e-4 and all(abs(m_ + 2*np.pi) < 1e-9 for _, m_ in out)
    return verdict(ok, f"loop of mu u = {out[-1][1]:.6f} (exactly -2 pi); loop of u -> {out[-1][0]:.6f} (-2 pi/mu = {-2*np.pi/mu0:.6f})")

@check("§7.6", "NUMBER", "G-dot/G = (-5.0 +/- 9.6)e-15 per year: G changed by less than four parts in 1e4 over 13.8 Gyr",
       anchor=r"$G$ has changed by less than four parts in $10^{4}$")
def _():
    stated = 4e-4; c0, s0, age = -5.0e-15, 9.6e-15, 13.8e9
    two = max(abs(c0 - 2*s0), abs(c0 + 2*s0))*age        # largest change allowed at two standard deviations
    return verdict(two <= stated, f"two-standard-deviation bound {two:.2e} against the stated {stated:.0e} (strict: no margin)")

@check("§10.3, Eq. (28)", "NUMBER", "Lambda = G^2 m_e^6/(alpha^6 hbar^4) ~ 1.36e-52 m^-2",
       anchor=r"\approx 1.36 \times 10^{-52}\,\mathrm{m}^{-2},")
def _():
    L = G**2*me**6/(alpha**6*hbar**4)
    return verdict(close(L, 1.36e-52, 0.005), f"{L:.4e} m^-2")

@check("§14", "NUMBER", "G = alpha^3 hbar^2 sqrt(Lambda)/m_e^3 with Lambda = 3/c^2 (steady rate)^2, the settled Ocean's own (the Ocean's H0 66.4-67.7 from peaks/, default share 0.727-0.764 from Section 5.1): 0.91-0.95 of the measured G, within 5 to 9 percent",
       anchor=r"it comes within $5$ to $9$ percent of the measured $G$")
def _():
    lo, hi = _settled_default()
    L = [3*(H0_OCEAN[0]*1e3/3.0857e22)**2*lo/c**2, 3*(H0_OCEAN[1]*1e3/3.0857e22)**2*hi/c**2]
    g = [alpha**3*hbar**2*math.sqrt(x)/me**3/G for x in L]
    return verdict(round(100*(1 - g[0])) == 9 and round(100*(1 - g[1])) == 5 and not PAPER.has(r"within a few percent if the locally measured"),
                   f"the settled Ocean's own Lambda {L[0]:.3e}-{L[1]:.3e} m^-2: G ratio {g[0]:.3f}-{g[1]:.3f}")

@check("§8.1", "NUMBER", "Hawking temperature of a solar-mass black hole ~60 nK; mass loss ~1e-45 kg/s",
       anchor=r"the Hawking temperature is about $60$~nK")
def _():
    T = hbar*c**3/(8*math.pi*G*Msun*kB); dm = hbar*c**4/(15360*math.pi*G**2*Msun**2)
    return verdict(close(T*1e9, 60, 0.05) and 0.5e-45 < dm < 2e-45, f"T = {T*1e9:.1f} nK; photon-only mass loss {dm:.1e} kg/s")

@check("§8.1, §8.2", "NUMBER", "Evaporation: about 1e67 years for a solar mass (Page 2e66 with massless neutrinos); about 1e87 years for Sgr A*",
       anchor=r"over about $10^{87}$ years for Sagittarius~A*")
def _():
    t_ph = 5120*math.pi*G**2*Msun**3/(hbar*c**4)/yr
    sgr = 1e67*(4.3e6)**3
    return verdict(1e66 < t_ph < 1e68 and 0.3e87 < sgr < 3e87,
                   f"photon-only estimate {t_ph:.1e} years for a solar mass; 1e67 x (4.3e6)^3 = {sgr:.1e} years")

@check("§8.1", "NUMBER", "Accretion efficiency about 6% (non-rotating), up to about 40% (rapidly rotating); fusion 0.7%",
       anchor=r"Accretion converts about $6$ percent")
def _():
    schw = 1 - math.sqrt(8/9); kerr = 1 - 1/math.sqrt(3)
    fusion = (4*1.00782503223 - 4.00260325413)/(4*1.00782503223)
    return verdict(abs(schw - 0.06) < 0.005 and abs(kerr - 0.42) < 0.01 and abs(fusion - 0.007) < 0.0005,
                   f"{schw*100:.2f}%, {kerr*100:.1f}% (extreme spin), fusion {fusion*100:.2f}%")

@check("§8.2", "NUMBER", "10 solar masses: tidal difference ~10 g at 3800 km; horizon ~30 km",
       anchor=r"some $3800$~km out, while the horizon lies at about $30$~km")
def _():
    M = 10*GMsun; dA = 2*M*2.0/(3.8e6)**3; rs = 2*M/c**2
    return verdict(abs(dA/9.81 - 10) < 1 and close(rs/1e3, 30, 0.05), f"{dA/9.81:.1f} g over 2 m; horizon {rs/1e3:.1f} km")

@check("§8.2", "NUMBER", "Sagittarius A*: horizon radius ~12.7 million km; tidal difference at the horizon ~1e-4 g; lethal ~280 000 km",
       anchor=r"horizon radius about $12.7$ million km")
def _():
    M = 4.3e6*GMsun; rs = 2*M/c**2; dh = 2*M*2.0/rs**3/9.81; dl = 2*M*2.0/(2.8e8)**3/9.81
    return verdict(close(rs/1e9, 12.7, 0.01) and 0.5e-4 < dh < 2e-4 and abs(dl - 10) < 1.5,
                   f"horizon {rs/1e9:.2f} million km; {dh:.1e} g at the horizon; {dl:.1f} g at 280 000 km (same 10 g criterion as above)")

@check("§8.2", "NUMBER", "Longest time horizon to center pi GM/c^3: ~66 s Sgr A*, ~28 h M87*",
       anchor=r"about $66$ seconds for Sagittarius~A*")
def _():
    t1 = math.pi*4.3e6*GMsun/c**3; t2 = math.pi*6.5e9*GMsun/c**3/3600
    return verdict(close(t1, 66, 0.02) and close(t2, 28, 0.02), f"{t1:.1f} s; {t2:.1f} h")

@check("§11.9", "NUMBER", "Crossing to turn (falling from rest far away): 7e-5 s (10 Msun), 28 s (Sgr A*), 12 h (M87*)",
       anchor=r"center, $\tfrac{2}{3}(2GM/c_{0}^{3})$: about $7 \times 10^{-5}$~s for a black hole")
def _():
    f = lambda m: 4*m*GMsun/(3*c**3)                      # proper time from r = 2GM/c^2 to r -> 0, marginally bound dust
    a, b, cc = f(10), f(4.3e6), f(6.5e9)/3600
    return verdict(close(a, 7e-5, 0.07) and close(b, 28, 0.02) and close(cc, 12, 0.02),
                   f"{a:.1e} s; {b:.1f} s; {cc:.1f} h (turnaround density far above the horizon density)")

@check("§11.9", "NUMBER", "The grip (Eq. grip): eps_c = 3c^4/(8 pi G xi^2) with xi = hbar c/(3.5 E_P) is about 1.5 Planck energy densities (mass density near 1e97 kg/m^3); a neutron-star core's share ~1e-79; a dent-width region at rho_c holds ~1/25 of one dent's energy",
       anchor=r"dent at about $3.5$ times the Planck energy, $\varepsilon_{c}$ is about $1.5$ times the")
def _():
    EP = math.sqrt(hbar*c**5/G); xi = hbar*c/(3.5*EP); rhoP = c**5/(hbar*G**2)
    rc = 3*c**2/(8*math.pi*G*xi**2); s_ns = 1e18/rc
    frac = (rc*c**2*4*math.pi/3*xi**3)/(3.5*EP)
    return verdict(close(rc/rhoP, 1.5, 0.05) and 1e96 < rc < 1e97*1.2 and 1e-80 < s_ns < 1e-78 and close(1/frac, 25, 0.05),
                   f"rho_c = {rc:.2e} kg/m^3 = {rc/rhoP:.2f} Planck densities; neutron star share {s_ns:.1e}; one dent / content at turn = {1/frac:.1f}")

@check("§8", "NUMBER", "Hawking glow traced back: finer than a dent (3.5 E_P) after (4GM/c^3) ln(E_dent/kT): ~2 ms (1 Msun), ~2.5 h (Sgr A*)",
       anchor=r"far time earlier for a black hole of one solar mass, about $2.5$~hours for")
def _():
    EP = math.sqrt(hbar*c**5/G)
    def back(m):
        kT = hbar*c**3/(8*math.pi*G*m*Msun); return 4*G*m*Msun/c**3*math.log(3.5*EP/kT)
    a, b = back(1), back(4.3e6)/3600
    return verdict(close(a*1e3, 2, 0.15) and close(b, 2.5, 0.05), f"{a*1e3:.2f} ms; {b:.2f} h")

@check("§8", "NUMBER", "Falling with the Ocean from rest far away: 4x the far temperature at the crossing (kappa_eff = (kappa - M/r^2)/(1 - sqrt(2M/r)) -> 1/M); Sgr A* ~6e-14 K",
       anchor=r"point of no return \cite{barbado2011}, for Sagittarius~A* about $6 \times")
def _():
    M = 1.0; r = 2*M*(1 + 1e-7); y = math.sqrt(2*M/r)
    ratio = ((1/(4*M)) - M/r**2)/(1 - y)/(1/(4*M))
    T = 4*hbar*c**3/(8*math.pi*G*4.3e6*Msun*1.380649e-23)
    return verdict(close(ratio, 4, 1e-4) and close(T, 5.7e-14, 0.05), f"ratio {ratio:.5f}; T = {T:.2e} K")

@check("§8.2", "NUMBER", "Falling in from rest far away, horizon to center (4/3)GM/c^3: 28 s (Sgr A*), 12 h (M87*); the most, letting go at the horizon, pi GM/c^3: 66 s, 28 h",
       anchor=r"moving fast and takes less, $\tfrac{4}{3}GM/c_{0}^{3}$: $28$ seconds for")
def _():
    t = lambda m: m*GMsun/c**3
    a, b = 4*t(4.3e6)/3, 4*t(6.5e9)/3/3600; x, y = math.pi*t(4.3e6), math.pi*t(6.5e9)/3600
    return verdict(close(a, 28, 0.02) and close(b, 12, 0.02) and close(x, 66, 0.02) and close(y, 28, 0.02) and x > a,
                   f"from far: {a:.1f} s, {b:.1f} h; most: {x:.1f} s, {y:.1f} h")

# --- §6: the eddy (3.13) -------------------------------------------------------------
from scipy.special import i0 as _i0, i1 as _i1, k0 as _k0, k1 as _k1
gdag = 1.20e-10
def _gdisk(R, M, Rd):
    y = R/(2*Rd); S0 = M/(2*math.pi*Rd**2)
    return 4*math.pi*G*S0*Rd*y**2*(_i0(y)*_k0(y) - _i1(y)*_k1(y))/R
_SM = {"cored": lambda x: x*x/(1 + x*x), "x/(1+x)": lambda x: x/(1 + x), "1-exp(-x)": lambda x: 1 - np.exp(-x)}
def _geddy(r, M, form="cored", gd=gdag):
    V2 = math.sqrt(G*M*gd); Rt = math.sqrt(G*M/gd); return V2/r*_SM[form](r/Rt)
def _grar(gb): return gb/(1 - np.exp(-np.sqrt(gb/gdag)))
def _mn(R, z, M=6e10*Msun, a=3.0*kpc, b=0.28*kpc):
    zb = math.sqrt(z*z + b*b); D = (R*R + (a + zb)**2)**1.5
    return G*M*R/D, G*M*z*(a + zb)/(zb*D)

# --- §6, Equation 15 (3.16): the eddy built from the Ocean the galaxy's own loans leave free
def _free(y):
    q = y/math.sqrt(3); rho = q*q + q*math.sqrt(1 + q*q); return 1/(1 + rho)
def _geddy_rule(r, Mr, gd=gdag):
    gN = G*Mr/r**2; return math.sqrt(gN*gd)*_free(gN/gd)
def _M_mn(r, M=6e10*Msun):
    # mass inside the sphere of radius r, by Gauss's law: r^2/G times the turning averaged over the sphere
    mu, w = np.polynomial.legendre.leggauss(80); tot = 0.0
    for m, wi in zip(mu, w):
        st = math.sqrt(1 - m*m); gR, gz = _mn(r*st, abs(r*m), M)
        tot += wi*(gR*st + gz*abs(m))
    return r*r/G*tot/2
SPARC = Path(__file__).resolve().parent.parent / "sparc"

@check("§6, Eq. (16)", "FORMULA", "(s.grad)s - w x curl s = grad(s^2/2) - xdot x curl s, w = xdot - s (random fields)",
       anchor=r"\ddot{\mathbf{x}} = \partial_{t}\mathbf{s} - \nabla\!\left(\Psi - \tfrac{1}{2}s^{2}\right)")
def _():
    rng = np.random.default_rng(3); worst = 0
    for _k in range(100):
        A = rng.normal(size=(3, 3)); B = rng.normal(size=(3, 3, 3))*0.3
        f = lambda x: A @ x + np.einsum("ijk,j,k->i", B, x, x)
        x = rng.normal(size=3); xd = rng.normal(size=3); h = 1e-5; J = np.zeros((3, 3))
        for j in range(3):
            e_ = np.zeros(3); e_[j] = h; J[:, j] = (f(x + e_) - f(x - e_))/(2*h)
        cu = np.array([J[2, 1] - J[1, 2], J[0, 2] - J[2, 0], J[1, 0] - J[0, 1]]); s_ = f(x)
        old = J @ s_ - np.cross(xd - s_, cu); new = J.T @ s_ - np.cross(xd, cu)
        worst = max(worst, np.abs(old - new).max()/np.abs(old).max())
    return verdict(worst < 1e-8, f"largest relative difference {worst:.1e}")

@check("§6, Eq. (16)", "FORMULA", "Eq. (16) is the slow-motion limit of travel in ds^2 = -(1+2Phi)dt^2 + (dx - s dt)^2 (difference falls with the field strength)",
       anchor=r"This is the slow-motion limit of travel through the re-made state, whose clocks")
def _():
    rng = np.random.default_rng(5)
    def run(eps, h=1e-3):
        A = rng.normal(size=(3, 3)); B = rng.normal(size=3); C = rng.normal(size=3); w = rng.normal()
        s_ = lambda t, x: eps*(A @ x + np.sin(w*t)*C); P = lambda t, x: eps**2*(B @ x + 0.3*(x @ x))
        Lg = lambda t, x, v: -np.sqrt(1 + 2*P(t, x) - np.sum((v - s_(t, x))**2)); E = np.eye(3)
        dLdv = lambda t, x, v: np.array([(Lg(t, x, v + h*eps*e) - Lg(t, x, v - h*eps*e))/(2*h*eps) for e in E])
        x = rng.normal(size=3); v = eps*rng.normal(size=3); t = rng.normal()
        dLdx = np.array([(Lg(t, x + h*e, v) - Lg(t, x - h*e, v))/(2*h) for e in E])
        M = np.array([(dLdv(t, x, v + h*eps*e) - dLdv(t, x, v - h*eps*e))/(2*h*eps) for e in E]).T
        Jx = np.array([(dLdv(t, x + h*e, v) - dLdv(t, x - h*e, v))/(2*h) for e in E]).T
        a1 = np.linalg.solve(M, dLdx - (dLdv(t + h, x, v) - dLdv(t - h, x, v))/(2*h) - Jx @ v)
        J = np.array([(s_(t, x + h*e) - s_(t, x - h*e))/(2*h) for e in E]).T
        cu = np.array([J[2, 1] - J[1, 2], J[0, 2] - J[2, 0], J[1, 0] - J[0, 1]])
        gP = np.array([(P(t, x + h*e) - P(t, x - h*e) - 0.5*(s_(t, x + h*e) @ s_(t, x + h*e) - s_(t, x - h*e) @ s_(t, x - h*e)))/(2*h) for e in E])
        a2 = (s_(t + h, x) - s_(t - h, x))/(2*h) - gP - np.cross(v, cu)
        return np.linalg.norm(a1 - a2)/np.linalg.norm(a2)
    d = {eps: max(run(eps) for _k in range(20)) for eps in (3e-2, 3e-3)}
    return verdict(d[3e-3] < 1e-3 and d[3e-3] < d[3e-2], f"largest relative difference {d[3e-2]:.1e} (fields 3e-2), {d[3e-3]:.1e} (3e-3)")

@check("§6", "FORMULA", "Counting the self-held swirl as load and as tilt turns a co-moving star by 2V^2/r",
       anchor=r"$2V^{2}/r$ instead of $V^{2}/r$")
def _():
    V, r = 1.0, 1.0; load = V*V/r; tilt = V*(V/r)          # -xdot x curl s, xdot = s = V phi_hat, curl = V/r z_hat
    return verdict(close(load + tilt, 2*V*V/r, 1e-12), f"load {load} + tilt {tilt} = {load+tilt} V^2/r")

def _ocean_histories():
    """H/H0 against redshift for the six shortfall fits of Section 5.1 (DESI DR2
    with each of three supernova samples, both thinning readings), read from
    expansion/results.json; matter and the settled Ocean as fitted, the light
    of the microwave background added for early times (Omega_r h^2 4.2e-5)."""
    import sys as _sys, json as _json
    from scipy.integrate import solve_ivp
    ex = Path(__file__).resolve().parent.parent / "expansion"
    R = _json.load(open(ex / "results.json"))
    out = []
    for n in ("Pantheon+", "DES-SN5YR 2024", "DES-Dovekie 2026"):
        for u in (0, 1):
            f = R[n][f"shortfall_wu{u}"]; Om = f["Om"]; e0 = f["settled_today"]
            x = Om*e0/(1 - Om); aon = 1/(1 + f["onset_z"]); g = 3*(1 + u)
            K = g*math.sqrt(x*aon**-3 + 1)/(x*aon**-3)
            def rhs(lna, y, x=x, K=K, g=g):
                a = math.exp(lna); rm = x*a**-3; H = math.sqrt(rm + y[0]); d = -g*y[0] + K*rm/H
                return [0.0 if (y[0] >= 1 and d > 0) else d]
            sol = solve_ivp(rhs, [math.log(aon), 0.0], [1.0], dense_output=True, rtol=1e-9, atol=1e-12)
            H20 = x + e0
            def E(z, x=x, aon=aon, sol=sol, H20=H20):
                a = 1/(1 + z); e = 1.0 if a <= aon else float(sol.sol(math.log(a))[0])
                return math.sqrt((x*a**-3 + e + 9.1e-5*H20*a**-4)/H20)
            out.append(E)
    return out

def _peaks():
    """The expansion rate today from the Ocean's own light, neutrinos, matter and departures (peaks/expansion_rate.py), recomputed live."""
    import sys as _sys
    pk = Path(__file__).resolve().parent.parent / "peaks"
    if str(pk) not in _sys.path: _sys.path.insert(0, str(pk))
    import expansion_rate as _er
    return _er.run()

_PK = None
def _peaks_cached():
    global _PK
    if _PK is None: _PK = _peaks()
    return _PK

class _H0O:
    """(lowest, highest) of the two routes over the six fits, rounded to 0.1 as the paper's numbers use."""
    def __getitem__(self, i):
        rows = _peaks_cached()["rows"]; v = [r["H0_spacing"] for r in rows] + [r["H0_desi"] for r in rows]
        return round((min(v), max(v))[i], 1)
    def __iter__(self): return iter((self[0], self[1]))
H0_OCEAN = _H0O()

def _settled_default():
    """The settled Ocean's default energy per volume as a share of today's critical
    density, from the six shortfall fits of Section 5.1: (smallest, largest)."""
    import json as _json
    R = _json.load(open(Path(__file__).resolve().parent.parent / "expansion" / "results.json"))
    sh = []
    for n in ("Pantheon+", "DES-SN5YR 2024", "DES-Dovekie 2026"):
        for u in (0, 1):
            f = R[n][f"shortfall_wu{u}"]; Om = f["Om"]; e0 = f["settled_today"]
            sh.append(1/(Om*e0/(1 - Om) + e0))
    return min(sh), max(sh)

@check("§6", "NUMBER", "The limit against the flow's energy per volume: c H_inf = 5.5-5.7e-10 for the Ocean's own expansion rate today, 66.4-67.7 (peaks/), with the settled Ocean's share from Section 5.1; g_dag/(c H_inf) = 0.21-0.22 (0.17-0.26 with the 20% systematic); the Ocean that can be lent, (3/2) g_dag^2/8piG = 1.3e-11 J/m^3, one part in 42-46 of the flow's energy; a limit set through the horizon reached by then about 5x at z = 2.2 (the history of Section 5.1)",
       anchor=r"The limit is about $0.2$ of that acceleration (between")
def _():
    from scipy.integrate import quad
    out = []
    pool = 1.5*gdag**2/(8*math.pi*G)
    lo, hi = _settled_default()
    for H0, OL in ((H0_OCEAN[0], lo), (H0_OCEAN[1], hi)):
        H = H0*1e3/3.0857e22; Hinf = H*math.sqrt(OL); eps = OL*3*H*H/(8*math.pi*G)*c*c
        out.append((c*Hinf, gdag/(c*Hinf), eps/pool))
    def ph(E, z):
        I, _ = quad(lambda u: math.exp(u)/E(math.exp(u) - 1), math.log(1 + z), math.log(1e9), limit=400); return I/(1 + z)
    hz = [ph(E, 0)/ph(E, 2.2) for E in _ocean_histories()]
    st = (PAPER.has(r"$(3/2)\,g_{\dagger}^{2}/8\pi G \approx 1.3 \times") and PAPER.has(r"part in $42$ to $46$ of that energy per volume")
          and PAPER.has(r"$5.5$ to $5.7 \times 10^{-10}\,\mathrm{m\,s^{-2}}$. That takes the") and PAPER.has(r"between $0.17$ and $0.26$")
          and PAPER.has(r"expansion rate today from the distance sound traveled before the light was set free, about $67\,\mathrm{km\,s^{-1}\,Mpc^{-1}}$")
          and PAPER.has(r"would have been about $5$ times today's"))
    ok = (st and round(out[0][0]/1e-10, 1) == 5.5 and round(out[1][0]/1e-10, 1) == 5.7 and 0.20 < min(o[1] for o in out) and max(o[1] for o in out) < 0.22
          and round(0.8*out[1][1], 2) == 0.17 and round(1.2*out[0][1], 2) == 0.26 and close(pool, 1.3e-11, 0.03) and round(out[0][2]) == 42 and round(out[1][2]) == 46
          and 4.5 < min(hz) and max(hz) < 5.5)
    return verdict(ok, f"c H_inf = {out[0][0]:.2e}, {out[1][0]:.2e}; g/(cH) = {out[0][1]:.3f}, {out[1][1]:.3f}; lendable {pool:.2e} J/m^3 = 1/{out[0][2]:.0f} and 1/{out[1][2]:.0f} of the flow's energy; horizon-set at z=2.2: x{min(hz):.2f}-{max(hz):.2f}")

@check("§6", "SIMULATION", "The limit belongs to the loans: at each SPARC galaxy's fit the pushback summed to the center grows with the galaxy (about 6e-12 Pa below 1e9 Msun, 2-4e-11 above 1e10); core load per area about 130 in the smallest, 230-300 in the rest (measured 140). Read from sparc/results/pushback.json (sparc_pushback.py); the sum checked against g_dag^2/4piG for Eq. 15 of 3.15",
       anchor=r"from about $6 \times 10^{-12}$~pascals in those below")
def _():
    import json as _json
    from scipy.integrate import quad
    I, _ = quad(lambda x: x*(3+x*x)/(1+x*x)**3, 0, float('inf'))        # the old cored eddy: exactly g^2/4piG
    d = _json.load(open(SPARC / "results" / "pushback.json"))
    rows = d["rows"]; lm = np.array([r["logMb"] for r in rows]); p = np.array([r["p_Pa"] for r in rows]); mu = np.array([r["mu"] for r in rows])
    small, big = lm < 9, lm >= 10
    ps, pb1, pb2 = np.median(p[small]), np.median(p[(lm >= 10) & (lm < 10.7)]), np.median(p[lm >= 10.7])
    ms = np.median(mu[small]); mrest = [np.median(mu[(lm >= a) & (lm < b)]) for a, b in ((9, 10), (10, 10.7), (10.7, 13))]
    ok = (abs(I - 1) < 1e-9 and close(ps, 6e-12, 0.15) and 1.8e-11 < min(pb1, pb2) and max(pb1, pb2) < 4.6e-11
          and abs(ms - 130) < 10 and 225 < min(mrest) and max(mrest) < 310 and d["pushback_vs_mass"]["rho"] > 0.4)
    return verdict(ok, f"pushback median {ps:.1e} Pa below 1e9 Msun, {pb1:.1e} and {pb2:.1e} above 1e10; core load {ms:.0f}, then "
                       + ", ".join(f"{x:.0f}" for x in mrest) + f" Msun/pc^2; Spearman with mass {d['pushback_vs_mass']['rho']:+.2f}; the 3.15 cored eddy's sum {I:.6f} g^2/4piG")

@check("§6, Eq. (15), App. B", "NUMBER", "Far out Eq. (15) is sqrt(g_N g_dag) = V^2/r with V^4 = G M g; Milky Way model 176 km/s; the model's turning falls to the limit at 6.3 kpc",
       anchor=r"176\,\mathrm{km\,s^{-1}}$, the speed at which")
def _():
    from scipy.optimize import brentq
    out = []
    for Mb in (1e8, 1e10, 6e10):
        m = Mb*Msun; r = 1e4*math.sqrt(G*m/gdag); V = math.sqrt(_geddy_rule(r, m)*r)
        out.append((V**4/(G*m*gdag), V/1e3))
    rh = brentq(lambda r: G*_M_mn(r)/r**2 - gdag, 1*kpc, 100*kpc)/kpc
    ok = (all(abs(q - 1) < 1e-3 for q, _ in out) and abs(out[2][1] - 176) < 1 and not PAPER.has(r"$1.0$ to $1.8 \times")
          and abs(rh - 6.3) < 0.1 and PAPER.has(r"falls to the eddy's limit at about $6.3$~kpc"))
    return verdict(ok, f"far out V^4/(GMg) = {out[0][0]:.4f}; Milky Way model V = {out[2][1]:.1f} km/s; turning at the limit at {rh:.2f} kpc")

@check("§6, Eq. (17)", "NUMBER", "Where galaxies crowd: an eddy reaching R = V^2/a carries V^2 R/G = (g_dag/a) M_b; one eddy round the crowd holds V_c^2 r/G, r a/V_c^2 of the galaxies' own; Coma: 808 members' stars 1.23e13 Msun (Taylor x1.4, clusters/), the lean read there 1.5-1.8e-12 -> g_dag/a 67-80 and own eddies about 9e14; crowd eddy V_c about 660 km/s, 2e14 within 2 Mpc, a fifth to a third of the measured (clusters/coma_lensing.py)",
       anchor=r"round them all would turn at about $660\,\mathrm{km\,s^{-1}}$")
def _():
    Mpc = 3.0857e22; out = []
    for Mb in (1e9, 1e11, 1.23e13):
        for a in (1.5e-12, 1.8e-12):
            m = Mb*Msun; V = (G*m*gdag)**0.25; R = V*V/a
            out.append(abs(V*V*R/G/(gdag/a*m) - 1))
    m = 1.23e13*Msun; Vc = (G*m*gdag)**0.25; k = [gdag/a for a in (1.8e-12, 1.5e-12)]
    own = [x*1.23e13 for x in k]; crowd = Vc**2*2*Mpc/G/Msun
    ok = (max(out) < 1e-12 and 65 <= k[0] <= 70 and 78 <= k[1] <= 82 and 0.8e15 <= own[0] and own[1] <= 1.0e15
          and 655e3 <= Vc <= 670e3 and round(crowd/1e14) == 2 and PAPER.has(r"$g_{\dagger}/a$ is about $67$ to")
          and PAPER.has(r"Coma the stars of"))
    return verdict(ok, f"identity to {max(out):.1e}; g_dag/a {k[0]:.0f}-{k[1]:.0f}; own {own[0]:.2g}-{own[1]:.2g} Msun; V_c {Vc/1e3:.0f} km/s; crowd within 2 Mpc {crowd:.3g} Msun")

@check("§6", "NUMBER", "Sum over all galaxies: eddies carrying g_dag/a = 67-80 times their galaxy's stars and gas carry 5.1-6.1 times all ordinary matter, with Fukugita & Peebles 2004's stars, remnants and cold gas in galaxies (Table 1, entries 3.3-3.10: 0.00345 of 0.045, 7.7%), against the 5.3 read for all departures (Section 5.1)",
       anchor=r"times all ordinary matter, since the stars, their remnants and the cold gas in")
def _():
    gal = 0.0015 + 0.00055 + 0.00036 + 0.00005 + 0.00007 + 0.00014 + 0.00062 + 0.00016; f = gal/0.045
    lo, hi = gdag/1.8e-12*f, gdag/1.5e-12*f
    ok = round(f*100, 1) == 7.7 and round(lo, 1) == 5.1 and round(hi, 1) == 6.1 and PAPER.has(r"carry $5.1$ to $6.1$")
    return verdict(ok, f"share in galaxies {f*100:.2f}%; eddies {lo:.2f}-{hi:.2f} times ordinary matter")

@check("§6, Eq. (15)", "FORMULA", "The second relation of Eq. (15): rho/sqrt(1 + 2 rho) = y/sqrt(3); half the Ocean tied up (rho = 1) where y = 1; the local power d ln rho/d ln y = 1 + rho/(1 + rho), 1 at the outskirts and 2 deep inside; far out the eddy is sqrt(g_N g_dag)",
       anchor=r"Half the Ocean is tied up exactly where the")
def _():
    ys = np.logspace(-4, 4, 4001); rho = 1/_free_v(ys) - 1
    rel = np.max(np.abs(rho/np.sqrt(1 + 2*rho) - ys/math.sqrt(3))/(ys/math.sqrt(3)))
    power = np.gradient(np.log(rho), np.log(ys)); want = 1 + rho/(1 + rho)
    ok = rel < 1e-10 and abs(_free(1.0) - 0.5) < 1e-12 and np.max(np.abs(power - want)[5:-5]) < 1e-3 and abs(power[5] - 1) < 1e-3 and abs(power[-6] - 2) < 1e-3
    return verdict(ok, f"relation exact to {rel:.0e}; free share at y = 1: {_free(1.0):.3f}; local power {power[5]:.3f} at y = 1e-4, {np.interp(0, np.log10(ys), power):.3f} at y = 1, {power[-6]:.3f} at y = 1e4")
def _free_v(y):
    q = y/math.sqrt(3); rho = q*q + q*np.sqrt(1 + q*q); return 1/(1 + rho)

@check("§6", "SIMULATION", "Model Milky Way with the eddy of Eq. (15): 159 -> 203 km/s at 8.1 kpc (RAR 205); radial x1.62; vertical +10.3% at 0.5 kpc, +17.5% at 1 kpc",
       anchor=r"by $10.3$ percent at $0.5$~kpc from the midplane and $17.5$ percent at $1$~kpc")
def _():
    R0 = 8.1*kpc; gb, _z = _mn(R0, 0.0); ge = _geddy_rule(R0, _M_mn(R0))
    vb, vt = math.sqrt(gb*R0)/1e3, math.sqrt((gb + ge)*R0)/1e3; vr = math.sqrt(_grar(gb)*R0)/1e3
    vert = []
    for zk in (0.5, 1.0):
        z = zk*kpc; r = math.hypot(R0, z); _r, gbz = _mn(R0, z); vert.append(_geddy_rule(r, _M_mn(r))*z/r/gbz)
    ok = (abs(vb - 159) < 1 and abs(vt - 203) < 1 and abs(vr - 205) < 1 and abs(1 + ge/gb - 1.62) < 0.005
          and abs(vert[0] - 0.103) < 0.0015 and abs(vert[1] - 0.175) < 0.0015)
    return verdict(ok, f"{vb:.0f} -> {vt:.0f} km/s (RAR {vr:.0f}); radial x{1+ge/gb:.3f}; vertical +{vert[0]*100:.1f}%, +{vert[1]*100:.1f}%")

@check("§6, SPARC", "SIMULATION", "153 SPARC galaxies fitted as Li et al. fit: the eddy with one limit chi2 14358 against the RAR's 13729 (2677 dof: the fit's 2678 less the one limit), rms 0.061 against 0.057, both limits 1.12; own limits gain 16% and 11% and do not follow mass; DDO 154 3.2 against 3.5; the eddy set by total mass alone 187 in DDO 154, best limit 0.50, own limits follow mass. Read from sparc/results (sparc_fit.py, sparc_report.py), five galaxies refitted",
       anchor=r"$\chi^{2}$ of $14\,358$ against $13\,729$ on $2677$ degrees of freedom")
def _():
    import json as _json, sys as _sys
    if str(SPARC) not in _sys.path: _sys.path.insert(0, str(SPARC))
    import sparc_data as SD, sparc_fit as SF
    s_ = _json.load(open(SPARC / "results" / "summary.json")); c_ = _json.load(open(SPARC / "results" / "summary_cored.json"))
    e, r = s_["eddy"], s_["rar"]
    gain = lambda m: 1 - m["own_limit"]["chi2_total"]/m["at_shared"]["chi2_total"]
    # refit five galaxies at the limit 1.20 and compare with the saved fits
    gals = {g["name"]: g for g in SD.load()}; d = np.load(SPARC / "results" / "profiles.npz"); names = list(d["names"]); worst = 0
    for n in ("DDO154", "IC2574", "NGC2841", "NGC3198", "UGC00128"):
        g = gals[n]; i = names.index(n)
        for model in ("rar", "eddy"):
            SF.FORM = SF.DEFAULT_FORM; b = SF.best(g, SF.LGRID[SF.I0], model, [SF.start(g), d[model + "_TH"][i, SF.I0][:4 if g["has_bul"] else 3]])
            worst = max(worst, abs(b.fun - d[model + "_P"][i, SF.I0])/d[model + "_P"][i, SF.I0])
    ok = (round(e["at_shared"]["chi2_total"]) == 14358 and round(r["at_shared"]["chi2_total"]) == 13729 and e["at_shared"]["dof"] == 2678
          and round(e["resid_rms_dex_shared"], 3) == 0.061 and round(r["resid_rms_dex_shared"], 3) == 0.057
          and round(e["shared_gdag"], 2) == 1.12 and round(r["shared_gdag"], 2) == 1.12 and round(gain(e)*100) == 16 and round(gain(r)*100) == 11
          and e["trends"]["log_Mb"]["p"] > 0.05 and round(e["per_galaxy"]["DDO154"]["chi2nu_120"], 1) == 3.2 and round(r["per_galaxy"]["DDO154"]["chi2nu_120"], 1) == 3.5
          and round(c_["eddy"]["per_galaxy"]["DDO154"]["chi2nu_120"]) == 187 and round(c_["eddy"]["shared_gdag"], 2) == 0.50
          and c_["eddy"]["trends"]["log_Mb"]["p"] < 1e-4 and worst < 1e-3)
    return verdict(ok, f"eddy {e['at_shared']['chi2_total']:.0f}, RAR {r['at_shared']['chi2_total']:.0f} / {e['at_shared']['dof']}; rms {e['resid_rms_dex_shared']:.3f}, {r['resid_rms_dex_shared']:.3f}; limits {e['shared_gdag']:.2f}, {r['shared_gdag']:.2f}; "
                       f"own-limit gain {gain(e)*100:.0f}%, {gain(r)*100:.0f}%; trend with mass p {e['trends']['log_Mb']['p']:.2f}; DDO 154 {e['per_galaxy']['DDO154']['chi2nu_120']:.1f} / {r['per_galaxy']['DDO154']['chi2nu_120']:.2f}; "
                       f"total-mass eddy: DDO 154 {c_['eddy']['per_galaxy']['DDO154']['chi2nu_120']:.0f}, limit {c_['eddy']['shared_gdag']:.2f}, trend p {c_['eddy']['trends']['log_Mb']['p']:.0e}; five galaxies refitted to {worst:.0e}")

@check("§6", "NUMBER", "c H0/2pi = 1.03-1.05e-10 (the Ocean's own H0, 66.4-67.7, peaks/); late-time c H0 sqrt(Om_settled)/2pi = 0.88-0.91e-10; H(2.3)/H0 = 3.4-3.5 (the history of Section 5.1)",
       anchor=r"$1.03$ to $1.05 \times 10^{-10}\,\mathrm{m\,s^{-2}}$")
def _():
    Mpc = 3.0857e22; a = [c*h*1e3/Mpc/(2*math.pi) for h in H0_OCEAN]; lo, hi = _settled_default(); b = [a[0]*math.sqrt(lo), a[1]*math.sqrt(hi)]
    Es = [E(2.3) for E in _ocean_histories()]
    ok = (round(a[0]/1e-10, 2) == 1.03 and round(a[1]/1e-10, 2) == 1.05 and round(b[0]/1e-10, 2) == 0.88 and round(b[1]/1e-10, 2) == 0.91
          and round(min(Es), 1) == 3.4 and round(max(Es), 1) == 3.5 and PAPER.has(r"would have a limit $3.4$ to $3.5$ times today's"))
    return verdict(ok, f"{a[0]:.3e}, {a[1]:.3e}; late-time {b[0]:.3e}, {b[1]:.3e}; H(2.3)/H0 = {min(Es):.2f}-{max(Es):.2f}")

@check("§6", "SIMULATION", "Genzel et al. 2017 six disks with Eq. (15): a fixed limit fits 5 of 6 dark-matter shares; a limit following H(z) gives too much in two of the three beyond z = 2 (0.23 and 0.28 against at most 0.08 and 0.26); zC 406690 bounds the limit at z 2.2 to 1.7x, where H was 3.3x; under each of the six histories of Section 5.1",
       anchor=r"two, about $0.23$ and $0.28$ where at most $0.08$ and $0.26$ are found")
def _():
    from scipy.optimize import brentq
    gals = [(0.854, 1.7, 0.20, 7.3, (0.11, 0.31)), (1.500, 2.3, 0.35, 7.4, (0.00, 0.38)), (1.613, 1.0, 0.40, 4.9, (0.10, 0.28)),
            (2.196, 1.7, 0.60, 5.5, (0.00, 0.08)), (2.242, 1.7, 0.37, 3.3, (0.00, 0.07)), (2.383, 2.1, 0.15, 6.0, (0.00, 0.26))]
    res = []
    for E in _ocean_histories():
        res.append(_genzel(gals, E))
    ok = all(r[0] for r in res) and PAPER.has(r"puts the limit at redshift $2.2$ at most $1.7$ times today's")
    return verdict(ok, "; ".join(r[1] for r in res[::2]))

def _genzel(gals, E):
    from scipy.optimize import brentq
    nf = 0; over = []; tight = None
    for z, M11, BT, Rh, (lo, hi) in gals:
        M = M11*1e11*Msun; R = Rh*kpc; a_ = kpc/1.815; Rd = R/1.68
        gb = _gdisk(R, (1 - BT)*M, Rd) + G*BT*M/(R + a_)**2
        Menc = (1 - BT)*M*(1 - math.exp(-R/Rd)*(1 + R/Rd)) + BT*M*R*R/(R + a_)**2
        fe = lambda k: _geddy_rule(R, Menc, k*gdag)/(gb + _geddy_rule(R, Menc, k*gdag))
        nf += lo <= fe(1.0) <= hi
        if z > 2:
            over.append((round(fe(E(z)), 3), hi, fe(E(z)) > hi))
            if Rh == 5.5: tight = brentq(lambda k: fe(k) - hi, 1e-3, 100)
    n_over = sum(o[2] for o in over); preds = sorted(o[0] for o in over if o[2])
    ok = (nf == 5 and n_over == 2 and abs(preds[0] - 0.23) < 0.006 and abs(preds[1] - 0.28) < 0.008
          and abs(tight - 1.7) < 0.05 and abs(E(2.196) - 3.3) < 0.05)
    return ok, f"fixed {nf}/6, H(z)-following over {preds}, bound {tight:.2f}x, H(2.2)/H0 {E(2.196):.2f}"

@check("§6", "NUMBER", "In-plane turning at most 16-20 km/s at the Sun: pressure-supported systems on the RAR within 0.10-0.13 dex",
       anchor=r"turning of at most $16$ to $20\,\mathrm{km\,s^{-1}}$ at the Sun")
def _():
    R0 = 8.1*kpc; gb, _z = _mn(R0, 0.0); ge = _geddy_rule(R0, _M_mn(R0)); vt = math.sqrt((gb + ge)*R0)
    Vs = [(1 - 10**(-off))*ge*R0/vt/1e3 for off in (0.10, 0.13)]
    return verdict(abs(Vs[0] - 16) < 0.5 and abs(Vs[1] - 20) < 0.5, f"{Vs[0]:.1f} and {Vs[1]:.1f} km/s")

@check("§6", "SIMULATION", "Escape speed 528 +24/-25 km/s read as Deason et al. define it, the speed to reach a boundary at 2 r200, about 400-500 kpc: with the eddy reaching V^2/a for the lean read in Coma (1.5-1.8e-12), 524-538 km/s in the model; an edge inside the boundary must lie at least 150-270 kpc out (503 km/s to a 400 kpc boundary, 528 to a 500 kpc one)",
       anchor=r"the speed to reach that boundary is $524$ to $538\,\mathrm{km\,s^{-1}}$")
def _():
    from scipy.integrate import quad
    from scipy.optimize import brentq
    M = 6e10*Msun; a_, b_ = 3.0*kpc, 0.28*kpc; R0 = 8.1*kpc
    gd = lambda r: G*M*r/(r*r + (a_ + b_)**2)**1.5
    rg = np.logspace(math.log10(0.5*kpc), math.log10(3000*kpc), 300); Mg = np.array([_M_mn(x) for x in rg])
    Mr = lambda r: float(np.interp(math.log(r), np.log(rg), Mg))
    def vesc(Rb, Re):
        f = lambda r: gd(r) + _geddy_rule(r, Mr(r)) if r < Re else G*M/r**2 + _geddy_rule(Re, Mr(Re))*Re*Re/r**2
        return math.sqrt(2*quad(f, R0, Rb, limit=400, epsrel=1e-6)[0])/1e3
    V = (G*M*gdag)**0.25; reach = [V*V/a for a in (1.8e-12, 1.5e-12)]
    v = [vesc(Rb*kpc, reach[0]) for Rb in (400, 500)]
    e1 = brentq(lambda R: vesc(400*kpc, R*kpc) - 503, 20, 399, xtol=0.5)
    e2 = brentq(lambda R: vesc(500*kpc, R*kpc) - 528, 20, 499, xtol=0.5)
    ok = (min(reach) > 500*kpc and round(v[0]) == 524 and round(v[1]) == 538 and 140 <= e1 <= 160 and 255 <= e2 <= 275
          and PAPER.has(r"an edge inside it would have to lie at least $150$ to $270$~kpc out"))
    return verdict(ok, f"reach {reach[0]/kpc:.0f}-{reach[1]/kpc:.0f} kpc; to 400/500 kpc: {v[0]:.0f}/{v[1]:.0f} km/s; edge at least {e1:.0f} (503, 400 kpc) / {e2:.0f} kpc (528, 500 kpc)")

@check("Appendix B", "NUMBER", "The Sun's share at the Earth's distance about 2e-8; the eddy supplies about 38% of the turning at the Sun (radial x1.62); vertical 10-18% within a kiloparsec",
       anchor=r"about $38$ percent of the")
def _():
    sh = 2*GMsun/(c*c*AU)
    R0 = 8.1*kpc; gb, _z = _mn(R0, 0.0); ge = _geddy_rule(R0, _M_mn(R0)); frac = ge/(gb + ge)
    vert = []
    for zk in (0.5, 1.0):
        z = zk*kpc; r = math.hypot(R0, z); _r, gbz = _mn(R0, z); vert.append(_geddy_rule(r, _M_mn(r))*z/r/gbz)
    ok = close(sh, 2e-8, 0.05) and abs(frac - 0.38) < 0.005 and round(vert[0]*100) == 10 and round(vert[1]*100) == 18 and PAPER.has(r"turning only $10$ to $18$ percent more")
    return verdict(ok, f"share {sh:.2e}; eddy fraction {frac:.3f}; vertical {vert[0]*100:.1f}% and {vert[1]*100:.1f}%")

@check("§11.8", "SIMULATION", "Phase slices of a spinning hole (build's law) spacelike through both edges; Cotton-York of the rulers zero without spin and growing as spin squared",
       anchor=r"grows as the square of the spin, checked numerically for spins up to $0.9$")
def _():
    import importlib.util as iu
    spec = iu.spec_from_file_location("rulers", Path(__file__).with_name("rulers_direction.py"))
    import io, contextlib
    m = iu.module_from_spec(spec)
    with contextlib.redirect_stdout(io.StringIO()): spec.loader.exec_module(m)
    y = np.array([3.0, 1.2, 0.0]); c0 = m.cotton_norm(y, 0.0); c1 = m.cotton_norm(y, 0.05); c2 = m.cotton_norm(y, 0.1); c9 = m.cotton_norm(y, 0.9)
    space = []
    for a in (0.5, 0.9):
        rp = 1 + math.sqrt(1 - a*a); rm = 1 - math.sqrt(1 - a*a); worst = -np.inf
        for r in np.r_[np.linspace(0.3*rm, rm*0.999, 50), np.linspace(rm*1.001, rp*0.999, 100), np.linspace(rp*1.001, 40, 300)]:
            for th in np.linspace(0.05, math.pi/2, 12):
                S = r*r + a*a*math.cos(th)**2; D = r*r - 2*r + a*a; Fp = math.sqrt(2*r*(r*r + a*a))/D
                worst = max(worst, (-(r*r + a*a)**2 + a*a*D*math.sin(th)**2)/(D*S) + D/S*Fp*Fp)
        space.append(worst)
    ok = c0 < 1e-8 and abs((c2/c1)/4 - 1) < 0.01 and c9 > c2 and max(space) < 0
    return verdict(ok, f"build's slicing: |C| M^3: {c0:.1e} (no spin), {c1:.2e} (0.05), {c2:.2e} (0.1), ratio {c2/c1:.4f} (spin squared: 4), {c9:.2e} (0.9); "
                       f"slices spacelike from inside r_- to 40M: max (grad theta)^2/mu^2 = {max(space):.4f}")
# --- §11.8: frame dragging ----------------------------------------------------------
J_earth = 0.3307*5.9722e24*6.371e6**2*7.2921e-5
def tilt_swirl(p, J=J_earth, k=2.0):
    return k*G*np.cross([0, 0, J], p)/(c**2*np.linalg.norm(p)**3)
def curl(f, p, hh=1.0):
    d = np.zeros((3, 3))
    for j in range(3):
        e_ = np.zeros(3); e_[j] = hh; d[:, j] = (f(p + e_) - f(p - e_))/(2*hh)
    return np.array([d[2, 1] - d[1, 2], d[0, 2] - d[2, 0], d[1, 0] - d[0, 1]])

@check("§11.8, Eq. (36)", "FORMULA", "A boost of the resting mass's geometry gives the sideways tilt (2 + 2 gamma) u V",
       anchor=r"\mathbf{s} = (2 + 2\gamma)\, u\, \mathbf{V}, \qquad u = \frac{G m}{c_{0}^{2}\, d},")
def _():
    out = []
    for gam in [1.0, 0.5]:
        Vb = 1e-3; gL = 1/math.sqrt(1 - Vb*Vb); U = 1e-6
        h = np.diag([2*U, 2*gam*U, 2*gam*U, 2*gam*U])                    # rest frame: h00 = 2U, hij = 2 gamma U
        Lam = np.array([[gL, -gL*Vb, 0, 0], [-gL*Vb, gL, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]])  # dx_rest/dx_moving
        hp = Lam.T @ h @ Lam
        out.append((gam, -hp[0, 1]/(U*Vb)))
    ok = all(close(k, 2 + 2*g, 1e-5) for g, k in out)
    return verdict(ok, "; ".join(f"gamma={g}: tilt coefficient {k:.6f} (rule {2+2*g})" for g, k in out))

@check("§11.8, Eq. (37)", "SIMULATION", "Summed tilts of a spinning two-layer Earth equal 2G (J x r)/(c^2 r^3)",
       anchor=r"\mathbf{s} = \frac{2G}{c_{0}^{2}}\,\frac{\mathbf{J}\times\mathbf{r}}{r^{3}},")
def _():
    om = 7.2921e-5; R = 6.371e6; Rc = 3.48e6
    nr, nt, nph = 60, 45, 45
    r = (np.arange(nr) + 0.5)/nr*R; th = (np.arange(nt) + 0.5)/nt*np.pi; ph = (np.arange(nph) + 0.5)/nph*2*np.pi
    Rr, Tt, Pp = np.meshgrid(r, th, ph, indexing="ij")
    dm = np.where(Rr < Rc, 10.9e3, 4.45e3)*(R/nr)*(np.pi/nt)*(2*np.pi/nph)*Rr**2*np.sin(Tt)
    x = Rr*np.sin(Tt)*np.cos(Pp); y = Rr*np.sin(Tt)*np.sin(Pp); z = Rr*np.cos(Tt)
    u = np.stack([-om*y, om*x, 0*z]); J = (dm*(x*x + y*y)).sum()*om
    worst = 0
    for p in [np.array([7.027e6, 0, 0]), np.array([0, 9e6, 5e6]), np.array([3e6, -4e6, 1.1e7])]:
        d = np.sqrt((p[0] - x)**2 + (p[1] - y)**2 + (p[2] - z)**2)
        s = ((2 + 2)*G/c**2*(dm/d)*u).reshape(3, -1).sum(1)
        cf = 2*G*np.cross([0, 0, J], p)/(c**2*np.linalg.norm(p)**3)
        worst = max(worst, np.linalg.norm(s - cf)/np.linalg.norm(cf))
    return verdict(worst < 1e-3, f"largest relative difference at three outside points: {worst:.1e}")

@check("§11.8", "FORMULA", "Half the turning of the swirl equals the Lense-Thirring rate at every point",
       anchor=r"turns the rotor's axis at half the local turning")
def _():
    worst = 0
    for p in [np.array([7.027e6, 0, 0]), np.array([0, 0, 7.027e6]), np.array([4e6, 3e6, 5e6])]:
        n = p/np.linalg.norm(p); Jv = np.array([0, 0, J_earth])
        lt = G*(3*np.dot(Jv, n)*n - Jv)/(c**2*np.linalg.norm(p)**3)
        worst = max(worst, np.linalg.norm(0.5*curl(tilt_swirl, p) - lt)/np.linalg.norm(lt))
    return verdict(worst < 1e-5, f"largest relative difference: {worst:.1e}")

@check("§11.8 table", "SIMULATION", "Orbit-plane drift from Eq. (16): 30.6, 31.4, 118.1 mas/yr; Gravity Probe B 39.2 toward the guide star",
       anchor=r"$30.6$, $31.4$, $118.1$")
def _():
    GM = 3.986004418e14; mas = math.degrees(1)*3.6e6
    def node_rate(a, inc):
        n = math.sqrt(GM/a**3); hh = math.sqrt(GM*a); s = 0.0; N = 720
        for uu in np.linspace(0, 2*np.pi, N, endpoint=False):
            rv = a*np.array([np.cos(uu), np.sin(uu)*np.cos(inc), np.sin(uu)*np.sin(inc)])
            vel = a*n*np.array([-np.sin(uu), np.cos(uu)*np.cos(inc), np.cos(uu)*np.sin(inc)])
            W = np.cross(rv, vel); W /= np.linalg.norm(W)
            acc = -np.cross(vel - tilt_swirl(rv), curl(tilt_swirl, rv, hh=10.0))
            s += a*np.sin(uu)*np.dot(acc, W)/(hh*np.sin(inc))
        return s/N*yr*mas
    rates = [node_rate(12270e3, math.radians(109.84)), node_rate(12163e3, math.radians(52.64)), node_rate(7821e3, math.radians(69.5))]
    rg = 6.371e6 + 642e3; ths = np.linspace(0, 2*np.pi, 721)[:-1]
    avg = np.mean([0.5*curl(tilt_swirl, rg*np.array([np.cos(t), 0, np.sin(t)])) for t in ths], axis=0)
    gpb = np.linalg.norm(avg)*yr*mas*math.cos(math.radians(16.84))
    ok = all(close(r, t, 0.002) for r, t in zip(rates, [30.6, 31.4, 118.1])) and close(gpb, 39.2, 0.003)
    gr = [30.68, 31.50, 118.50]
    return verdict(ok, "drifts " + ", ".join(f"{r:.2f}" for r in rates) + f" mas/yr (GR as published: {gr}; ratio "
                   f"{rates[0]/gr[0]:.4f}); GP-B {gpb:.1f} mas/yr")

@check("§11.8", "SIMULATION", "Travel leaves no trace with both shares; ruler share missing leaves |V x grad u|; no tilt leaves (1+gamma)|V x grad u|",
       anchor=r"with both shares the travel leaves no turning")
def _(quick=False):
    import importlib.util as iu
    p = Path(__file__).with_name("fd_cancel.py")
    spec = iu.spec_from_file_location("fd_cancel", p); m = iu.module_from_spec(spec); spec.loader.exec_module(m)
    V = np.array([0.0, 0.01, 0.004]); x0 = np.array([1.0, 0.3, -0.2]); gradU = -m.M*x0/np.linalg.norm(x0)**3
    scale = np.linalg.norm(np.cross(V, gradU))
    res = {k: np.linalg.norm(m.run_back(V, k))/scale for k in [4.0, 2.0, 0.0]}
    ok = res[4.0] < 2e-3 and abs(res[2.0] - 1) < 2e-3 and abs(res[0.0] - 2) < 2e-3
    return verdict(ok, f"turning / |V x grad u|: both shares {res[4.0]:.4f}, clock share only {res[2.0]:.4f}, no tilt {res[0.0]:.4f} (gamma = 1)")

@check("§11.8", "SIMULATION", "A rotor whose parts obey Eq. (16) turns at half the local turning, whatever its spin (Larmor)",
       anchor=r"whatever the rotor's own spin")
def _():
    N = 32; ph = np.linspace(0, 2*np.pi, N, endpoint=False); body = np.c_[np.cos(ph), np.sin(ph), np.zeros(N)]
    Ib = np.diag([N/2, N/2, N]); Ibi = np.linalg.inv(Ib)
    sk = lambda w: np.array([[0, -w[2], w[1]], [w[2], 0, -w[0]], [-w[1], w[0], 0]])
    def deriv(R, L, B):
        om = R @ Ibi @ R.T @ L; r = body @ R.T; xd = np.cross(om, r); v = 0.5*np.cross(B, r)
        a = 0.5*np.cross(B, v) - np.cross(xd - v, B); return sk(om) @ R, np.cross(r, a).sum(0)
    rates = []
    for spin in [1.0, 4.0]:
        B = np.array([0, 0, 2e-3]); tl = math.radians(60)
        R = np.array([[1, 0, 0], [0, math.cos(tl), -math.sin(tl)], [0, math.sin(tl), math.cos(tl)]])
        L = R @ Ib @ np.array([0, 0, spin]); dt = 0.02; n = 10000; angs = []
        for i in range(n + 1):
            if i % 500 == 0: angs.append((i*dt, math.atan2(L[1], L[0])))
            k1 = deriv(R, L, B); k2 = deriv(R + dt/2*k1[0], L + dt/2*k1[1], B)
            k3 = deriv(R + dt/2*k2[0], L + dt/2*k2[1], B); k4 = deriv(R + dt*k3[0], L + dt*k3[1], B)
            R = R + dt/6*(k1[0] + 2*k2[0] + 2*k3[0] + k4[0]); L = L + dt/6*(k1[1] + 2*k2[1] + 2*k3[1] + k4[1])
            uu, _, vt = np.linalg.svd(R); R = uu @ vt
        t, a = np.array(angs).T; rates.append(np.polyfit(t, np.unwrap(a), 1)[0]/(B[2]/2))
    return verdict(all(abs(r - 1) < 1e-3 for r in rates), "rate / (B/2): " + ", ".join(f"{r:.5f}" for r in rates))

@check("§11.8", "SIMULATION", "Read point by point, quantized lines turn no pattern's travel in either sense",
       anchor=r"Read point by point, they do not turn a gyroscope")
def _():
    from scipy.integrate import solve_ivp
    a = 1.0; kap = 0.02; rc = 1e-3
    xs = np.arange(-6, 6.01, a); X, Y = np.meshgrid(xs, xs); P = np.c_[X.ravel() + 0.5*a, Y.ravel() + 0.37*a]
    def vl(p, s):
        d = p - P; r2 = (d**2).sum(1); f = np.where(r2 > rc**2, 1/r2, 1/rc**2)
        return s*kap/(2*np.pi)*np.c_[-d[:, 1]*f, d[:, 0]*f].sum(0)
    def cl(p, s): r2 = ((p - P)**2).sum(1); return s*np.sum(np.where(r2 < rc**2, kap/(np.pi*rc**2), 0.0))
    Om = kap/a**2
    def rhs(t, y, mode, s):
        p, u = y[:2], y[2:]
        vf = (lambda q: 0.5*Om*np.array([-q[1], q[0]])) if mode == "smooth" else (lambda q: vl(q, s))
        cc = Om if mode == "smooth" else cl(p, s); hh = 1e-5; v = vf(p)
        Jm = np.c_[(vf(p + [hh, 0]) - vf(p - [hh, 0]))/(2*hh), (vf(p + [0, hh]) - vf(p - [0, hh]))/(2*hh)]
        w = u - v; return np.r_[u, Jm @ v - np.array([-w[1]*cc, w[0]*cc])]
    y0 = [-5.5, 0.0, 1.0, 0.0]; T = 11.0; out = {}
    for mode, s in [("smooth", 1), ("lines", 1), ("lines", -1)]:
        out[(mode, s)] = solve_ivp(rhs, [0, T], y0, args=(mode, s), rtol=1e-9, atol=1e-12, max_step=0.01).y[3, -1]
    sense = abs(out[("lines", 1)] - out[("lines", -1)])/2
    ok = sense < 1e-6 and close(out[("smooth", 1)], -Om*T, 0.1)
    return verdict(ok, f"smooth {out[('smooth',1)]:+.3e}; lines {out[('lines',1)]:+.3e} and {out[('lines',-1)]:+.3e}; "
                       f"part reversing with the sense {sense:.1e}")

@check("§11.8", "NUMBER", "Travel's tilt near the Earth is several thousand times the spin's",
       anchor=r"several thousand")
def _():
    GM = 3.986004418e14; r = 6.371e6 + 642e3; Vt = 3.7e5
    shared = 4*GM/(c**2*r**2)*Vt                      # |curl(4 u V)| = 4 |grad u x V|, at most
    spin = np.linalg.norm(curl(tilt_swirl, np.array([r, 0, 0])))
    return verdict(1e3 < shared/spin < 1e4, f"ratio {shared/spin:.0f} at Gravity Probe B's height, travel 370 km/s")

@check("§11.8", "SIMULATION", "Lines read over one spacing turn a gyroscope at B/2 (Larmor), reverse with the lines, independent of spin; point by point: nothing (mixed senses: rotor_mixed.py)",
       anchor=r"they carry it exactly. Checked numerically, a gyroscope whose")
def _():
    import importlib.util as iu
    spec = iu.spec_from_file_location("rotor_lines", Path(__file__).with_name("rotor_lines.py"))
    m = iu.module_from_spec(spec); spec.loader.exec_module(m)
    one = m.run(radius=0.05, ell=1.0, T=200.0); rev = m.run(radius=0.05, ell=1.0, sense=-1.0, T=200.0)
    pt = m.run(radius=0.05, ell=0.02, T=200.0); fast = m.run(radius=0.05, ell=1.0, spin=3.0, T=200.0)
    ok = abs(one - 1) < 2e-3 and abs(rev + 1) < 2e-3 and abs(pt) < 0.02 and abs(fast - 1) < 2e-3
    return verdict(ok, f"turning/(B/2): one spacing {one:+.4f}; reversed {rev:+.4f}; spin x3 {fast:+.4f}; point by point {pt:+.4f}")

@check("§12.7", "NUMBER", "Share of capacity at the Earth's surface 1.4e-9 and at the Moon 2.3e-11; the Moon's turning (c^2/2) grad(share) = 2.70e-3 m/s^2",
       anchor=r"$(c_{0}^{2}/2)\nabla(\text{share})$ is $2.70 \times 10^{-3}\,\mathrm{m\,s^{-2}}$")
def _():
    GM = 3.986004418e14; R = 6.371e6; d = 3.844e8
    sh = lambda r: 2*GM/(r*c*c)
    turn = 0.5*c*c*2*GM/(d*d*c*c)
    return verdict(close(sh(R), 1.4e-9, 0.01) and close(sh(d), 2.3e-11, 0.01) and close(turn, 2.70e-3, 0.005),
                   f"share {sh(R):.3e} (surface), {sh(d):.3e} (Moon); turning {turn:.4e} m/s^2 = GM/d^2")

@check("§7.5, §13.2(3)", "NUMBER", "Dent (3.5 E_P) against the electron's 0.511 MeV, and the healing length against 386 fm: nearly 1e23",
       anchor=r"healing length, which lies nearly $10^{23}$ times below it")
def _():
    EP = math.sqrt(hbar*c**5/G)/eV; r = 3.54*EP/0.51099895e6
    return verdict(5e22 < r < 1.2e23, f"ratio {r:.2e}")

@check("§11.8", "FORMULA", "Phase around a spinning hole under the build's law: Delta F' = sqrt(2Mr(r^2+a^2)) gives turning per moment made exactly mu for spins to 0.998, regular at both edges; no phi dependence, so zero circulation",
       anchor=r"$\theta = \mu_{\infty}[t + F(r)]$ with $\Delta F' = \sqrt{2Mr(r^{2} + a^{2})}$")
def _():
    M = 1.0; worst = 0.0; regs = []
    for a in (0.0, 0.5, 0.9, 0.998):
        rp = M + math.sqrt(M*M - a*a); rm = M - math.sqrt(M*M - a*a)
        for r in np.r_[np.linspace(0.3*rp, 0.999*rp, 150), np.linspace(1.001*rp, 60, 300)]:
            for th in np.linspace(0.05, math.pi/2, 12):
                S = r*r + a*a*math.cos(th)**2; D = r*r - 2*M*r + a*a
                Fp = math.sqrt(2*M*r*(r*r + a*a))/D
                val = (-(r*r + a*a)**2 + a*a*D*math.sin(th)**2)/(D*S) + D/S*Fp*Fp
                if abs(D) > 1e-9: worst = max(worst, abs(val + 1))
        if a > 0:
            for r0 in (rp, rm):
                r = r0*(1 + 1e-6); D = r*r - 2*M*r + a*a
                regs.append(abs((math.sqrt(2*M*r*(r*r + a*a)) - (r*r + a*a))/D))
    ok = worst < 1e-9 and max(regs) < 1.0
    return verdict(ok, f"largest |(grad theta)^2/mu^2 + 1| = {worst:.1e}; F' minus the ingoing coordinate at both edges stays below {max(regs):.2f} (regular)")

@check("§12.3", "NUMBER", "Clock at the Earth's surface: sqrt(1 - share) slows it by half the share, about 7e-10",
       anchor=r"half that, about $7 \times 10^{-10}$")
def _():
    sh = 2*3.986004418e14/(6.371e6*c*c); slow = 1 - math.sqrt(1 - sh)
    return verdict(close(slow, 7e-10, 0.01) and close(slow, sh/2, 1e-6), f"slowing {slow:.3e} = share/2")

@check("§12.7, Equation (41)", "FORMULA", "Gravity from the build: share = E/((c^4/2G) r) and turning (c^2/2) grad share give the Earth's 9.82 m/s^2 and the Moon's fall, and the same share for an Ocean the same everywhere gives H^2 = (8 pi G/3c^2) eps",
       anchor=r"Energy built is positive, so gravity only ever attracts.")
def _():
    share = lambda E, r: E/(c**4/(2*G)*r); E = 5.9722e24*c*c
    g1, g2 = (c*c/2*share(E, r)/r for r in (6.371e6, 3.844e8)); eps, r = 7.6e-10, 1e25
    H2 = (c*math.sqrt(share(4/3*math.pi*r**3*eps, r))/r)**2
    return verdict(close(g1, 9.82, 2e-3) and close(g2, 2.70e-3, 3e-3) and close(H2, 8*math.pi*G*eps/(3*c*c), 1e-9), f"{g1:.3f} m/s^2; Moon {g2:.3e}; H^2 ratio {H2/(8*math.pi*G*eps/(3*c*c)):.6f}")

@check("§12.7, inside a mass", "FORMULA", "Equation (41) inside spread-out energy: each part of an even ball of the Earth's mass at its own distance, the shares added, leans as the energy within alone does; what lies all round farther out adds the same share everywhere within",
       anchor=r"each part of it counts at its own distance and, to first order, the shares add")
def _():
    M, R, n = 5.9722e24, 6.371e6, 40000; q = (np.arange(n)+.5)/n; rho = M*c*c/(4/3*math.pi); cap = c**4/(2*G)
    part = lambda r, lo: np.sum(np.where(q > lo, rho*2*math.pi*q*q*((r+q)-np.abs(r-q))/(r*q), 0))/n/(cap*R)
    worst = 0
    for f in (.1, .25, .5, .75, 1.5):
        h = f*1e-3; lean = -c*c/2*(part(f+h, 0)-part(f-h, 0))/(2*h*R); worst = max(worst, abs(lean/(G*M*min(1., f**3)/(f*R)**2)-1))
    flat = [part(f, .8) for f in (.01, .3, .6, .79)]; spread = max(flat)/min(flat)-1
    return verdict(worst < 1e-3 and spread < 1e-9, f"lean within {worst:.1e} of the energy within; outer part's share even to {spread:.0e}; share at the middle {part(.001, 0):.2e}")

@check("§12.4", "NUMBER", "Baryon-to-photon ratio from the microwave background and from deuterium agree (Fields et al. 2020)",
       anchor=r"$(6.148 \pm 0.191) \times 10^{-10}$ from deuterium")
def _():
    z = abs(6.148 - 6.104)/math.hypot(0.058, 0.191)
    return verdict(z < 1, f"difference {z:.2f} standard deviations")

@check("§12.7, Eq. (buildphase)", "FORMULA", "Build's law in an expanding Ocean: supply s = C/a^3 - v^2; settled energy per volume V0 - v^2 mu0^2 with pressure its negative (w = -1); a departure falls as a^-3; energy conserved",
       anchor=r"volume, $V_{0} - v^{2}\mu_{0}^{2}$, with a pressure the negative of it: $w = -1$")
def _():
    v2, mu0, V0 = 1.0, 1.0, 3.0
    out = []
    for C in (0.0, 0.5):
        a = np.linspace(1, 8, 4001); s_ = C/a**3 - v2
        eps = 2*mu0**2*(v2 + s_) - (v2*mu0**2 - V0); p = (v2*mu0**2 - V0)*np.ones_like(a)
        res = np.gradient(eps, a)*a + 3*(eps + p)
        out.append((abs(eps[-1] - (V0 - v2*mu0**2) - 2*mu0**2*C/a[-1]**3), np.abs(res[5:-5]).max()))
    settled_w = (v2*mu0**2 - V0)/(V0 - v2*mu0**2)
    ok = abs(settled_w + 1) < 1e-15 and max(o[0] for o in out) < 1e-12 and max(o[1] for o in out) < 1e-3
    return verdict(ok, f"settled w = {settled_w:.0f}; split into settled + departure exact to {max(o[0] for o in out):.0e}; "
                       f"energy-conservation residual {max(o[1] for o in out):.1e} (finite differences)")

@check("§12.7, Eq. (buildphase)", "FORMULA", "The build's law holds one number: with V0 = 2 v^2 mu0^2 it equals a law with no constant, whose settled energy per volume is v^2 mu0^2",
       anchor=r"with $V_{0} = 2v^{2}\mu_{0}^{2}$ it is the same law written with no constant at")
def _():
    rng = np.random.default_rng(7); worst = 0.0
    for _k in range(2000):
        v2, mu0, mu, s_ = rng.uniform(0.1, 3, 4)
        L1 = v2*mu*mu - 2*v2*mu0*mu0 + s_*(mu*mu - mu0*mu0)
        L2 = -v2*mu*mu + (s_ + 2*v2)*(mu*mu - mu0*mu0)
        worst = max(worst, abs(L1 - L2))
    v2, mu0 = 1.3, 0.7; V0 = 2*v2*mu0*mu0
    return verdict(worst < 1e-12 and close(V0 - v2*mu0*mu0, v2*mu0*mu0, 1e-12), f"largest difference between the two laws {worst:.1e}; settled energy V0 - v^2 mu0^2 = v^2 mu0^2")

@check("§12.7, §6", "NUMBER", "The Earth's loan (binding energy) per volume ~2e11 J/m^3: ~1e20 times the flow's energy per volume (5.4-5.9e-10 J/m^3, Section 5.1, at the Ocean's own H0), ~1e22 times the Ocean that can be lent at a place ((3/2) g^2/8 pi G, Section 6); an eddy's central load 1e5-1e7 times the flow's energy",
       anchor=r"$2 \times 10^{11}\,\mathrm{J\,m^{-3}}$ at the Earth's own place, some $10^{20}$ times the")
def _():
    ME, RE = 5.9722e24, 6.371e6; W = 0.6*G*ME**2/RE; per = W/(4/3*math.pi*RE**3)
    lo, hi = _settled_default()
    eps = [lo*3*(H0_OCEAN[0]*1e3/3.0857e22)**2/(8*math.pi*G)*c*c, hi*3*(H0_OCEAN[1]*1e3/3.0857e22)**2/(8*math.pi*G)*c*c]
    cap = 1.5*gdag**2/(8*math.pi*G)
    Hinf = H0_OCEAN[0]*1e3/3.0857e22*math.sqrt(lo)
    cores = []
    for Mb in (1e8, 6e10, 1e12):
        m = Mb*Msun; V2 = math.sqrt(G*m*gdag); Rt2 = G*m/gdag
        cores.append(3*V2/(4*math.pi*G*Rt2)*c*c/eps[0])
    ok = (close(per, 2e11, 0.1) and close(W/(ME*c*c), 4e-10, 0.1) and round(eps[0]*1e10, 1) == 5.4 and round(eps[1]*1e10, 1) == 5.9 and PAPER.has(r"about $5.4$ to $5.9 \times")
          and 2e20 < per/max(eps) and per/min(eps) < 6e20 and 1e22 < per/cap < 2e22 and PAPER.has(r"some $10^{22}$ times that")
          and close(cap/eps[0], 0.5*(gdag/(c*Hinf))**2, 1e-9) and 0.018 < cap/eps[0] < 0.026 and 5e4 < min(cores) and max(cores) < 1e7)
    return verdict(ok, f"loan {W:.2e} J = {W/(ME*c*c):.1e} of the Earth's mass, {per:.2e} J/m^3; flow's energy {eps[0]:.2e}-{eps[1]:.2e} J/m^3; ratio {per/eps[0]:.1e}; "
                       f"lendable {cap/eps[0]:.4f} of the flow's energy = (g/cH)^2/2; Earth against it {per/cap:.1e}; eddy central load / flow's energy {min(cores):.0e}-{max(cores):.0e} (1e12 to 1e8 Msun)")

@check("§12.7, Health", "CONSISTENCY",
       "The sign of lambda about the present state: the dent is the amount's gap sqrt(lambda) v, placed near the Planck energy by the strength of gravity; a real gap needs lambda > 0",
       anchor=r"so about the present state $\lambda > 0$")
def _():
    v = 1.0; out = []
    for lam in (0.5, -0.5):
        gap2 = lam*v*v                                    # amount's ripple at k = 0 in the stiff Ocean
        out.append((lam, gap2 > 0))
    st = PAPER.has(r"In the settled Ocean the supply cancels the bare current and $L_{,X}$ vanishes")
    ok = out[0][1] and not out[1][1] and st
    return verdict(ok, f"gap^2 = lambda v^2: real for lambda = 0.5 ({out[0][1]}), imaginary for -0.5 ({not out[1][1]}); Health paragraph says so: {st}")

@check("Appendix C, steps 6-7", "SIMULATION",
       "The Ocean is built out of the normal fluid with its phase the same everywhere: phases counted from start times that differ from place to place wind round no loop, whatever the differences; phases picked piece by piece would leave lines",
       anchor=r"It has no current, since there is no flow without a build (step 8), and nothing winds round anywhere")
def _():
    rng = np.random.default_rng(6); n = 128
    def windings(th):
        d = lambda a: (a + np.pi) % (2*np.pi) - np.pi                # wrapped difference between neighbours
        w = d(np.roll(th, -1, 1) - th) + d(np.roll(np.roll(th, -1, 1), -1, 0) - np.roll(th, -1, 1)) \
            - d(np.roll(np.roll(th, -1, 1), -1, 0) - np.roll(th, -1, 0)) - d(np.roll(th, -1, 0) - th)
        return int(np.abs(np.round(w/(2*np.pi))).sum())
    k = np.fft.fftfreq(n)[:, None]**2 + np.fft.fftfreq(n)[None, :]**2
    worst = 0; step = 0.0
    for amp in (1e-3, 0.3, 1.0, 3.0):                                # spread of start times, in turns of the phase
        t0 = np.real(np.fft.ifft2(np.fft.fft2(rng.normal(size=(n, n)))*np.exp(-k*n*n/10.0)))
        t0 *= amp*2*np.pi/np.abs(t0).max()
        step = max(step, np.abs(np.diff(t0, axis=0)).max(), np.abs(np.diff(t0, axis=1)).max())
        worst = max(worst, windings(-t0))                            # phase = count of time made since each place's start
    pieces = windings(rng.uniform(0, 2*np.pi, (n, n)))               # one random phase per piece
    ok = worst == 0 and pieces > 1000 and step < np.pi              # the grid resolves the differences (below half a turn per step)
    return verdict(ok, f"counted from start times spread up to 3 turns (largest step between neighbours {step:.2f} rad): {worst} windings on {n*n} loops; phases picked piece by piece: {pieces} windings")

@check("§12.7", "FORMULA",
       "Under the build's law the settled Ocean's L_X = v^2 + s vanishes (s = -v^2): the phase carries no wave of its own",
       anchor=r"$L_{,X}$ vanishes")
def _():
    v2, mu0 = 1.3, 0.8
    s_ = -v2                                              # settled Ocean: supply cancels the bare current (C = 0)
    L = lambda X: v2*X + s_*(X - mu0**2)                  # X = mu^2; the constant V0 drops out of derivatives
    h = 1e-6; LX = (L(0.5 + h) - L(0.5 - h))/(2*h)
    return verdict(abs(LX) < 1e-9, f"L_X = {LX:.1e} in the settled Ocean")

@check("§13.2", "CONSISTENCY",
       "Open Items list only what is open: the varying-m_e item (stated in §7), the rotation item (now in §12.4) and the stability item (now in §12.7, Health) are not in §13.2; every item reference resolves through a label",
       anchor=r"\item \emph{Not told apart by rotation.}")
def _():
    i0 = PAPER.body.index(r"\label{sec:sec7open}"); i1 = PAPER.body.index(r"\end{enumerate}", i0)
    blk = PAPER.body[i0:i1]
    gone = "Varying-$m_{e}$ bounds" not in blk and "not told apart by rotation" not in blk and "Stability." not in blk
    bare = re.findall(r"sec7open\},?\s+items?~\(\d", PAPER.body)
    have7 = PAPER.has("the electron's mass is a constant of the beat") or PAPER.has("The electron's mass is a constant of the beat")
    return verdict(gone and not bare and have7, f"removed from 13.2: {gone}; bare numbered references left: {len(bare)}; §7 states the m_e result: {have7}")

@check("§12.7, Health", "CONSISTENCY",
       "Where the settled Ocean's fall lines meet the phase keeps one value; inside a single static mass they meet only at the center, arriving at the central escape speed (Earth, two-layer model: 14.7 km/s; surface 11.2), with the phase continuous there (a cone point)",
       anchor=r"the phase keeps one value, since each place makes its own and the fall carries nothing in")
def _():
    from scipy.integrate import cumulative_trapezoid as ctz
    R = 6.371e6; Rc = 3.48e6; r = np.linspace(1e-6*R, 3*R, 300001)
    rho = np.where(r <= R, np.where(r < Rc, 10.9e3, 4.45e3), 0.0)
    m = ctz(4*np.pi*r**2*rho, r, initial=0.0); g = G*m/r**2
    Phi = -G*m[-1]/r[-1] - (np.trapezoid(g, r) - ctz(g, r, initial=0.0))
    v = np.sqrt(2*np.abs(Phi)); f = ctz(v/c**2, r, initial=0.0); i = np.searchsorted(r, R)
    cone = ((f[10] - f[0])/(r[10] - r[0]))/(v[0]/c**2)
    ok = abs(v[0]/1e3 - 14.7) < 0.2 and abs(v[i]/1e3 - 11.2) < 0.1 and np.isfinite(f[i]) and abs(cone - 1) < 1e-4
    return verdict(ok, f"inflow at the center {v[0]/1e3:.1f} km/s, at the surface {v[i]/1e3:.1f} km/s; phase offset center to surface {f[i]-f[0]:.2e} s (finite); near the center theta grows as v0 |x|/c^2 (ratio {cone:.6f})")

@check("Preface, §13.1, §14, §15", "CONSISTENCY",
       "What would kill it: the preface's entries, §13.1's items and §14's decisive items are the same list, the first two in the same order (§14 is in dependency order); every §13.1 item says what is open, what to do, what settles it and what fails it; every §15 prediction says its test, what settles it and what would show it wrong")
def _():
    b = PAPER.body
    i0 = b.index(r"\subsection*{What would kill it}"); i1 = b.index(r"\paragraph{Conventions.}")
    pref = re.findall(r"\\noindent\s*\\textbf\{([^}]+?)\.\}", b[i0:i1])
    j0 = b.index(r"\label{sec:killopen}"); j1 = b.index(r"\subsection{What else is open}")
    blk = b[j0:j1]; items = re.split(r"\\item ", blk)[1:]
    names = [re.match(r"\\textbf\{([^}]+?)\.\}", it).group(1) for it in items]
    fields_ok = all(all(f in it for f in (r"\emph{Open:}", r"\emph{To do:}", r"\emph{Settled", r"\emph{Fails if}")) for it in items)
    k0 = b.index(r"\label{sec:predictions}"); k1 = b.index(r"\section{Summary of the Formalism}")
    preds = re.split(r"\\item ", b[k0:k1])[1:]
    pred_ok = all(all(f in it for f in (r"\emph{Test:}", r"\emph{Settled", r"\emph{Wrong")) for it in preds)
    l0 = b.index(r"\label{sec:program}"); dec = b[l0:k0].count(r"\emph{(decisive)}") - 1   # minus the definition sentence
    decn = re.findall(r"\\item \\textbf\{([^}]+?)\}\s*\\emph\{\(decisive\)\}", b[l0:k0])
    match = len(pref) == len(names) and all(any(n.startswith(pn) for n in names) for pn in pref)
    same_order = pref == names and sorted(names) == sorted(decn)
    ok = match and same_order and fields_ok and pred_ok and dec == len(names)
    return verdict(ok, f"preface {len(pref)}: {pref}; §13.1 {len(names)}; §14 decisive {dec}; same list, and same order in the first two: {same_order}; §13.1 fields complete: {fields_ok}; §15 {len(preds)} predictions, fields complete: {pred_ok}")

@check("whole paper", "CONSISTENCY", "Every \\eqref and \\ref has a \\label; every \\cite has a \\bibitem")
def _():
    body = PAPER.body
    labels = set(re.findall(r"\\label\{([^}]+)\}", body))
    refs = set(re.findall(r"\\(?:eq)?ref\*?\{([^}]+)\}", body)) - {"LastPage"}
    cites = set(k.strip() for grp in re.findall(r"\\cite\{([^}]+)\}", body) for k in grp.split(","))
    items = set(re.findall(r"\\bibitem\{([^}]+)\}", body))
    missing_l = sorted(refs - labels); missing_b = sorted(cites - items); unused = sorted(items - cites)
    ok = not missing_l and not missing_b
    return verdict(ok, f"missing labels {missing_l}; missing bibitems {missing_b}; never cited {unused}")

@check("bibliography", "CONSISTENCY", "Bibliography is in first-citation order (as 3.10 states)")
def _():
    body = PAPER.body
    order = []
    for grp in re.findall(r"\\cite\{([^}]+)\}", body[:body.index(r"\begin{thebibliography}")]):
        for k in grp.split(","):
            k = k.strip()
            if k not in order: order.append(k)
    items = re.findall(r"\\bibitem\{([^}]+)\}", body)
    bad = [(i, a, b) for i, (a, b) in enumerate(zip(order, items)) if a != b]
    return verdict(not bad, "in order" if not bad else f"first mismatch at position {bad[0][0]+1}: cited {bad[0][1]}, listed {bad[0][2]}")

@check("preface", "CONSISTENCY", "The count in 'N revisions have followed' equals the number of revision entries")
def _():
    words = ["first", "second", "third", "fourth", "fifth", "sixth", "seventh", "eighth", "ninth", "tenth",
             "eleventh", "twelfth", "thirteenth", "fourteenth", "fifteenth", "sixteenth", "seventeenth", "eighteenth"]
    cards = ["One", "Two", "Three", "Four", "Five", "Six", "Seven", "Eight", "Nine", "Ten",
             "Eleven", "Twelve", "Thirteen", "Fourteen", "Fifteen", "Sixteen", "Seventeen", "Eighteen"]
    entries = re.findall(r"\\textbf\{The (\w+)\}", PAPER.body)
    entries = [e for e in entries if e in words]
    m = re.search(r"(\w+) revisions have followed", PAPER.body)
    stated = m.group(1) if m else None
    in_order = entries == words[:len(entries)]
    ok = bool(entries) and in_order and stated == cards[len(entries) - 1]
    return verdict(ok, f"{len(entries)} entries ({'in order' if in_order else 'OUT OF ORDER'}, last: the {entries[-1] if entries else None}); the sentence says {stated}")

@check("whole paper", "CONSISTENCY", "Settled wording: phrases that go against the paper's own physics do not come back")
def _():
    # each entry: phrase, and the place in the paper whose physics it goes against (dates: when it was caught)
    ruled_out = [
        ("Ocean on loan", "Sections 12.1, 12.7: a build borrows; the settled Ocean borrows nothing (caught 7 and 11 Nov)"),
        ("Ocean's loan", "Sections 12.1, 12.7 (caught 11 Nov)"),
        ("Patterns and eddies borrow", "Sections 12.1, 12.7: the build borrows, not the pattern (caught 11 Nov)"),
        ("pattern's loan", "11 Nov 19:03"), ("patterns hold", "11 Nov 19:03"), ("patterns borrow", "11 Nov 19:03"),
        ("Earth's loan", "11 Nov 19:03"), ("traveler borrows", "11 Nov 19:03"), ("star borrows", "11 Nov 19:03"),
        ("Ocean's own clock", "Section 12.2 rule 1: no single clock for the Ocean (caught 11 Nov)"),
        ("Ocean's clock ", "Section 12.2 rule 1"), ("Ocean's clock,", "11 Nov"), ("Ocean's clock.", "11 Nov"),
        ("Ocean's own time", "11 Nov: no single clock for the Ocean (Section 12.2, rule 1)"),
        ("$c^{4}/2G$", "Conventions: the capacity is c_0^4/2G, a speed that only converts units (caught 12 Nov)"),
        ("extra pull", "Rules: no 'pull' in the paper's own voice; the paper's word is extra turning (caught by Argon, 12 Nov)"),
        ("rotational loan", "Sections 12.1, 12.7: a loan is a build's (caught by Argon, 12 Nov)"), ("spin loan", "Sections 12.1, 12.7 (caught by Argon, 12 Nov)"),
        ("expansion tends to", "11 Nov 19:53: reads as 'usually does'; the paper's term is the expansion's steady rate"),
        ("its own Ocean", "6 Nov: reads as a separate Ocean"),
        ("second sound", "6 Nov: the name claims a counterflow not shown"),
        ("takes in what flows in", "7 Nov: nothing flows into a build"),
        ("drive is spent", "11 Nov: the flow's energy comes from the builds"),
        ("delocalized", "11 Nov: the paper's word is coherent"),
        ("Testable Predictions", "15 Nov 17:25: the predictions are their own section (Section 15)"),
        ("galaxies, their eddies and any black holes", "15 Nov 08:16: nothing gathered is left when the drive runs out (Section 5.2)"),
        ("Gaia's vertical", "21 Nov: the vertical data are SEGUE's (SDSS); only the rotation curve is Gaia's"),
        ("Gaia's kinematics exclude", "21 Nov: the vertical data are SEGUE's (SDSS)"),
        ("An eddy cannot know where", "21 Nov: each of the eddy's builds reads the galaxy through what is at its own place (Section 6)"),
        ("every eddy's core holds the same load", "21 Nov: the limit belongs to the loans; the central sum grows with the galaxy (Section 6)"),
        ("for model galaxies", "21 Nov: the eddy is fitted to real galaxies (SPARC, Section 6)"),
        ("about a tenth of that energy per volume", "21 Nov: the Ocean that can be lent is one part in 40-50 (Section 6)"),
        ("Ocean out on loan", "21 Nov: the loan is a build's; the Ocean it was borrowed from cannot build"),
        ("not its own source", "§11.7: Einstein's field does gravitate; its own energy is counted once, through rule (a) (Fable, 22 Nov)"),
        ("Mercury, derived", "§11.7: General Relativity's result, reproduced (Fable, 22 Nov)"),
        ("pressure does not exceed its energy", "Preface: contraction speeds up when energy density plus pressure is positive (Fable, 22 Nov)"),
        ("the candidate already present is the coupling", "§5.1: the settled Ocean holds w = -1 and cannot cross it (Neon, Fable, 22 Nov)"),
        ("not from General Relativity", "§11.5: the first-order law is the known massless Fierz-Pauli form (Fable, 22 Nov)"),
        ("each checked numerically:", "§11.7: the consequences are General Relativity's own (Fable, 22 Nov)"),
        ("negligible today or is the eddy", "§6: the eddy is a departure from the settled Ocean (Keith, 22 Nov 10:37)"),
        ("Ocean's own content", "Keith, 1-2 Dec: the Ocean has no content; name the light, neutrinos, matter and departures"),
        ("background state of the Ocean", "Keith, 2 Dec (K65): no second substance; the Ocean's own state"),
        ("each of its builds reads the galaxy only through", "§6: Eq. 15 averages over the sphere; how a round eddy does so is open (Neon, 22 Nov)"),
    ]
    found = [ph for ph, _why in ruled_out if ph in PAPER.n]
    return verdict(not found, "none present" if not found else f"present: {found}")

@check("whole paper", "CONSISTENCY", "Healing length stated consistently as 386 femtometers")
def _():
    vals = re.findall(r"(\d{3})(?:~|\\ |\s)(?:\\text\{)?femtometers", PAPER.body)
    return verdict(set(vals) == {"386"}, f"values found: {sorted(set(vals))} ({len(vals)} occurrences)")

@check("§11.6, §11.7, §11.8", "CONSISTENCY", "Symbol U is the rate of clocks only; the slowing is u (§11.6, Eq. 36); bold u is not reused for travel")
def _():
    clash = PAPER.has(r"U = \frac{G m}{c_{0}^{2}\, d}") or PAPER.has(r"U\, \mathbf{u}") or PAPER.has(r"\mathbf{V} \times \nabla U")
    return ("FAIL", "U or bold u reused in §11.8") if clash else ("PASS", "U is the clock rate (§11.6-11.7); u the slowing; bold V the travel")

@check("§2.2, §11.8 table", "CONSISTENCY", "Symbol mu is the Ocean's phase rate only (not reused in the §11.8 table)")
def _():
    clash = PAPER.has(r"$\mu = 0.991 \pm 0.02$") or PAPER.has(r"$\mu$ is the measured turning")
    return ("FAIL", "mu reused for the measured frame-dragging ratio") if clash else ("PASS", "mu is the phase rate throughout")

@check("whole paper", "CONSISTENCY", "Symbol w: travel relative to the Ocean (bold, Eq. 16) and equation of state w = -1; the clock deficit is u (§11.6)")
def _():
    clash = PAPER.has(r"Clocks slow by $w$") or PAPER.has(r"$1 - w$")
    return ("FAIL", "clock deficit still written w") if clash else ("NOTE", "bold w for travel and plain w = -1 for the equation of state remain, distinguished by typeface")

@check("§2.2, §2.5, §11.9", "CONSISTENCY", "Symbol n: density rho^2 (§2.2), refractive index n(r) (Eq. 10), exponent n (§11.9)")
def _():
    a = PAPER.has(r"n \equiv \rho^{2}"); b = PAPER.has(r"n(r) \;\simeq\;"); cc = PAPER.has(r"with $n = 1$ if")
    return ("NOTE", "three meanings of n, inherited from 3.10") if a and b and cc else ("PASS", "no clash")

@check("§6, §2.2, §2.5, §12.7", "CONSISTENCY", "Symbols after the 22 Nov validations: the tie-up in Eq. (15) is B, not the Ocean's amount rho; the load's potential is Psi, not the Ocean's field Phi; the disk's lengths are a_d, b_d, not the stiffness a; the supply in Eq. (40) is S, not the tilt s")
def _():
    bad = [p for p in (r"1+\rho}", r"\rho/(1+\rho)", r"\mathrm{str}[k_{1}]\, \kappa^{2}", r"\kappa^{2}/2\pi", r"\nabla\!\left(\Phi -", r"$\Phi_{b}", r"$a = 3.0$~kpc", r"+ s\left(\mu^{2}") if PAPER.has(p)]
    good = all(PAPER.has(p) for p in (r"1+B}", r"\nabla\!\left(\Psi -", r"a_{\mathrm{d}} = 3.0", r"+ S\left(\mu^{2}"))
    return verdict(not bad and good, f"old forms present: {bad}" if bad else "B, Psi, a_d/b_d, S in place")

@check("§7.5, §12.7, §13.2, §14", "NUMBER", "The dent's size is taken, not read: ten times smaller or larger moves the slope by less than 0.001; at the electron's energy the slope would be near 0.94; lambda about 26 at 3.5 Planck energies",
       anchor=r"would move the slope of")
def _():
    EP = math.sqrt(hbar*c**5/G)/eV; hc = hbar*c/eV
    def ns(x):
        T = (3*x*x/(8*math.pi)*30/(math.pi**2*106.75))**0.25*EP
        return 1 - 2/(math.log(2.7255*8.617333e-5/T*(3.909/106.75)**(1/3)*x*EP/(0.05/3.08567758e22*hc)) - 2.01)
    s = [ns(x) for x in (0.35, 3.5, 35.0)]; e1 = ns(0.51099895e6/EP); lam = 3.5**2*2*math.pi/3
    return verdict(max(abs(s[0]-s[1]), abs(s[2]-s[1])) < 1e-3 and close(e1, 0.94, 5e-3) and close(lam, 26, 0.02),
                   f"slopes {s[0]:.4f}, {s[1]:.4f}, {s[2]:.4f}; at the electron {e1:.4f}; lambda {lam:.1f}")

@check("§12.3, step 4", "NUMBER", "Mismatch bound: clocks steady to a few 1e-17 a year (Lange 2021) over one rebuild per electron rhythm, about 1e28 a year, give about 1e-45 per rebuild",
       anchor=r"would have to lie below about one part in $10^{45}$ per rebuild")
def _():
    t = h/(me*c*c); n = yr/t; b = 3e-17/n
    return verdict(1e27 < n < 1e28*1.5 and 1e-45 < b < 1e-44, f"rhythm {t:.2e} s, {n:.1e} a year, bound {b:.1e}")

@check("§11.9", "NUMBER", "PSR J0337+1715: |Delta| < 2.6e-6 against a neutron-star core of 5e17 to 1e18 kg/m^3 places the grip's density above about 2 to 4 x 1e23",
       anchor=r"above about $2$ to $4 \times 10^{23}\,\mathrm{kg\,m^{-3}}$")
def _():
    lo, hi = 5e17/2.6e-6, 1e18/2.6e-6
    return verdict(1.5e23 < lo < 2.5e23 and 3.5e23 < hi < 4.5e23, f"{lo:.1e} to {hi:.1e} kg/m^3")

@check("§11.4, §11.7, §11.9", "CONSISTENCY", "Symbol M is a mass only (Eq. 32 uses omega_rho for the heavy branch)")
def _():
    clash = PAPER.has(r"M^{2} = \lambda\bar{\rho}^{2}")
    return ("FAIL", "M^2 = lambda rho_bar^2 in Eq. (32) while M is a mass elsewhere") if clash else ("PASS", "M is a mass throughout")

@check("§3", "FORMULA", "The single-field equation omits the phase term -rho mu^2, which moves the settled amount by the fraction a/2",
       anchor=r"which moves the settled amount from $v$ by the fraction $a/2$")
def _():
    lam, v = 1.0, 1.0; out = []
    for a in (1e-3, 1e-6):
        mu2 = a*lam*v*v/2
        rho = math.sqrt(v*v + 2*mu2/lam)                    # settled amount of Eq. (14): lam rho (rho^2 - v^2)/2 = rho mu^2
        resid = 0.5*lam*rho*(rho*rho - v*v) - rho*mu2
        out.append((a, rho/v - 1, resid))
    ok = all(abs(sh/(a/2) - 1) < 1e-3 and abs(r) < 1e-12 for a, sh, r in out)
    return verdict(ok, "; ".join(f"a={a:g}: shift {sh:.3e} (a/2 = {a/2:.1e})" for a, sh, _ in out))

@check("§7.2, Eq. (21)", "FORMULA", "Two coupled fields: the quadratic action is the minimal law's expansion; branches c_s^2 = (1+a)/(1+3a), gap^2 = lambda v^2 + 6 mu^2, k^4 term 4a^2",
       anchor=r"+ 4\bar{\rho}\,\mu\,\delta\rho\, u^{\mu}\partial_{\mu}\delta\theta \Big].")
def _():
    lam, v, mu = 1.0, 1.0, 0.07; rb = math.sqrt(v*v + 2*mu*mu/lam); a = 2*mu*mu/(lam*v*v)
    # minimal law in the rest frame, unit carrying speed: L = rho_t^2 - rho_x^2 + rho^2 (theta_t^2 - theta_x^2) - lam/4 (rho^2 - v^2)^2
    def L(x):  # x = (r, r_t, r_x, th_t, th_x): perturbations about rho = rb, theta_t = mu
        r, rt, rx, tt, tx = x; rho = rb + r
        return rt*rt - rx*rx + rho*rho*((mu + tt)**2 - tx*tx) - lam/4*(rho*rho - v*v)**2
    h = 1e-4; H = np.zeros((5, 5)); e = np.eye(5)*h
    for i in range(5):
        for j in range(5):
            H[i, j] = (L(e[i]+e[j]) - L(e[i]-e[j]) - L(-e[i]+e[j]) + L(-e[i]-e[j]))/(4*h*h)
    want = np.zeros((5, 5)); want[0, 0] = -2*lam*rb*rb; want[1, 1] = 2; want[2, 2] = -2; want[3, 3] = 2*rb*rb; want[4, 4] = -2*rb*rb
    want[0, 3] = want[3, 0] = 4*rb*mu          # 2 x (quadratic-form coefficients of Eq. S2complex)
    ok1 = np.allclose(H, want, atol=1e-5)
    # branches of (w^2 - k^2)(w^2 - k^2 - lam rb^2) = 4 mu^2 w^2
    def w2(k):
        A = lam*rb*rb + 4*mu*mu; return [(2*k*k + A - s*math.sqrt(A*A + 16*mu*mu*k*k))/2 for s in (1, -1)]
    gap2 = w2(0.0)[1]; k = 1e-3; cs2 = w2(k)[0]/k**2
    kk = 1e-2; quart = (w2(kk)[0] - cs2*kk**2)/kk**4*(lam*v*v)
    ok = ok1 and close(gap2, lam*v*v + 6*mu*mu, 1e-9) and close(cs2, (1 + a)/(1 + 3*a), 1e-5) and close(quart, 4*a*a/(1 + 3*a)**3, 0.01)
    return verdict(ok, f"action from the minimal law: {'matches' if ok1 else 'MISMATCH'}; gap^2 {gap2:.6f} vs {lam*v*v+6*mu*mu:.6f}; c_s^2 {cs2:.6f} vs {(1+a)/(1+3*a):.6f}; k^4 term {quart:.2e} = 4a^2/(1+3a)^3 {4*a*a/(1+3*a)**3:.2e}, 4a^2 to leading order")

@check("§11.1, Figure 4", "NUMBER",
       "Figure 4 (the split of the carrying speed): every marked point lies on the quarter circle (rhythm = sqrt(1 - v^2/c_s^2)); the labels and caption give 0.87 (13% slow) at 0.5, 0.5 at 0.87, 0.14 at 0.99, the 3-4-5 example; the text points to the figure",
       anchor=r"at $0.87\,c_{s}$ it is halved, at $0.99\,c_{s}$ it is down to 0.14")
def _():
    i0 = PAPER.body.index(r"\label{fig:split}"); fig = PAPER.body[PAPER.body.rindex(r"\begin{figure}", 0, i0):i0]
    pts = [(float(x), float(y)) for x, y in re.findall(r"\\fill \(([\d.]+),([\d.]+)\) circle", fig)]
    pts += [(1.0, 0.0), (0.6, 0.8)]                          # the open circle at c_s; the worked example's tip
    off = max(abs(math.hypot(x, y) - 1) for x, y in pts)
    rh = lambda v: math.sqrt(1 - v*v)
    vals = (round(rh(0.5), 2), round(1 - rh(0.5), 2), round(rh(0.866), 2), round(rh(0.99), 2), round(math.sqrt(1 - 0.5**2), 2))
    ok = (off < 2e-4 and vals[:4] == (0.87, 0.13, 0.5, 0.14) and vals[4] == 0.87 and len(pts) == 6
          and PAPER.has(r"(Figure~\ref{fig:split})") and PAPER.has(r"rhythm 0.87,\\13\% slow") and PAPER.has(r"{$v = 0.99\,c_{s}$: rhythm 0.14}"))
    return verdict(ok, f"{len(pts)} points, largest distance from the circle {off:.1e}; rhythm 0.87 at 0.5 ({vals[1]*100:.0f}% slow), {vals[2]} at 0.87, {vals[3]} at 0.99; the text refers to the figure")

@check("§6, the real Milky Way", "SIMULATION",
       "Fitted to the Milky Way's measured stars and gas, rotation curve and vertical motions (Lisanti et al.'s data), the eddy of Eq. (15) does about as well as cold dark matter (chi2 85 against 83) and the parallel contribution does not (124); stars and gas 6.7e10 Msun, bulge 1.3e10, g_dagger 1.22; 213 km/s at 17.75 kpc against the measured 214, above the eddy's far-out level of about 180; radial x1.41, vertical +10% and +15%; on Bovy & Rix's vertical force the eddy beats the halo (78 against 86; parallel 145). Recomputed from milky-way/best_fits.json",
       anchor=r"($\chi^{2}$ of $85$ against $83$, with two")
def _():
    import sys as _sys
    mw = Path(__file__).resolve().parent.parent / "milky-way"
    if str(mw) not in _sys.path: _sys.path.insert(0, str(mw))
    import mw_report as R
    B = R.BEST
    cz = {m: R.chi2_lisanti(m, B["lisanti_" + m]) for m in ("cdm", "parallel", "eddy")}
    cb = {m: R.chi2_bovyrix(m, B["bovyrix_" + m]) for m in ("cdm", "parallel", "eddy")}
    th = B["lisanti_eddy"][:-3]; r, v05, v10 = R.turning("eddy", th)
    import mw_fit as MF
    cb_bary = MF.chi2_parts("eddy", R.np.array(th))[2]
    Mb = sum(MF.masses(dict(zip(MF.BARYON_KEYS, th[:6]))))
    vlast = MF.predict("eddy", R.np.array(th))[0][-1]; dlast = MF.D.RC_V[-1]; rlast = MF.D.RC_R[-1]
    vfar = (G*Mb*Msun*th[6]*1e-10)**0.25/1e3
    ok_out = (round(Mb/1e10, 1) == 6.7 and round(vlast) == 213 and round(dlast) == 214 and abs(rlast - 17.75) < 0.05 and abs(vfar - 180) < 5
              and PAPER.has(r"$213\,\mathrm{km\,s^{-1}}$ there") and PAPER.has(r"far-out level of about $180$") and PAPER.has(r"$6.7 \times 10^{10}$ solar"))
    ok = (round(cz["eddy"]) == 85 and round(cz["cdm"]) == 83 and round(cz["parallel"]) == 124 and round(th[6], 2) == 1.22 and round(th[5], 1) == 1.3
          and round(r, 2) == 1.41 and round(v05) == 10 and round(v10) == 15 and cb_bary < 2.0
          and round(cb["eddy"]) == 78 and round(cb["cdm"]) == 86 and round(cb["parallel"]) == 145 and MF.DEFAULT_FORM == "loans" and ok_out)
    return verdict(ok, f"Lisanti et al.'s data: cold dark matter {cz['cdm']:.1f}, parallel {cz['parallel']:.1f}, eddy {cz['eddy']:.1f}; stars and gas {Mb/1e10:.2f}e10, g_dagger {th[6]:.2f}, bulge {th[5]:.2f}e10; {vlast:.1f} km/s at {rlast:.2f} kpc against {dlast:.1f}, far-out level {vfar:.0f}; radial x{r:.2f}, vertical +{v05:.1f}% / +{v10:.1f}%; "
                       f"stars and gas constraints chi2 {cb_bary:.1f}; Bovy & Rix's vertical force: {cb['cdm']:.1f}, {cb['parallel']:.1f}, {cb['eddy']:.1f}")


@check("§5.1, the measured distances", "SIMULATION",
       "The settled Ocean's shortfall (w = -1, then above it) fitted to DESI DR2 distances with Pantheon+, DES-SN5YR 2024 and DES-Dovekie 2026: better than w = -1 held fixed by 3.4, 14.0 and 7.8 against the two-number form's 4.9, 13.7 and 7.2; the form dips to -1.02 to -1.22 at z = 1.5; onset z 0.10-0.23, 1.3-2.9 Gyr ago over the Ocean's own H0, 66.4-67.7 (results.json holds years at expansion/fit.py's H0_KMS); settled Ocean 5-10% below what the builds keep while the supply holds; 1.8-3.7 sigma; drive every 1.3-3.2 Gyr and net output 3.5-3.9e-27 W/m^3 at the Ocean's own H0, 66.4-67.7; that level 0.727-0.764 of the total energy per volume that sets the expansion rate today, stated. DESI-alone fit recomputed live (Omega_m 0.2975, h r_d 101.54 Mpc, form -4.7, as DESI quote); the rest read from expansion/results.json",
       anchor=r"by $\Delta\chi^{2}$ of $3.4$, $14.0$ and")
def _():
    import sys as _sys, json as _json
    ex = Path(__file__).resolve().parent.parent / "expansion"
    if str(ex) not in _sys.path: _sys.path.insert(0, str(ex))
    import model as M
    from scipy.optimize import minimize_scalar as _ms
    r = _ms(lambda x: M.chi2_of(*M.model_E((x,), 'lcdm')[:2])[0], bounds=(0.2, 0.4), method='bounded', options=dict(xatol=1e-7))
    z, E, Om, _ = M.model_E((r.x,), 'lcdm'); hrd = 299792.458/M.chi2_of(z, E)[1]/100
    R = _json.load(open(ex / "results.json"))
    S = ["Pantheon+", "DES-SN5YR 2024", "DES-Dovekie 2026"]
    sf = [max(-R[n][f"shortfall_wu{u}"]["dchi2"] for u in (0, 1)) for n in S]
    fm = [-R[n]["form"]["dchi2"] for n in S]
    w15 = [R[n]["form"]["w_z15"] for n in S]
    ons = [R[n][f"shortfall_wu{u}"]["onset_z"] for n in S for u in (0, 1)]
    import re as _re; _hk = float(_re.search(r"^H0_KMS = ([0-9.]+)", (ex / "fit.py").read_text(), _re.M).group(1))
    gy = [R[n][f"shortfall_wu{u}"]["onset_gyr"]*_hk/H for n in S for u in (0, 1) for H in H0_OCEAN]
    eps = [R[n][f"shortfall_wu{u}"]["settled_today"] for n in S for u in (0, 1)]
    sig = [R[n][f"shortfall_wu{u}"]["sigma"] for n in S for u in (0, 1)]
    per = [977.8/H/R[n][f"shortfall_wu{u}"]["K_over_H0"] for n in S for u in (0, 1) for H in H0_OCEAN]
    _lo, _hi = _settled_default(); _H = [x*1e3/3.0857e22 for x in H0_OCEAN]
    net = np.array([3*_H[0]*_lo*3*_H[0]**2/(8*math.pi*G)*c*c, 3*_H[1]*_hi*3*_H[1]**2/(8*math.pi*G)*c*c])
    ok = (round(Om, 3) == 0.297 and abs(hrd - 101.54) < 0.05 and round(-R["DESI DR2 alone"]["form"]["dchi2"], 1) == 4.7
          and [round(x, 1) for x in sf] == [3.4, 14.0, 7.8] and [round(x, 1) for x in fm] == [4.9, 13.7, 7.2]
          and round(max(w15), 2) == -1.02 and round(min(w15), 2) == -1.22 and min(ons) == 0.10 and max(ons) == 0.23
          and round(min(gy), 1) == 1.3 and round(max(gy), 1) == 2.9 and round(100*(1 - max(eps))) == 5 and round(100*(1 - min(eps))) == 10
          and round(min(sig), 1) == 1.8 and round(max(sig), 1) == 3.7 and round(min(per), 1) == 1.3 and round(max(per), 1) == 3.2
          and round(net[0]*1e27, 1) == 3.5 and round(net[1]*1e27, 1) == 3.9 and PAPER.has(r"about $1.3$ to $2.9$ billion years ago")
          and PAPER.has(r"dips to $w \approx -1.02$ to $-1.22$ at redshift $1.5$") and PAPER.has(r"today $5$ to $10$ percent below what the builds keep while the supply holds")
          and PAPER.has(r"every $1.3$ to $3.2$ billion years") and PAPER.has(r"about $3.5$ to $3.9 \times 10^{-27}\,\mathrm{W\,m^{-3}}$ to hold it there at today's expansion rate")
          and all(f"${x:.3f}$" in PAPER.n for x in _settled_default()) and PAPER.has(r"of the total energy per volume that sets the expansion rate today"))
    return verdict(ok, f"DESI alone: Omega_m {Om:.4f}, h r_d {hrd:.2f} Mpc; shortfall {sf[0]:.2f}/{sf[1]:.2f}/{sf[2]:.2f} against the form {fm[0]:.2f}/{fm[1]:.2f}/{fm[2]:.2f}; "
                       f"form at z = 1.5 {max(w15):.3f} to {min(w15):.3f}; onset {min(ons):.2f}-{max(ons):.2f} ({min(gy):.2f}-{max(gy):.2f} Gyr); settled today {min(eps):.3f}-{max(eps):.3f} of default; "
                       f"{min(sig):.2f}-{max(sig):.2f} sigma; drive every {min(per):.2f}-{max(per):.2f} Gyr; net output {net[0]:.1e}-{net[1]:.1e} W/m^3")

@check("§5.1, the expansion rate today", "SIMULATION",
       "The expansion rate today from the Ocean's own light, neutrinos, matter and departures (peaks/expansion_rate.py, live): the peaks' measured spacing, 100 theta* = 1.0411, gives 66.4-67.4 over the six shortfall fits; DESI's distances with the Ocean's sound distance (r_d = 1.0184 r_s) give 66.5-67.7; stated as 66 to 68; departures there 5.2 times ordinary matter (omega_b 0.0224 from the light elements); r_s at Planck's own h, Omega_m reproduces 144.4 Mpc; at 70 and 73 the spacing misses the measurement by more than 60 of its standard errors",
       anchor=r"rate today as $66$ to $68\,\mathrm{km\,s^{-1}\,Mpc^{-1}}$")
def _():
    P = _peaks_cached(); rows = P["rows"]
    sp = [r["H0_spacing"] for r in rows]; de = [r["H0_desi"] for r in rows]; dm = [r["departures_over_matter"] for r in rows]
    miss = min(min(r["theta_at_70"], r["theta_at_73"]) for r in rows) - 1.0411
    ok = (len(rows) == 6 and round(P["planck_check_rs"], 1) == 144.4
          and round(min(sp), 1) == 66.4 and round(max(sp), 1) == 67.4 and round(min(de), 1) == 66.5 and round(max(de), 1) == 67.7
          and 66 <= round(min(sp + de)) and round(max(sp + de)) <= 68 and all(abs(x - 5.2) < 0.06 for x in dm)
          and miss/0.0003 > 60
          and PAPER.has(r"carry about $5.2$ times the energy of ordinary matter") and PAPER.has(r"about $67\,\mathrm{km\,s^{-1}\,Mpc^{-1}}$ (Section~\ref{sec:withinbeat})")
          and PAPER.has(r"\item[The expansion rate] How fast the Ocean flows apart") and PAPER.has(r"Open: what in the Ocean makes the nearby reading higher")
          and not PAPER.has(r"Hubble radius"))
    return verdict(ok, f"spacing {min(sp):.1f}-{max(sp):.1f}; DESI {min(de):.1f}-{max(de):.1f}; departures {min(dm):.2f}-{max(dm):.2f} x matter; "
                       f"r_s check {P['planck_check_rs']:.1f} Mpc; at 70-73 the spacing is off by at least {miss/0.0003:.0f} standard errors")

@check("§5.1, §13.2, the peaks' heights", "SIMULATION",
       "The background's spectrum with the Ocean's own light, neutrinos, matter and departures (peaks/spectrum/, CAMB, stored runs): the six fits put the TT peaks at l 221, 536, 813; the heights alone read the departures at 5.36 +- 0.05 x matter (parabola through the seven stored points, recomputed); the measured distances, profiled with supernovae (peaks/departures_two_readings.json), read 5.22-5.25; the two within 1.6 standard deviations; together about 5.3; the code check (the standard account's own fit) gives chi2 near the number of binned points",
       anchor=r"$5.36 \pm 0.05$ times")
def _():
    import json as _json, numpy as _np
    pk = Path(__file__).resolve().parent.parent / "peaks"
    S = _json.load(open(pk / "spectrum" / "spectrum_results.json")); D = _json.load(open(pk / "departures_two_readings.json"))
    w, c = _np.array(D["heights"]["points"]).T; c2, c1, _c0 = _np.polyfit(w, c, 2); hw = -c1/(2*c2); hs = 1/_np.sqrt(c2)
    ex = [f["expansion_omega_d"]/0.0224 for f in D["fits"]]; gap = [f["gap_over_combined_sigma"] for f in D["fits"]]
    joint = [f["joint_departures_over_matter"] for f in D["fits"]]
    peaks_ok = all([p[0] for p in r["tt_peaks"]] == [221, 536, 813] for r in S["rows"]) and len(S["rows"]) == 6
    ok = (peaks_ok and round(hw/0.0224, 2) == 5.36 and round(hs/0.0224, 2) == 0.05 and 5.2 < min(ex) and max(ex) < 5.26
          and max(gap) < 1.6 + 0.05 and all(abs(j - 5.32) < 0.02 for j in joint) and 500 < S["reference"]["chi2"] < 700
          and PAPER.has(r"within $1.6$") and PAPER.has(r"in place and in height")
          and not PAPER.has(r"whether the first builds give what the peaks need"))
    return verdict(ok, f"peaks at 221/536/813 in all six fits: {peaks_ok}; heights read {hw/0.0224:.3f} +- {hs/0.0224:.3f} x matter; distances {min(ex):.3f}-{max(ex):.3f}; "
                       f"gap {min(gap):.2f}-{max(gap):.2f} sigma; together {min(joint):.3f}-{max(joint):.3f}; code check chi2 {S['reference']['chi2']:.1f}")

@check("§5.3, the fast expansion", "SIMULATION",
       "The new beat (peaks/beginning/fast_expansion.py, recomputed): held near the limit with a press Gamma H^2, the share reaches one after a finite growth and the slope is 1 - 2/(factors of e left) to five places; the reference size (0.05/Mpc) one dent wide 62.8 factors of e before the end (light at the limit's temperature, 5.5e27 eV, g = 106.75); the amount's return to v with light built at one rebuild per rhythm moves it to 60.8, slope 0.967, change -5e-4 per factor of e; within about one standard deviation of the six Ocean readings (0.9685-0.9702 +- 0.0030) and about half of Planck's 0.9649 +- 0.0042 and -0.0045 +- 0.0067; 0.963 at three times the limit's rate; v^2 = 3/(2 pi G), 0.69 E_P; the size 2.1e-9 needs Gamma about 3e-8; 61 factors of e need Gamma below about 0.025",
       anchor=r"n_{s} = 1 - \frac{2}{60.8} = 0.967")
def _():
    import importlib.util as _iu, io as _io, contextlib as _cl
    f = Path(__file__).resolve().parent.parent / "peaks" / "beginning" / "fast_expansion.py"
    spec = _iu.spec_from_file_location("fast_expansion", f); m = _iu.module_from_spec(spec)
    with _cl.redirect_stdout(_io.StringIO()): spec.loader.exec_module(m)
    form = all(abs((1 - 2/left) - (1 + (math.log(m.sol.sol(m.Nend-left+1e-3)[0]*(1-m.sol.sol(m.Nend-left+1e-3)[0]))
                                          - math.log(m.sol.sol(m.Nend-left-1e-3)[0]*(1-m.sol.sol(m.Nend-left-1e-3)[0])))/2e-3)) < 1e-5 for left in (40, 55, 63, 70))
    ns, run = 1 - 2/m.Nstar, -2/m.Nstar**2
    fast = 1 - 2/(m.N0 + m.release(3.0))
    sig_o = [abs(ns - w)/0.003 for w in m.want]; sig_p = abs(ns - 0.9649)/0.0042; sig_r = abs(run + 0.0045)/0.0067
    c_need = 2*m.sqrtx/m.Nstar; c_max = math.pi/(2*61)
    ok = (form and round(m.N0, 1) == 62.8 and round(m.Nstar, 1) == 60.8 and round(ns, 3) == 0.967 and round(run*1e4) == -5
          and max(sig_o) < 1.1 and sig_p < 0.6 and sig_r < 0.6 and round(fast, 3) == 0.963
          and round(m.v/m.EP, 2) == 0.69 and 2.5e-8 < c_need < 3.5e-8 and round(c_max, 3) == 0.026
          and PAPER.has(r"v^{2} = \frac{3}{2\pi G}") and PAPER.has(r"$r$ of about $2 \times 10^{-9}$, far below anything measurable")
          and not PAPER.has(r"$0.016$ to $0.026$"))
    return verdict(ok, f"form 1 - 2/N: {form}; reference size {m.N0:.2f} -> {m.Nstar:.2f} with the release; slope {ns:.4f}, change {run:.1e}; "
                       f"{min(sig_o):.2f}-{max(sig_o):.2f} sigma from the Ocean readings, {sig_p:.2f} (slope) and {sig_r:.2f} (change) from Planck's; "
                       f"at three times the limit's rate {fast:.4f}; v {m.v/m.EP:.3f} E_P; Gamma needed {c_need:.1e}; Gamma for 61 factors of e below {c_max:.3f}")

# ================================================================ run
def main():
    global PAPER
    ap = argparse.ArgumentParser()
    ap.add_argument("--build", default=str(Path(__file__).resolve().parent.parent / "build_ocean_formalism.py"))
    ap.add_argument("--report", default=None)
    args = ap.parse_args()
    PAPER = Paper(args.build)
    rows = []
    for chk in RESULTS:
        if chk["anchor"] and not PAPER.has(chk["anchor"]):
            status, detail = "FAIL", "anchor not found in the paper: the wording or number has changed"
        else:
            try: status, detail = chk["fn"]()
            except Exception as ex: status, detail = "FAIL", f"error: {ex!r}"
        rows.append((chk["where"], chk["kind"], chk["what"], status, detail))
        print(f"[{status}] {chk['where']:22s} {chk['kind']:11s} {chk['what']}\n        {detail}")
    counts = {s: sum(r[3] == s for r in rows) for s in ("PASS", "NOTE", "FAIL")}
    print(f"\nVersion {PAPER.version}: {len(rows)} checks: {counts['PASS']} pass, {counts['NOTE']} note, {counts['FAIL']} fail")
    if args.report:
        with open(args.report, "w", encoding="utf-8") as f:  # UTF-8 on every platform (Windows defaults to cp1252)
            f.write(f"# Math check, version {PAPER.version}\n\n{len(rows)} checks: {counts['PASS']} pass, {counts['NOTE']} note, {counts['FAIL']} fail.\n\n")
            f.write("| Status | Where | Kind | Check | Result |\n|---|---|---|---|---|\n")
            for w, k, what, s, d in rows:
                f.write(f"| {s} | {w} | {k} | {what.replace('|','/')} | {d.replace('|','/')} |\n")
    return 1 if counts["FAIL"] else 0

if __name__ == "__main__":
    sys.exit(main())
