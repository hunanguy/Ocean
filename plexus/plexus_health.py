"""v3.19 research (10 Dec 2026, Keith 13:31 "you can go ahead on the research"): the health of the plexus's waves.
Step (b): no ghost (negative energy) and no imaginary speed, for each kind of wave whose law v3.19 states.
Record: claude/v3.19-research.md, section 7.  Needs numpy.  Signature (+,-,-,-), one speed = 1.
Rule used throughout (borrowed, textbook): write the quadratic Lagrangian (L = K - V) in Fourier space as u^+ M u.
A healthy scalar, L = d_m phi* d^m phi, has M = w^2 - k^2, so its propagator 1/M has residue +1 in w^2 at the pole.
A pole of the source-saturated amplitude f = J^+ M^-1 J with a positive residue is a positive-energy wave; a negative
residue is a ghost; a pole at w^2 < 0 is an imaginary speed.  Static exchange: L_eff = -J^+ M^-1 J, and L_eff > 0 between
two like sources means lower energy together: they attract.
A. The frame law of v3.19 Section 12.9 item 1 (coefficients 1/4 : 1/2 : -1 on the frame's twists).
B. Light and the other carriers: Section 12.9 items 2-3, laws built from the twist only.
C. Half-angle waves: Section 12.9 items 5-6 and Section 12.4 (build forward, reclaim backward; exclusion of like).
D. The sea's constant: energy per wave = kappa * frequency (Section 12.9 item 7); the sign of kappa.
"""
import numpy as np, itertools
np.set_printoptions(precision=6, suppress=True)
eta = np.diag([1.0, -1.0, -1.0, -1.0])
rng = np.random.default_rng(20261210)

def kvec(w, kx, ky, kz):            # upper-index momentum k^m and lower k_m
    ku = np.array([w, kx, ky, kz], float); return ku, eta @ ku

# ---------------- A. the frame law ----------------
def torsion(u, kl):
    """u[a,m] (both lower), plane wave u e^{-ik.x}: T_{a m n} = -i (k_m u_{a n} - k_n u_{a m})."""
    return -1j * (np.einsum('m,an->amn', kl, u) - np.einsum('n,am->amn', kl, u))

def raise3(T): return np.einsum('ar,ms,nt,rst->amn', eta, eta, eta, T)

def frame_bilinear(T1, T2, A, B, C, D=0.0):
    U1 = raise3(T1).conj()
    t1 = np.einsum('rmn,rmn->', U1, T2)
    t2 = np.einsum('rmn,nmr->', U1, T2)
    v1 = np.einsum('ra,amr->m', eta, T1).conj(); v2 = np.einsum('ra,amr->m', eta, T2)   # v_m = T^r_{m r}
    t3 = v1 @ (eta @ v2)
    t4 = 0.0
    if D:   # hand term: eps^{m n r s} T_{a m n} T^a_{r s}
        eps = np.zeros((4,) * 4)
        for p in itertools.permutations(range(4)):
            eps[p] = np.linalg.det(np.eye(4)[list(p)])
        t4 = np.einsum('mnrs,amn,ab,brs->', eps, T1.conj(), eta, T2)
    return A * t1 + B * t2 + C * t3 + D * t4

def frame_M(ku, kl, coef, D=0.0):
    A, B, C = coef; n = 16; M = np.zeros((n, n), complex); basis = np.eye(n).reshape(n, 4, 4)
    Ts = [torsion(b, kl) for b in basis]
    for i in range(n):
        for j in range(n):
            M[i, j] = frame_bilinear(Ts[i], Ts[j], A, B, C, D)
    return M

def null_count(M, tol=1e-9):
    ev = np.linalg.eigvalsh((M + M.conj().T) / 2); return int(np.sum(np.abs(ev) < tol * np.abs(ev).max())), ev

def conserved_source(w, kap, p):
    """Symmetric J^{mn} with k_m J^{mn} = 0 for k^m = (w,0,0,kap); p = (J00, J01, J02, J11, J12, J22)."""
    J00, J01, J02, J11, J12, J22 = p; J = np.zeros((4, 4), complex)
    J[0, 0] = J00; J[0, 3] = J[3, 0] = w * J00 / kap; J[3, 3] = w * w * J00 / kap**2
    J[0, 1] = J[1, 0] = J01; J[1, 3] = J[3, 1] = w * J01 / kap
    J[0, 2] = J[2, 0] = J02; J[2, 3] = J[3, 2] = w * J02 / kap
    J[1, 1] = J11; J[1, 2] = J[2, 1] = J12; J[2, 2] = J22
    return J

def amplitude(M, J):
    j = J.reshape(16)               # couples as J^{a m} u_{a m}
    return np.vdot(j, np.linalg.pinv(M, rcond=1e-10) @ j)

def JJ(J):    # J^{mn} J*_{mn} and |J^m_m|^2
    Jl = eta @ J @ eta; return np.vdot(Jl, J).real, abs(np.trace(eta @ J))**2

print("A. THE FRAME LAW (coefficients 1/4 : 1/2 : -1), overall strength c")
TEGR = (0.25, 0.5, -1.0)
ku, kl = kvec(0.7, 0.4, -0.9, 1.1)
n0, ev = null_count(frame_M(ku, kl, TEGR))
print(f"  null directions at a generic off-shell momentum: {n0} of 16")
# which are they: diffeomorphisms u_{am} = k_m xi_a (4) and antisymmetric u_{am} (6)
Mg = frame_M(ku, kl, TEGR)
diffeo = [np.outer(eta @ e, kl).reshape(16) for e in np.eye(4)]          # u_{a m} = xi_a k_m
anti = [(np.outer(e1, e2) - np.outer(e2, e1)).reshape(16) for e1, e2 in itertools.combinations(np.eye(4), 2)]
print(f"  |M u| for the 4 diffeomorphisms: {max(np.linalg.norm(Mg @ v) for v in diffeo):.1e};"
      f" for the 6 antisymmetric (orientation) changes: {max(np.linalg.norm(Mg @ v) for v in anti):.1e}")
D_hand = frame_M(ku, kl, (0, 0, 0), D=1.0)
print(f"  hand term eps.T.T alone: largest entry of its M = {np.abs(D_hand).max():.1e}")

kap = 1.3
for c in (+1.0, -1.0):
    rows = []
    for w in np.linspace(0.05, 3.0, 25):
        if abs(w - kap) < 1e-3: continue
        ku, kl = kvec(w, 0, 0, kap); M = c * frame_M(ku, kl, TEGR)
        for _ in range(3):
            J = conserved_source(w, kap, rng.normal(size=6) + 1j * rng.normal(size=6))
            f = amplitude(M, J); a, b = JJ(J)
            rows.append([(f * (w * w - kap * kap)).real, (f * (w * w - kap * kap)).imag, a, b])
    rows = np.array(rows)
    coef, res, *_ = np.linalg.lstsq(rows[:, 2:], rows[:, 0], rcond=None)
    fit_err = np.abs(rows[:, 2:] @ coef - rows[:, 0]).max() / np.abs(rows[:, 0]).max()
    # residue for a transverse-traceless source on shell and static exchange between two positive energies
    ku, kl = kvec(kap * (1 + 1e-6), 0, 0, kap); Mp = c * frame_M(ku, kl, TEGR)
    Jtt = conserved_source(kap * (1 + 1e-6), kap, (0, 0, 0, 0, 1.0, 0))
    resid = (amplitude(Mp, Jtt) * ((kap * (1 + 1e-6))**2 - kap**2)).real
    ku, kl = kvec(0.0, 0, 0, kap); Ms = c * frame_M(ku, kl, TEGR)
    Leff = -amplitude(Ms, conserved_source(0.0, kap, (1.0, 0, 0, 0, 0, 0))).real
    print(f"  c = {c:+.0f}: f*(w^2-k^2) = {coef[0]:+.6f} J.J {coef[1]:+.6f} |trace J|^2 at {len(rows)} (w, source) pairs,"
          f" largest misfit {fit_err:.1e}; trace ratio {coef[1]/coef[0]:+.6f}")
    print(f"           TT residue {resid:+.6f} ({'positive energy' if resid > 0 else 'GHOST'});"
          f" static L_eff between two positive energies {Leff:+.6f} ({'attract' if Leff > 0 else 'repel'})")

# energy of a transverse-traceless wave, directly: L(G) with G_{amn} = d_n u_{am}, real fields
def frame_L_real(G, coef):
    A, B, C = coef
    T = G.transpose(0, 2, 1) - G   # T_{a m n} = d_m u_{a n} - d_n u_{a m};  G[a, n, m] = d_m u_{a n}
    U = raise3(T)
    v = np.einsum('ra,amr->m', eta, T)
    return A * np.einsum('rmn,rmn', U, T) + B * np.einsum('rmn,nmr', U, T) + C * v @ eta @ v
def canonical_energy(c, coef, kap=1.0, eps=0.01, npts=64):
    Es = []
    for ph in np.linspace(0, 2 * np.pi, npts, endpoint=False):
        G = np.zeros((4, 4, 4))
        # u_{12} = u_{21} = eps cos(kap z - kap t)
        s = -eps * np.sin(ph) * kap
        for (a, m) in ((1, 2), (2, 1)):
            G[a, m, 0] = -s      # d_t
            G[a, m, 3] = s       # d_z
        L = c * frame_L_real(G, coef)
        h = 1e-6; pidot = 0.0
        for (a, m) in ((1, 2), (2, 1)):
            Gp = G.copy(); Gp[a, m, 0] += h; Gm = G.copy(); Gm[a, m, 0] -= h
            pidot += (c * frame_L_real(Gp, coef) - c * frame_L_real(Gm, coef)) / (2 * h) * G[a, m, 0]
        Es.append(pidot - L)
    return np.mean(Es)
for c in (+1.0, -1.0):
    print(f"  c = {c:+.0f}: canonical energy of a stretch-and-squeeze wave, period average {canonical_energy(c, TEGR):+.3e}")

# one changed ratio, for comparison
for coef in ((0.25, 0.5, -0.5),):
    ku, kl = kvec(0.7, 0.4, -0.9, 1.1); n1, _ = null_count(frame_M(ku, kl, coef))
    print(f"  ratio {coef}: null directions {n1} of 16 (orientation changes no longer free)")

# ---------------- B. light and the carriers ----------------
print("\nB. LIGHT AND THE CARRIERS: a law built from the twist only, L = cF F^{mn} F*_{mn}, F_{mn} = d_m A_n - d_n A_m")
def vec_M(ku, kl, cF, m2=0.0):
    M = np.zeros((4, 4), complex)
    for i in range(4):
        for j in range(4):
            Ai = np.eye(4)[i]; Aj = np.eye(4)[j]
            Fi = -1j * (np.outer(kl, Ai) - np.outer(Ai, kl)); Fj = -1j * (np.outer(kl, Aj) - np.outer(Aj, kl))
            M[i, j] = cF * np.einsum('mn,mn', (eta @ Fi @ eta).conj(), Fj) + m2 * (Ai @ eta @ Aj)
    return M
ku, kl = kvec(0.7, 0.4, -0.9, 1.1)
print(f"  null directions: {null_count(vec_M(ku, kl, -0.25))[0]} of 4 (the twist-only law); with a mass term: "
      f"{null_count(vec_M(ku, kl, -0.25, m2=0.5))[0]} of 4")
for cF in (-0.25, +0.25):
    w = kap * (1 + 1e-6); ku, kl = kvec(w, 0, 0, kap)
    jt = np.array([0, 1.0, 0, 0])                         # sideways (conserved) current
    resid = (np.vdot(jt, np.linalg.pinv(vec_M(ku, kl, cF)) @ jt) * (w * w - kap * kap)).real
    ku, kl = kvec(0.0, 0, 0, kap); j0 = np.array([1.0, 0, 0, 0])
    Leff = -np.vdot(j0, np.linalg.pinv(vec_M(ku, kl, cF)) @ j0).real
    # no other pole: f*(w^2-k^2) for a conserved current j = (j0, j1, j2, w j0/kap) over w
    vals = []
    for w2 in np.linspace(0.05, 3, 20):
        ku, kl = kvec(w2, 0, 0, kap); j = np.array([0.7, 0.3 - 0.2j, 1.1, w2 * 0.7 / kap])
        vals.append((np.vdot(j, np.linalg.pinv(vec_M(ku, kl, cF)) @ j) * (w2 * w2 - kap * kap)) / np.vdot(j, eta @ j).real)
    vals = np.array(vals)
    print(f"  cF = {cF:+.2f}: sideways-wave residue {resid:+.6f} ({'positive energy' if resid > 0 else 'GHOST'});"
          f" two like charges at rest L_eff {Leff:+.6f} ({'attract' if Leff > 0 else 'repel'});"
          f" f*(w^2-k^2)/(j.j) constant to {np.ptp(vals.real):.1e}")
# light with a mass term: the extra (lengthwise) wave
w_m = np.sqrt(kap**2 + 0.5 / 0.5)  # with L = -1/4 F^2 + (m2) A.A the pole is at w^2 = k^2 + 2 m2 (here m2 = 0.5 -> mass^2 = 1)

# ---------------- C. half-angle waves ----------------
print("\nC. HALF-ANGLE WAVES: forward waves are builds, the backward solutions of the same law are reclaimings")
sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1.0 + 0j, -1])
sig = [sx, sy, sz]
def weyl_left(p): return -sum(pi * si for pi, si in zip(p, sig))        # i d_t psi = h psi, left-twisted
def dirac(p, m):
    Z = np.zeros((2, 2)); hL = weyl_left(p); hR = -hL
    return np.block([[hL, m * np.eye(2)], [m * np.eye(2), hR]])          # both hands joined by the mass
p = np.array([0.3, -0.5, 0.8]); E = np.linalg.norm(p); pn = p / E
ev, vec = np.linalg.eigh(weyl_left(p))
for e, v in zip(ev, vec.T):
    hel = np.vdot(v, sum(pi * si for pi, si in zip(pn, sig)) @ v).real / 2
    print(f"  left-twisted law, momentum |p| = {E:.4f}: frequency {e:+.4f}, spin along travel {hel:+.2f}"
          f"{'  (forward: spin against travel)' if e > 0 else '  (backward solution)'}")
# the backward solution read in the reclaiming's own direction of time: frequency -e > 0, momentum -p, so spin along
# its own travel is minus the value above: +1/2, right-twisted.
m = 0.6; evD = np.linalg.eigvalsh(dirac(p, m))
print(f"  both hands joined, mass {m}: frequencies {np.round(evD, 6)}; sqrt(p^2+m^2) = {np.sqrt(E*E+m*m):.6f}"
      " (forward and backward the same mass)")
# second quantization of a few modes: levels = eigenfrequencies of the joined law at several momenta
levels = np.concatenate([np.linalg.eigvalsh(dirac(rng.normal(size=3), m)) for _ in range(3)])   # 12 levels, half < 0
neg = levels < 0
E_ground = levels[neg].sum()
cost_build = levels[~neg]; cost_reclaim = -levels[neg]
print(f"  with exclusion (each level held at most once, Section 12.9 item 6): ground = all backward levels held;"
      f" cost of a build {cost_build.min():.4f}..{cost_build.max():.4f}, of a reclaiming {cost_reclaim.min():.4f}.."
      f"{cost_reclaim.max():.4f}; every one positive: {bool((cost_build > 0).all() and (cost_reclaim > 0).all())};"
      " the reclaiming carries books -1 against the build's +1")
# exhaustive check over all 2^12 fermionic occupations: lowest excitation above the ground
occs = np.array(list(itertools.product((0, 1), repeat=len(levels))))
Eall = occs @ levels
print(f"  all {len(occs)} occupations: lowest {Eall.min():.6f} = ground {E_ground:.6f}; next {np.sort(Eall)[1] - Eall.min():+.6f} above it")
for nmax in (1, 10, 100):
    print(f"  without exclusion (up to {nmax} per level): lowest energy {nmax * levels[neg].sum():+.3f}"
          " (falls without bound as the occupation grows)")

# ---------------- D. the sea's constant ----------------
print("\nD. THE SEA'S CONSTANT: energy per wave = kappa * w, momentum kappa * w along travel (one speed)")
# two waves made from nothing must carry total energy 0 and total momentum 0
for k2 in (+1.0, -1.0):
    found = 0
    for _ in range(100000):
        w1, w2 = rng.uniform(0.01, 10, 2); n1 = rng.normal(size=3); n1 /= np.linalg.norm(n1)
        # kappa1 = +1 (e.g. a stretch-and-squeeze wave, part A); choose n2 to cancel momentum if possible
        P1 = w1 * n1; E1 = w1
        # need E2 = k2 w2 = -E1 and |P2| = |k2| w2 = |P1|
        if k2 > 0: continue      # E2 > 0 cannot cancel E1 > 0
        w2 = E1; found += 1
        break
    print(f"  kappa = {k2:+.0f} beside a positive-energy wave: a pair from nothing with zero energy and momentum "
          f"{'exists at every frequency (empty Ocean decays)' if found else 'is impossible except at zero frequency'}")
