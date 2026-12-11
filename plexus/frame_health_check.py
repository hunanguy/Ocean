"""
Independent check of the linearized teleparallel law
    S = c * Int e * [ A T^{rmn}T_{rmn} + B T^{rmn}T_{nmr} + C T^r_{mr} T^{nm}_n ]
Signature: mostly-minus, eta = diag(+1,-1,-1,-1).  x^0 = t, units c_light = 1.
Fields: u_{a mu} (both indices lowered), e^a_mu = delta^a_mu + u^a_mu, flattened I = 4*a + mu.
Fourier: u(x) = u e^{-i k.x}, d_mu -> -i k_mu, so T_{r m n} = -i (k_m u_{r n} - k_n u_{r m}) = -i (K u)_{rmn}.
Hermitian form: L = T^dag Q T = u^dag (K^T Q K) u  ->  M = c * sym(K^T Q K)  (real symmetric for real k).
Source: L_int = J^{mu nu} u_{mu nu} + c.c.,  L_eff = -J^dag M^+ J,  f = J^dag M^+ J.
Healthy-scalar rule: L = 1/2 d phi d phi  ->  M = k^2 = w^2 - |k|^2, residue of 1/M in w^2 = +1 (positive).
Written from scratch; numpy only.
"""
import numpy as np, itertools, sys

g = np.array([1., -1., -1., -1.])           # diag of eta (and of eta^{-1})
OUT = []
def say(*a):
    s = " ".join(str(x) for x in a); print(s); OUT.append(s)

# ---------- torsion-quadratic forms on the 64-dim space T_{rmn} (all lower) ----------
def tidx(r, m, n): return 16*r + 4*m + n
def Qforms():
    Q1 = np.zeros((64, 64)); Q2 = np.zeros((64, 64)); Q3 = np.zeros((64, 64)); Q4 = np.zeros((64, 64))
    for r, m, n in itertools.product(range(4), repeat=3):
        s = g[r]*g[m]*g[n]
        Q1[tidx(r, m, n), tidx(r, m, n)] += s              # T^{rmn} S_{rmn}
        Q2[tidx(r, m, n), tidx(n, m, r)] += s              # T^{rmn} S_{nmr}
    # Q3: T^r_{m r} S^{n m}_n = sum_m g_m v_m(T) v_m(S), v_m(T) = sum_r g_r T_{r m r}
    for m in range(4):
        for r in range(4):
            for n in range(4):
                Q3[tidx(r, m, r), tidx(n, m, n)] += g[m]*g[r]*g[n]
    # parity-odd: eps^{mnrs} T_{a m n} S^a_{r s}
    for a in range(4):
        for p in itertools.permutations(range(4)):
            sgn = np.linalg.det(np.eye(4)[list(p)])
            m, n, r, s_ = p
            Q4[tidx(a, m, n), tidx(a, r, s_)] += g[a]*sgn
    sym = lambda X: 0.5*(X + X.T)
    return sym(Q1), sym(Q2), sym(Q3), sym(Q4)
Q1, Q2, Q3, Q4 = Qforms()

def Kmat(kup):
    """T_{rmn} = -i (K u)_{rmn}; kup = k^mu (may be complex)."""
    kl = g*np.asarray(kup)
    K = np.zeros((64, 16), dtype=complex)
    for r, m, n in itertools.product(range(4), repeat=3):
        K[tidx(r, m, n), 4*r + n] += kl[m]
        K[tidx(r, m, n), 4*r + m] -= kl[n]
    return K

def Mmat(kup, A, B, C, c=1.0, D=0.0):
    K = Kmat(kup)
    Q = A*Q1 + B*Q2 + C*Q3 + D*Q4
    M = c * (K.T @ Q @ K)       # analytic (transpose, not dagger) -> correct continuation in complex w
    return 0.5*(M + M.T)

TEGR = (0.25, 0.5, -1.0)
ALT = (0.25, 0.5, -0.5)

# ---------- gauge generators ----------
def R_diffeo(kup):
    kl = g*np.asarray(kup); R = np.zeros((16, 4), dtype=complex)
    for a in range(4):
        for m in range(4): R[4*a + m, a] = kl[m]          # u_{a mu} = k_mu xi_a
    return R
_EPS = np.zeros((4, 4, 4, 4))
for _p in itertools.permutations(range(4)):
    _EPS[_p] = np.linalg.det(np.eye(4)[list(_p)])
def R_dual(kup):
    """antisymmetric u_{a mu} = eps_{a mu nu rho} k^nu zeta^rho (rank 3; a subset of local Lorentz)."""
    ku = np.asarray(kup, dtype=complex); R = np.zeros((16, 4), dtype=complex)
    for r in range(4):
        z = np.zeros(4); z[r] = 1
        R[:, r] = np.einsum('amnr,n,r->am', _EPS, ku, z).reshape(16)
    return R
def R_lorentz():
    R = np.zeros((16, 6)); j = 0
    for a in range(4):
        for b in range(a + 1, 4):
            R[4*a + b, j] = 1; R[4*b + a, j] = -1; j += 1
    return R

def null_report(name, A, B, C, c=1.0, rng=np.random.default_rng(1)):
    kup = rng.normal(size=4)
    k2 = kup @ (g*kup)
    M = Mmat(kup, A, B, C, c).real
    herm = np.abs(M - M.T).max()
    sv = np.linalg.svd(M, compute_uv=False)
    tol = 1e-10*sv[0]
    nnull = int(np.sum(sv < tol))
    U, s, Vt = np.linalg.svd(M)
    N = Vt[s < tol].T                                        # null basis
    RD = R_diffeo(kup).real; RA = R_lorentz()
    resD = np.abs(M @ RD).max(); resA = np.abs(M @ RA).max()
    RDu = R_dual(kup).real; resDu = np.abs(M @ RDu).max()
    # is the null space exactly span(diffeo [+ lorentz])?
    span_DA = np.linalg.matrix_rank(np.hstack([RD, RA]), tol=1e-9)
    in_null_D = np.linalg.norm(RD - N @ (N.T @ RD)) if nnull else np.nan
    if nnull:
        cand = np.hstack([RD, RA]) if resA < 1e-9*sv[0] else (np.hstack([RD, RDu]) if resDu < 1e-9*sv[0] else RD)
        rank_union = np.linalg.matrix_rank(np.hstack([N, cand]), tol=1e-8)
    else:
        rank_union = 0
    eig = np.linalg.eigvalsh(M)
    say(f"[{name}] generic k^mu={np.round(kup,3)}, k^2={k2:.4f}: max|M-M^T|={herm:.1e}; "
        f"singular values (sorted) = {np.array2string(np.sort(sv), precision=3)}")
    say(f"[{name}]   null directions = {nnull} (tol 1e-10*smax); |M.diffeo|max={resD:.1e}, "
        f"|M.antisym|max={resA:.1e}; |M.eps(k,zeta)|max={resDu:.1e}; dim span(diffeo+antisym)={span_DA}; "
        f"rank[null | gauge candidates]={rank_union} (equals null count => null space is exactly those)")
    say(f"[{name}]   nonzero eigenvalue signs: +{int(np.sum(eig > tol))} / -{int(np.sum(eig < -tol))}")
    say(f"[{name}]   antisym-subspace ∩ null = {6 + nnull - np.linalg.matrix_rank(np.hstack([N, RA]), tol=1e-8) if nnull else 0} dims")
    return nnull, ("lorentz" if resA < 1e-9*sv[0] else ("dual" if resDu < 1e-9*sv[0] else "none"))

# ---------- conserved symmetric sources at k^mu = (w,0,0,kap) ----------
LABELS = ["J11", "J22", "J12", "a1(J01=kap,J31=w)", "a2(J02=kap,J32=w)", "b(J00=kap^2,J03=kap w,J33=w^2)"]
def J_basis(w, kap=1.0):
    Js = []
    def S(): return np.zeros((4, 4), dtype=complex)
    X = S(); X[1, 1] = 1; Js.append(X)
    X = S(); X[2, 2] = 1; Js.append(X)
    X = S(); X[1, 2] = X[2, 1] = 1; Js.append(X)
    for i in (1, 2):
        X = S(); X[0, i] = X[i, 0] = kap; X[3, i] = X[i, 3] = w; Js.append(X)
    X = S(); X[0, 0] = kap**2; X[0, 3] = X[3, 0] = kap*w; X[3, 3] = w**2; Js.append(X)
    return Js

def check_conservation(w=0.37 + 0.2j, kap=1.0):
    kl = g*np.array([w, 0, 0, kap])
    return max(np.abs(kl @ J).max() for J in J_basis(w, kap))

def Fmatrix(w, A, B, C, c=1.0, kap=1.0, lorentz_gauge=True, lam=1.0):
    """F_AB(w) = J_A^T x_B, M x_B = J_B, solved with gauge fixing F = R^T (result is F-independent
    because J is gauge-invariant; analytic in w)."""
    kup = np.array([w, 0, 0, kap], dtype=complex)
    M = Mmat(kup, A, B, C, c)
    R = R_diffeo(kup)
    if lorentz_gauge == "lorentz" or lorentz_gauge is True: R = np.hstack([R, R_lorentz()])
    elif lorentz_gauge == "dual": R = np.hstack([R, R_dual(kup)])
    Mg = M + lam*(R @ R.T)
    Jv = np.array([J.reshape(16) for J in J_basis(w, kap)]).T   # 16x6, J^{a mu} at I=4a+mu
    X = np.linalg.solve(Mg, Jv)
    return Jv.T @ X

def F_pinv(w, A, B, C, c=1.0, kap=1.0):
    """Same with the Moore-Penrose pseudo-inverse (real w only)."""
    kup = np.array([w, 0, 0, kap]); M = Mmat(kup, A, B, C, c).real
    Jv = np.array([J.reshape(16).real for J in J_basis(w, kap)]).T
    Mp = np.linalg.pinv(M, rcond=1e-10)
    inrange = np.abs(M @ Mp @ Jv - Jv).max()
    return Jv.T @ Mp @ Jv, inrange

def laurent(fun, center, r, N=512, nneg=6, npos=8):
    th = 2*np.pi*np.arange(N)/N
    z = center + r*np.exp(1j*th)
    vals = np.array([fun(zz) for zz in z])           # shape (N, ...)
    out = {}
    for n in range(-nneg, npos + 1):
        ph = np.exp(-1j*n*th).reshape((N,) + (1,)*(vals.ndim - 1))
        out[n] = (vals*ph).mean(axis=0) / r**n
    return out

def analyse(name, A, B, C, c=1.0, lorentz_gauge=True):
    say(f"\n===== {name}: A:B:C = {A}:{B}:{C}, c = {c:+g} =====")
    kap = 1.0
    Ff = lambda w: Fmatrix(w, A, B, C, c, kap, lorentz_gauge)
    # cross-check the gauge-fixed solve against the pseudo-inverse at real off-shell w
    for w in (0.0, 0.3, 1.7):
        Fp, inr = F_pinv(w, A, B, C, c, kap)
        say(f"  pinv vs gauge-fixed at w={w}: max|diff|={np.abs(Fp - Ff(w)).max():.1e}, "
            f"|M M^+ J - J|={inr:.1e}")
    # poles anywhere: Laurent coefficients of g(w) = F(w)(w^2-kap^2) on circles about 0
    gfun = lambda w: Ff(w)*(w**2 - kap**2)
    g2fun = lambda w: Ff(w)*(w**2 - kap**2)**2
    for lab, fun in (("F*(w^2-k^2)", gfun), ("F*(w^2-k^2)^2", g2fun)):
        rows = []
        for r in (0.3, 0.9, 1.1, 1.5, 3.0, 10.0):
            L = laurent(fun, 0.0, r)
            neg = max(np.abs(L[n]).max() for n in range(-6, 0))
            scale = max(np.abs(L[n]).max() for n in range(0, 9))
            rows.append(f"r={r}: max|c_-n|={neg:.1e} (scale {scale:.1e})")
        say(f"  {lab}: " + "; ".join(rows))
    # also F itself, to show where poles of F are
    rows = []
    for r in (0.3, 0.9, 1.1, 3.0, 10.0):
        L = laurent(Ff, 0.0, r)
        rows.append(f"r={r}: max|c_-n|={max(np.abs(L[n]).max() for n in range(-6, 0)):.1e}")
    say("  F itself: " + "; ".join(rows))
    # pole order and residue at w = +kap (in w), then in w^2: R_z = 2 kap Res_w
    Lp = laurent(Ff, kap, 0.05, nneg=4, npos=2)
    for n in (-4, -3, -2):
        say(f"  around w=+kap: max|coef (w-kap)^{n}| = {np.abs(Lp[n]).max():.1e}")
    Rz = 2*kap*Lp[-1]
    Rz = 0.5*(Rz + Rz.T)
    say("  residue matrix in w^2 at w^2=|k|^2 (rows/cols = " + ", ".join(LABELS) + "):")
    for i in range(6):
        say("    " + " ".join(f"{Rz[i, j].real:+.6f}" for j in range(6)) +
            f"   (max imag {np.abs(Rz[i]).imag.max() if False else np.abs(Rz[i].imag).max():.0e})")
    ev = np.linalg.eigvalsh(Rz.real)
    say(f"  residue eigenvalues: {np.array2string(ev, precision=6)}")
    # TT source: J12 (= u_xy coupling) and J11-J22
    v_tt = np.array([0, 0, 1, 0, 0, 0.]); v_plus = np.array([1, -1, 0, 0, 0, 0.]); v_tr = np.array([1, 1, 0, 0, 0, 0.])
    for lab, v in (("TT cross (J12=J21=1)", v_tt), ("TT plus (J11=-J22=1)", v_plus), ("transverse trace (J11=J22=1)", v_tr)):
        say(f"  residue(w^2) for {lab}: {v @ Rz.real @ v:+.6f}")
    # static source J^00
    rows = []
    for kk in (0.5, 1.0, 2.0):
        Fs = Fmatrix(0.0, A, B, C, c, kk, lorentz_gauge)[5, 5] / kk**4    # basis b has J00 = kap^2
        Fp, _ = F_pinv(0.0, A, B, C, c, kk); Fp = Fp[5, 5] / kk**4
        rows.append(f"|k|={kk}: f={Fs.real:+.6f} (pinv {Fp:+.6f}), f*|k|^2={Fs.real*kk**2:+.6f}")
    say("  static J^00=1: " + "; ".join(rows))
    fst = (Fmatrix(0.0, A, B, C, c, 1.0, lorentz_gauge)[5, 5]).real
    say(f"  static L_eff = -f = {-fst:+.6f}  ->  {'ATTRACTION' if -fst > 1e-12 else ('REPULSION' if -fst < -1e-12 else 'NO STATIC FORCE (f=0)')} "
        f"(L_eff(r) = +alpha/(4 pi r) with alpha = -f*|k|^2 = {-fst:+.6f})")
    # static source along a generic spatial direction, direct pseudo-inverse
    kv = np.array([0.31, -0.52, 0.77]); kv = 1.3*kv/np.linalg.norm(kv)
    Mst = Mmat(np.r_[0.0, kv], A, B, C, c).real
    Jst = np.zeros(16); Jst[0] = 1.0
    say(f"  static J^00=1 at generic spatial k (|k|=1.3) via pinv: f*|k|^2 = {Jst @ np.linalg.pinv(Mst, rcond=1e-10) @ Jst * 1.3**2:+.6f}")
    # compare with GR form f = alpha (J.J - 1/2 J^2)/k^2 at a generic off-shell real w
    w = 0.43
    Fw = Ff(w).real
    def contr(J1, J2):
        Jl1 = g[:, None]*J1*g[None, :]
        return (Jl1*J2).sum().real, (g*np.diag(J1)).sum().real*(g*np.diag(J2)).sum().real
    Js = J_basis(w, kap); k2 = w**2 - kap**2
    GRf = np.array([[contr(Js[i], Js[j])[0] - 0.5*contr(Js[i], Js[j])[1] for j in range(6)] for i in range(6)]) / k2
    ratio = Fw / np.where(np.abs(GRf) > 1e-12, GRf, np.nan)
    say(f"  F / [(J.J - J^2/2)/k^2] at w={w}: entries ratio min {np.nanmin(ratio):+.6f} max {np.nanmax(ratio):+.6f}; "
        f"zero-pattern agreement max|F| where GR form=0: {np.abs(np.where(np.abs(GRf) <= 1e-12, Fw, 0)).max():.1e}")
    GRf2 = np.array([[contr(Js[i], Js[j])[0] - 1.0*contr(Js[i], Js[j])[1] for j in range(6)] for i in range(6)]) / k2
    a = np.sum(Fw*GRf2)/np.sum(GRf2*GRf2)
    say(f"  best fit F = alpha*(J.J - 1/2 J^2)/k^2: alpha={np.sum(Fw*GRf)/np.sum(GRf*GRf):+.6f}, resid {np.abs(Fw - np.sum(Fw*GRf)/np.sum(GRf*GRf)*GRf).max():.1e};"
        f"  F = beta*(J.J - J^2)/k^2: beta={a:+.6f}, resid {np.abs(Fw - a*GRf2).max():.1e}")
    return Rz.real, fst

# ---------- canonical energy of a TT plane wave (real space) ----------
def energy_TT(A, B, C, c, eps=1e-1, k=1.3, N=64):
    # D[nu, a, mu] = d_nu u_{a mu};  L(D) = c (A Q1 + B Q2 + C Q3)[T(D)], T_{rmn} = D[m,r,n] - D[n,r,m]
    def T_of_D(D):
        T = np.zeros(64)
        for r, m, n in itertools.product(range(4), repeat=3):
            T[tidx(r, m, n)] = D[m, r, n] - D[n, r, m]
        return T
    Q = c*(A*Q1 + B*Q2 + C*Q3)
    Lf = lambda D: T_of_D(D) @ Q @ T_of_D(D)
    # Hessian H with L = D.H.D (exact polarisation of a quadratic)
    E = np.eye(64).reshape(64, 4, 4, 4)
    Ld = np.array([Lf(E[i]) for i in range(64)])
    H = np.zeros((64, 64))
    for i in range(64):
        for j in range(i, 64):
            H[i, j] = H[j, i] = 0.5*(Lf(E[i] + E[j]) - Ld[i] - Ld[j])
    hs, Ls = [], []
    for ph in 2*np.pi*np.arange(N)/N:            # phase = k z - k t
        s = np.sin(ph)
        D = np.zeros((4, 4, 4))
        for (a, m) in ((1, 2), (2, 1)):
            D[0, a, m] = eps*k*s                 # d_t  of eps cos(kz-kt)
            D[3, a, m] = -eps*k*s                # d_z
        Dv = D.reshape(64)
        grad = 2*H @ Dv
        pi = grad.reshape(4, 4, 4)[0]            # dL/d(d_0 u_{a mu})
        L = Dv @ H @ Dv
        hs.append((pi*D[0]).sum() - L); Ls.append(L)
    # on-shell check of the wave in Fourier space
    kup = np.array([k, 0, 0, k]); M = Mmat(kup, A, B, C, c).real
    u = np.zeros(16); u[4*1 + 2] = u[4*2 + 1] = 1
    return np.mean(hs), np.mean(Ls), np.abs(M @ u).max(), eps**2*k**2

if __name__ == "__main__":
    say("Signature mostly-minus eta=diag(+,-,-,-); u_{a mu} lowered; Fourier d_mu -> -i k_mu; "
        "k^mu=(w,0,0,|k|) with |k|=1 unless stated; L = u^dag M u; f = J^dag M^+ J; L_eff = -f.")
    say(f"source conservation check max|k_mu J^mu nu| = {check_conservation():.1e}")
    say("\n--- Task 1 / 5: null directions at generic off-shell k ---")
    nT, lorT = null_report("TEGR 1/4:1/2:-1, c=+1", *TEGR, c=1.0)
    nTm, _ = null_report("TEGR 1/4:1/2:-1, c=-1", *TEGR, c=-1.0)
    nA, lorA = null_report("ALT 1/4:1/2:-1/2, c=+1", *ALT, c=1.0)
    say("\n--- Task 6: parity-odd term eps^{mnrs} T_{a mn} T^a_{rs} ---")
    rng = np.random.default_rng(7)
    mx = 0; mq = 0
    for _ in range(5):
        kup = rng.normal(size=4)
        K = Kmat(kup).real
        mx = max(mx, np.abs(K.T @ Q4 @ K).max())
        mq = max(mq, np.abs(Mmat(kup, *TEGR, 1.0, D=3.7) - Mmat(kup, *TEGR, 1.0)).max())
    say(f"max|K^T Q_eps K| over 5 random k = {mx:.1e}; max|M(D=3.7)-M(D=0)| = {mq:.1e}; |Q_eps| itself max = {np.abs(Q4).max():.0f} (nonzero form, zero on torsions of the type k^[m u^n])")
    say("\n--- Tasks 2-3 ---")
    R1, s1 = analyse("TEGR", *TEGR, c=+1.0, lorentz_gauge=lorT)
    R2, s2 = analyse("TEGR sign flipped", *TEGR, c=-1.0, lorentz_gauge=lorT)
    R3, s3 = analyse("ALT", *ALT, c=+1.0, lorentz_gauge=lorA)
    R4, s4 = analyse("ALT sign flipped", *ALT, c=-1.0, lorentz_gauge=lorA)
    say("\n--- Task 4: canonical energy of u_xy=u_yx=eps cos(kz-kt), period average ---")
    for c in (+1.0, -1.0):
        h, L, onsh, scale = energy_TT(*TEGR, c)
        say(f"TEGR c={c:+g}: <H> = {h:+.6e} = {h/scale:+.6f} * eps^2 k^2; <L> = {L:+.1e}; |M(k on-shell) u_TT| = {onsh:.1e}")
    say("\n(see report for verdicts)")
    with open("frame_health_check_results.txt", "w") as fh:
        fh.write("\n".join(OUT) + "\n")
