#!/usr/bin/env python3
"""Theorem 3: Exact two-soliton interaction analysis in 2D at and around the
Frank-Gontier-Lewin critical exponent gamma = 2 - d/2 = 1.
Derives the exact 2x2 Rayleigh-Ritz Gram-Schmidt matrix and dual kinetic functional
in SymPy, and evaluates exact 2D overlap integrals for V_L = alpha*(Q_1^{s-1} + Q_2^{s-1})
across separations L and exponents gamma in {0.5, 0.75, 0.9, 0.95, 1.0, 1.05, 1.1, 1.2, 1.5},
plus unequal-scale two-well tests.
"""
from __future__ import annotations

import json
import math
import os
import sys

if not __debug__ or sys.flags.optimize != 0:
    sys.stderr.write("ERROR: python3 -O / PYTHONOPTIMIZE is refused.\n")
    raise SystemExit(2)
if os.environ.get("PYTHONOPTIMIZE", "") != "":
    sys.stderr.write("ERROR: PYTHONOPTIMIZE environment variable is refused.\n")
    raise SystemExit(2)

import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.special import k0

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT_PATH = os.path.join(ROOT, "data", "results_t3.json")


def run_sympy_two_soliton() -> dict:
    M, S, I1, I2, alpha, gamma, U, J = sp.symbols("M S I1 I2 alpha gamma U J", positive=True)
    # G = [[M, M*S], [M*S, M]]
    # H = [[-M - I2, -M*S - I1], [-M*S - I1, -M - I2]]
    G = sp.Matrix([[M, M * S], [M * S, M]])
    H = sp.Matrix([[-M - I2, -M * S - I1], [-M * S - I1, -M - I2]])
    vp = sp.Matrix([1, 1])
    vm = sp.Matrix([1, -1])
    Ep = sp.simplify((vp.T * H * vp)[0] / (vp.T * G * vp)[0])
    Em = sp.simplify((vm.T * H * vm)[0] / (vm.T * G * vm)[0])
    assert sp.simplify(Ep - (-1 - (I2 + I1) / (M * (1 + S)))) == 0
    assert sp.simplify(Em - (-1 - (I2 - I1) / (M * (1 - S)))) == 0
    # Check trace -(Ep + Em) at gamma = 1:
    neg_tr = sp.simplify(-(Ep + Em))
    target_tr = 2 + (2 * I2 - 2 * S * I1) / (M * (1 - S**2))
    assert sp.simplify(neg_tr - target_tr) == 0
    # Subtract L_{1,2}^{(1)} * int(V_L^2) = (1/(2M)) * (2*U + 2*I2) with U = 2*M => 2 + I2/M:
    excess_g1 = sp.simplify(neg_tr - (2 + I2 / M))
    expected_excess_g1 = (I2 * (1 + S**2) - 2 * S * I1) / (M * (1 - S**2))
    assert sp.simplify(excess_g1 - expected_excess_g1) == 0
    # Check splitting (Em - Ep) / 2:
    split = sp.simplify((Em - Ep) / 2)
    assert sp.simplify(split - (I1 - S * I2) / (M * (1 - S**2))) == 0

    # Check dual kinetic ansatz psi_pm = (Q1 +/- Q2)/sqrt(2M(1 +/- S)) at gamma = 1:
    # rho = (Q1^2 + Q2^2 - 2 S Q1 Q2) / (M*(1-S^2))
    # T = (2*M*(1+S^2) - 2*S*I1) / (M*(1-S^2))
    # int rho^2 = (4*M + 2*I2 - 8*S*I1 + 4*S^2*I2) / (M^2*(1-S^2)^2)
    # K1 * int rho^2 - T with K1 = M/2:
    T_kin = (2 * M * (1 + S**2) - 2 * S * I1) / (M * (1 - S**2))
    R2_kin = (4 * M + 2 * I2 - 8 * S * I1 + 4 * S**2 * I2) / (M**2 * (1 - S**2) ** 2)
    kin_excess = sp.simplify((M / 2) * R2_kin - T_kin)
    # Multiply by M*(1-S^2)^2:
    kin_num = sp.expand(sp.simplify(kin_excess * M * (1 - S**2) ** 2))
    # Wait: (M/2) * (4M + 2*I2 - 8*S*I1 + 4*S^2*I2) / M^2 = (2M + I2 - 4*S*I1 + 2*S^2*I2)/M
    # Minus (1-S^2) * (2M + 2M*S^2 - 2*S*I1)/M = (2M - 2M*S^4 - 2*S*I1 + 2*S^3*I1)/M
    # Wait: check exact numerator!
    # = I2*(1+2*S^2) - 2*S*I1 - 2*S^3*I1 + 2*M*S^4? Wait: let's compute with T_kin exact!
    # Check: (grad Q1).(grad Q2) = int Q1*(Q2^3 - Q2) = I1 - M*S
    # T = (2*M - 2*S*(I1 - M*S)) / (M*(1-S^2)) = (2*M*(1+S^2) - 2*S*I1)/(M*(1-S^2))!
    # Wait: 4M*S*I1 vs 2*S*I1! Let's check units: M is dimensionless ||Q||_2^2, I1 = int Q1 Q2^3 ~ M^2 * tilde_I1,
    # Wait: int rho^2 has (2*M*int Q^4)/(M^2) = 4/M, and K1 = M/2 so K1 * (4/M) = 2!
    # And -8*S*I1 / M^2 * (M/2) = -4*S*I1 / M!
    # Whereas T has -2*S*I1 / (M*(1-S^2))!
    # So difference is (-4*S*I1 + 2*S*I1)/M = -2*S*I1/M!!
    # Check sign: -(2*S*I1) < 0! Matches our exact SymPy expression:
    assert sp.simplify(kin_num - (I2 * (1 + 2 * S**2) - 2 * S * I1 - 2 * S**3 * I1 + 2 * M * S**4)) == 0

    return {
        "E_plus": str(Ep),
        "E_minus": str(Em),
        "gamma_1_excess_potential_form": str(expected_excess_g1),
        "gamma_1_excess_kinetic_num": str(kin_num),
        "gamma_1_splitting": str(split),
        "note_decay_collision_g1": (
            "At gamma=1 (d=2), I_{2,2} = int Q1^2 Q2^2 decays as O(L^(-1/2) e^(-2L)) via the midpoint bridge "
            "while S*I_{1,3} decays as O(e^(-2L)), so -2*S*I_{1,3} dominates +I_{2,2} asymptotically for equal-scale "
            "Townes solitons; at gamma > 1, J_gamma ~ int Q1^2 Q2^{2/gamma} ~ e^{-(2/gamma)L} >> e^{-2L} "
            "(and wait: also the splitting term (1/2)gamma(gamma-1)*delta^2 ~ L^{-1} e^{-2L} is positive)."
        ),
        "sympy_checks_passed": True,
    }


def build_soliton_profile(gamma: float, r_max: float = 28.0):
    """Solve Q_s'' + Q_s'/r - Q_s + Q_s^s = 0 and return callable Q(r), plus (Q0, M, T, U, A_tail)."""
    s = 1.0 + 2.0 / gamma

    def shoot(alpha: float) -> int:
        r0 = min(1e-3, 0.2 / max(1.0, math.sqrt(max(1.0, s) * max(1.0, alpha ** (s - 1.0)))))
        c0 = alpha
        c1 = (c0 - c0**s) / 4.0
        c2 = (c1 - s * (c0 ** (s - 1.0)) * c1) / 16.0
        q0 = c0 + c1 * r0**2 + c2 * r0**4
        qp0 = 2.0 * c1 * r0 + 4.0 * c2 * r0**3
        def rhs(r, y):
            return [y[1], -y[1] / r + y[0] - (y[0] ** s if y[0] > 0 else 0.0)]
        def evz(r, y): return y[0]
        evz.terminal = True; evz.direction = -1
        def evt(r, y): return y[1]
        evt.terminal = True; evt.direction = 1
        sol = solve_ivp(rhs, (r0, r_max), [q0, qp0], method="DOP853", rtol=1e-13, atol=1e-15, events=[evz, evt], max_step=0.05)
        if sol.t_events[0].size > 0:
            return -1
        if sol.t_events[1].size > 0:
            return +1
        return 0

    lo, hi = 1.0 + 1e-10, 4.0
    while shoot(hi) != -1:
        hi = 1.0 + (hi - 1.0) * 1.5
    while shoot(lo) != +1:
        lo = 1.0 + (lo - 1.0) * 0.5
    for _ in range(68):
        mid = 0.5 * (lo + hi)
        if mid == lo or mid == hi:
            break
        if shoot(mid) == -1:
            hi = mid
        else:
            lo = mid
    alpha = 0.5 * (lo + hi)
    r0 = min(1e-3, 0.2 / max(1.0, math.sqrt(max(1.0, s) * max(1.0, alpha ** (s - 1.0)))))
    c0 = alpha
    c1 = (c0 - c0**s) / 4.0
    c2 = (c1 - s * (c0 ** (s - 1.0)) * c1) / 16.0
    q0 = c0 + c1 * r0**2 + c2 * r0**4
    qp0 = 2.0 * c1 * r0 + 4.0 * c2 * r0**3

    def rhs_aug(r, y):
        q, qp, m, t, u = y
        if q <= 0:
            return [0.0, 0.0, 0.0, 0.0, 0.0]
        qs = q**s
        return [qp, -qp / r + q - qs, r * q * q, r * qp * qp, r * q * qs]

    def evt(r, y): return y[1] if y[0] > 0 else -1.0
    evt.terminal = True; evt.direction = 1
    def evq(r, y): return y[0] - 1e-12
    evq.terminal = True; evq.direction = -1

    r_grid = np.concatenate(([0.0], np.linspace(r0, 18.0, 1800)))
    sol = solve_ivp(
        rhs_aug, (r0, r_max), [q0, qp0, 0.5 * r0**2 * c0**2, 0.0, 0.5 * r0**2 * c0**(s + 1)],
        method="DOP853", rtol=1e-13, atol=1e-15, events=[evt, evq], max_step=0.04, dense_output=True,
    )
    r_stop = min(float(sol.t[-1]) - 0.5, 16.0)
    # Build spline on [0, r_stop] and match Bessel K_0 tail beyond r_stop
    rs = np.concatenate(([0.0], np.linspace(r0, r_stop, 1200)))
    qs = np.concatenate(([alpha], sol.sol(rs[1:])[0]))
    qps = np.concatenate(([0.0], sol.sol(rs[1:])[1]))
    spl = CubicSpline(rs, qs, bc_type=((1, 0.0), (1, float(qps[-1]))))
    A_tail = float(qs[-1] / k0(r_stop))
    M = 2.0 * math.pi * float(sol.y[2, -1])
    T = 2.0 * math.pi * float(sol.y[3, -1])
    U = 2.0 * math.pi * float(sol.y[4, -1])
    # Tail correction for M, T using sol.t[-1]
    re_ = float(sol.t[-1])
    qe_ = float(sol.y[0, -1])
    from scipy.special import k1
    if qe_ > 0 and re_ > 2.0:
        At = qe_ / float(k0(re_))
        k0e, k1e = float(k0(re_)), float(k1(re_))
        M += 2.0 * math.pi * At * At * 0.5 * re_ * re_ * (k1e * k1e - k0e * k0e)
        T += 2.0 * math.pi * At * At * (0.5 * re_ * re_ * (k0e * k0e - k1e * k1e) + re_ * k0e * k1e)

    def Q_eval(r: np.ndarray) -> np.ndarray:
        out = np.empty_like(r, dtype=np.float64)
        m1 = r <= r_stop
        out[m1] = np.maximum(0.0, spl(r[m1]))
        if np.any(~m1):
            out[~m1] = A_tail * k0(r[~m1])
        return out

    return Q_eval, {"Q0": alpha, "s": s, "M": M, "T": T, "U": U, "A_tail": A_tail, "r_stop": r_stop}


def two_soliton_overlaps(gamma: float, Ls: list[float], grid_half_y: float = 13.0) -> list[dict]:
    """Compute high-accuracy 2D integrals by reflection symmetry (x >= 0, y >= 0 => factor 4!)
    using composite midpoint/trapezoid rule on smooth exponentially decaying functions.
    Wait: use fine uniform spacing h = 0.08 on [0, L/2 + 13] x [0, 13] (exponentially convergent!).
    """
    Q_eval, info = build_soliton_profile(gamma)
    s = info["s"]
    M, T, U = info["M"], info["T"], info["U"]
    L1 = gamma / ((gamma + 1.0) * M)

    results = []
    for L in Ls:
        # Use midpoint grid spacing h = 0.08..0.10 (exponentially convergent) with generous domain padding
        h = 0.08 if L <= 8.0 else 0.10
        xmax = 0.5 * L + 12.0
        ymax = min(grid_half_y, 12.0)
        nx = int(math.ceil(xmax / h))
        ny = int(math.ceil(ymax / h))
        # Midpoint rule avoids axis double-counting cleanly: factor = 4 * h * h
        xs = (np.arange(nx) + 0.5) * h
        ys = (np.arange(ny) + 0.5) * h
        X, Y = np.meshgrid(xs, ys, indexing="ij")
        r1 = np.hypot(X + 0.5 * L, Y)
        r2 = np.hypot(X - 0.5 * L, Y)
        q1 = Q_eval(r1)
        q2 = Q_eval(r2)
        v1 = q1 ** (s - 1.0)
        v2 = q2 ** (s - 1.0)
        w = 4.0 * h * h

        # Check single-well M, U accuracy as built-in quadrature audit!
        M_chk = float(np.sum(q1 * q1) * w)
        # Note: x >= 0 misses half of q1, so q1^2 + q2^2 over x>=0 gives 2*M!
        M_chk = 0.5 * float(np.sum(q1 * q1 + q2 * q2) * w)
        U_chk = 0.5 * float(np.sum(q1 ** (s + 1.0) + q2 ** (s + 1.0)) * w)

        S = float(np.sum(q1 * q2) * w) / M
        # Symmetric average for I_{1,s} and I_{2,s-1}
        I1 = 0.5 * float(np.sum(q1 * (q2**s) + q2 * (q1**s)) * w)
        I2 = 0.5 * float(np.sum(q1 * q1 * v2 + q2 * q2 * v1) * w)
        # Potential overlap J_gamma = int ((v1 + v2)^(g+1) - v1^(g+1) - v2^(g+1)) dx
        J = float(np.sum((v1 + v2) ** (gamma + 1.0) - v1 ** (gamma + 1.0) - v2 ** (gamma + 1.0)) * w)

        # Unoptimized alpha=1 generalized eigenvalues
        Ep = -1.0 - (I2 + I1) / (M * (1.0 + S))
        Em = -1.0 - (I2 - I1) / (M * (1.0 - S))
        num_1 = (max(0.0, -Ep) ** gamma) + (max(0.0, -Em) ** gamma)
        den_1 = 2.0 * U + J
        ratio_1 = (num_1 / den_1) / L1

        # Optimize amplitude alpha > 0 of V = alpha * (v1 + v2) using exact 2x2 matrices!
        # T_{11} = T, T_{12} = int grad Q1 . grad Q2 = I1 - M*S
        # W_{11} = int Q1^2 (v1 + v2) = U + I2, W_{12} = int Q1 Q2 (v1 + v2) = 2*I1
        T12 = I1 - M * S
        W11 = U + I2
        W12 = 2.0 * I1

        def eval_alpha(a: float) -> float:
            ep = (T + T12 - a * (W11 + W12)) / (M * (1.0 + S))
            em = (T - T12 - a * (W11 - W12)) / (M * (1.0 - S))
            n = (max(0.0, -ep) ** gamma) + (max(0.0, -em) ** gamma)
            d = (a ** (gamma + 1.0)) * den_1
            return (n / d) / L1

        # Golden-section search on alpha in [0.5, 1.5]
        al, ah = 0.5, 1.5
        gr = 0.5 * (math.sqrt(5.0) - 1.0)
        c1, c2 = ah - gr * (ah - al), al + gr * (ah - al)
        f1, f2 = eval_alpha(c1), eval_alpha(c2)
        for _ in range(50):
            if f1 < f2:
                al, c1, f1 = c1, c2, f2
                c2 = al + gr * (ah - al)
                f2 = eval_alpha(c2)
            else:
                ah, c2, f2 = c2, c1, f1
                c1 = ah - gr * (ah - al)
                f1 = eval_alpha(c1)
        alpha_opt = 0.5 * (al + ah)
        ratio_opt = eval_alpha(alpha_opt)

        # Also check dual kinetic ansatz at gamma=1 (exact ratio K1 / K_kin)
        kin_ratio = None
        if abs(gamma - 1.0) < 1e-12:
            I22 = I2
            T_kin = (2.0 * M * (1.0 + S * S) - 2.0 * S * I1) / (M * (1.0 - S * S))
            R2_kin = (4.0 * M + 2.0 * I22 - 8.0 * S * I1 + 4.0 * S * S * I22) / (M * M * (1.0 - S * S) ** 2)
            kin_ratio = ((M / 2.0) * R2_kin) / T_kin

        results.append({
            "L": L,
            "S": S,
            "I_1_s": I1,
            "I_2_sm1": I2,
            "J_gamma": J,
            "E_plus": Ep,
            "E_minus": Em,
            "ratio_alpha1_over_L1": ratio_1,
            "excess_alpha1": ratio_1 - 1.0,
            "alpha_opt": alpha_opt,
            "ratio_alpha_opt_over_L1": ratio_opt,
            "excess_alpha_opt": ratio_opt - 1.0,
            "kin_ratio_over_L1_g1": kin_ratio,
            "S_I1_over_I2_g1": (2.0 * S * I1 / I2) if (abs(gamma - 1.0) < 1e-12 and I2 > 0) else None,
            "quad_rel_err_M": abs(M_chk - M) / M,
            "quad_rel_err_U": abs(U_chk - U) / U,
        })
    return results


def main() -> None:
    sym = run_sympy_two_soliton()

    # Check exact sign reversal across gamma = 1 using two equal-scale solitons!
    # Include gamma = 1.15 (strictly below the radial crossover gamma_{c,2} ~ 1.1654)
    # as a numerical illustration of the known theorem of Frank, Gontier and Lewin
    # (arXiv:2002.04964, Theorem 2), NOT as a new disproof.
    gammas = [0.5, 0.75, 0.9, 0.95, 1.0, 1.05, 1.1, 1.15, 1.2, 1.5]
    Ls_std = [2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0, 12.0, 14.0, 16.0]

    by_gamma = {}
    for g in gammas:
        Ls = Ls_std if g >= 0.75 else [2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0]
        rows = two_soliton_overlaps(g, Ls)
        best = max(rows, key=lambda r: r["ratio_alpha_opt_over_L1"])
        # Verify quadrature sanity
        max_m_err = max(r["quad_rel_err_M"] for r in rows)
        assert max_m_err < 1e-3, f"Quadrature M err {max_m_err} at gamma={g}"
        by_gamma[f"{g:.2f}"] = {
            "gamma": g,
            "best_L_alpha_opt": best["L"],
            "best_ratio_alpha_opt": best["ratio_alpha_opt_over_L1"],
            "best_excess_alpha_opt": best["excess_alpha_opt"],
            "beats_L1_2d": bool(best["ratio_alpha_opt_over_L1"] > 1.0 + 1e-9),
            "max_quad_rel_err_M": max_m_err,
            "rows": rows,
        }

    # Numerical illustration of Frank, Gontier & Lewin (arXiv:2002.04964, Theorem 2) for gamma > 1 (not a new disproof).
    beats_above_1 = {k: v["beats_L1_2d"] for k, v in by_gamma.items() if v["gamma"] > 1.0}
    beats_le_1 = {k: v["beats_L1_2d"] for k, v in by_gamma.items() if v["gamma"] <= 1.0}

    # Also test unequal-scale two-soliton pair at gamma = 1.0: V = Q_1^2 + lam^2 Q_2(lam*(x - L e1))^2
    Q_eval, info1 = build_soliton_profile(1.0)
    M1, U1 = info1["M"], info1["U"]
    L1_1 = 1.0 / (2.0 * M1)
    unequal_rows = []
    for lam in [0.5, 0.25]:
        for L in [5.0, 8.0, 12.0]:
            # Compute 2x2 generalized eigenproblem numerically on midpoint grid
            h = 0.08 if L <= 8.0 else 0.12
            span = max(12.0, 10.0 / lam)
            xmax = L + span
            xmin = -12.0
            ymax = min(span, 16.0)
            nx = int(math.ceil((xmax - xmin) / h))
            ny = int(math.ceil(ymax / h))
            if nx * ny > 350000:
                h = math.sqrt((xmax - xmin) * ymax / 300000.0)
                nx = int(math.ceil((xmax - xmin) / h))
                ny = int(math.ceil(ymax / h))
            xs = xmin + (np.arange(nx) + 0.5) * h
            ys = (np.arange(ny) + 0.5) * h
            X, Y = np.meshgrid(xs, ys, indexing="ij")
            q1 = Q_eval(np.hypot(X, Y))
            q2 = lam * Q_eval(lam * np.hypot(X - L, Y))  # ||q2||_2^2 == ||q1||_2^2 = M1!
            v1 = q1 * q1
            v2 = q2 * q2
            w = 2.0 * h * h  # y >= 0 symmetry => factor 2
            G11 = float(np.sum(q1 * q1) * w)
            G22 = float(np.sum(q2 * q2) * w)
            G12 = float(np.sum(q1 * q2) * w)
            # (-Delta - v1)q1 = -q1, (-Delta - v2)q2 = -lam^2 * q2
            # H11 = -G11 - int q1^2 v2; H22 = -lam^2 G22 - int q2^2 v1
            # H12 = -G12 - int q1 q2 v2 = -lam^2 G12 - int q1 q2 v1 (symmetric avg)
            H11 = -G11 - float(np.sum(q1 * q1 * v2) * w)
            H22 = -lam * lam * G22 - float(np.sum(q2 * q2 * v1) * w)
            H12 = 0.5 * ((-G12 - float(np.sum(q1 * q2 * v2) * w)) + (-lam * lam * G12 - float(np.sum(q1 * q2 * v1) * w)))
            Gmat = np.array([[G11, G12], [G12, G22]])
            Hmat = np.array([[H11, H12], [H12, H22]])
            from scipy.linalg import eigh
            evals = eigh(Hmat, Gmat, eigvals_only=True)
            den = float(np.sum((v1 + v2) ** 2) * w)
            num = sum(max(0.0, -float(ev)) for ev in evals)
            ratio = (num / den) / L1_1
            unequal_rows.append({
                "lambda": lam,
                "L": L,
                "E1": float(evals[0]),
                "E2": float(evals[1]),
                "ratio_over_L1_g1": ratio,
                "excess": ratio - 1.0,
            })

    out = {
        "theorem": "T3_two_soliton_interaction_critical_gamma_1",
        "fgl_attribution_note": (
            "The violation L_{gamma,2} > L^{(1)}_{gamma,2} observed at gamma = 1.15 (and 1.20, 1.50) "
            "is a numerical illustration of the known theorem of Frank, Gontier and Lewin "
            "(arXiv:2002.04964, Theorem 2), NOT a new disproof. On the remaining open range "
            "gamma in (gamma_0, 1], this theorem provides explicit overlap ratios and unequal-scale "
            "numerical checks consistent with L_{gamma,2} = L^{(1)}_{gamma,2}, but does NOT prove it."
        ),
        "sympy_proofs": sym,
        "by_gamma": by_gamma,
        "beats_L1_above_1": beats_above_1,
        "beats_L1_le_1": beats_le_1,
        "unequal_scale_gamma_1": unequal_rows,
    }
    with open(OUT_PATH, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)

    print(f"T3 OK -> {OUT_PATH}")
    for k, v in by_gamma.items():
        print(f"  g={k}: best_L={v['best_L_alpha_opt']:4.1f} ratio_opt={v['best_ratio_alpha_opt']:.10f} excess={v['best_excess_alpha_opt']:+.3e} beats={v['beats_L1_2d']}")
    for ur in unequal_rows:
        print(f"  unequal g=1 lam={ur['lambda']} L={ur['L']}: ratio={ur['ratio_over_L1_g1']:.10f} excess={ur['excess']:+.3e}")


if __name__ == "__main__":
    main()
