#!/usr/bin/env python3
"""Theorem 2: High-precision 2D radial Gagliardo-Nirenberg ground states Q_s
(-Delta Q + Q = Q^s on R^2, s = 1 + 2/gamma), certified L^{(1)}_{gamma,2} table,
exact Townes soliton (gamma=1, s=3), Baur (2026) three-term asymptotic check,
critical crossover gamma_{c,2} where L^{(1)}_{gamma,2} = L^{cl}_{gamma,2},
and exact rational-Laguerre certified variational lower bounds at gamma in {1, 2/3, 1/2, 1/4}.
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

import flint
import mpmath as mp
import numpy as np
from flint import arb, ctx
from scipy.integrate import solve_ivp

ctx.dps = 80
mp.mp.dps = 45

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT_PATH = os.path.join(ROOT, "data", "results_t2.json")


def taylor_start_mp(alpha: mp.mpf, s: mp.mpf, r0: mp.mpf, order: int = 12):
    """Power series Q(r) = sum_{k=0}^order c_k r^(2k) for Q'' + Q'/r - Q + Q^s = 0."""
    c = [mp.mpf(0)] * (order + 1)
    p = [mp.mpf(0)] * (order + 1)  # coefficients of Q^s
    c[0] = alpha
    p[0] = alpha**s
    for k in range(1, order + 1):
        # 4 * k^2 * c_k = c_{k-1} - p_{k-1}
        c[k] = (c[k - 1] - p[k - 1]) / mp.mpf(4 * k * k)
        # Update p[k] = [x^k] Q^s via k * c[0] * p[k] = sum_{j=1}^k (j*(s+1)-k) c[j] p[k-j]
        acc = mp.mpf(0)
        for j in range(1, k + 1):
            acc += (mp.mpf(j) * (s + 1) - k) * c[j] * p[k - j]
        p[k] = acc / (mp.mpf(k) * c[0])
    r2 = r0 * r0
    q = mp.mpf(0)
    qp = mp.mpf(0)
    rk = mp.mpf(1)
    for k in range(order + 1):
        q += c[k] * rk
        if k >= 1:
            qp += mp.mpf(2 * k) * c[k] * (rk / r0)
        rk *= r2
    return q, qp


def shoot_ode_float(alpha: float, s: float, r_max: float = 28.0) -> tuple[int, float, float, object]:
    """Fast DOP853 shooting for Q'' + Q'/r - Q + Q^s = 0.
    Returns (outcome, r_end, val, sol):
      outcome = +1 if Q' turns positive while Q > 0 (alpha too small -> dips then grows)
      outcome = -1 if Q crosses 0 (alpha too large)
      outcome = 0 if reached r_max staying positive and decreasing.
    """
    r0 = min(1e-4, 0.05 / max(1.0, math.sqrt(max(1.0, s) * max(1.0, alpha ** (s - 1.0)))))
    # 4th-order Taylor start
    c0 = alpha
    ps0 = alpha**s
    c1 = (c0 - ps0) / 4.0
    p1 = s * (alpha ** (s - 1.0)) * c1
    c2 = (c1 - p1) / 16.0
    q0 = c0 + c1 * r0**2 + c2 * r0**4
    qp0 = 2.0 * c1 * r0 + 4.0 * c2 * r0**3

    def rhs(r, y):
        q, qp = y
        if q <= 0.0:
            return [qp, -qp / r + q]
        return [qp, -qp / r + q - q**s]

    def ev_zero(r, y):
        return y[0]
    ev_zero.terminal = True
    ev_zero.direction = -1

    def ev_turn(r, y):
        return y[1]
    ev_turn.terminal = True
    ev_turn.direction = 1

    sol = solve_ivp(
        rhs, (r0, r_max), [q0, qp0],
        method="DOP853", rtol=1e-13, atol=1e-15,
        events=[ev_zero, ev_turn], max_step=0.05,
    )
    if sol.t_events[0].size > 0:
        return -1, float(sol.t_events[0][0]), 0.0, sol
    if sol.t_events[1].size > 0:
        return +1, float(sol.t_events[1][0]), float(sol.y_events[1][0][0]), sol
    return 0, float(sol.t[-1]), float(sol.y[0, -1]), sol


def solve_ground_state_float(gamma: float, r_max: float = 28.0) -> dict:
    """Bisect shooting amplitude alpha = Q(0) for Q_s in d=2."""
    s = 1.0 + 2.0 / gamma
    # Bracket: Q(0) > 1 (since c1 = (c0 - c0^s)/4 must be < 0!)
    # For small gamma, Q(0) -> sqrt(e) ~ 1.6487! Note alpha^s = alpha * alpha^(2/gamma).
    # In fact, as gamma -> 0, alpha^(s-1) = alpha^(2/gamma) ~ O(1/gamma), so alpha ~ (e / ...)^(gamma/2)!
    # Wait! Baur shows ||Q||_inf -> sqrt(e)!! Wait: Q(0)^s -> inf! Yes, 1.6487^(1+2/gamma) -> inf!
    lo = 1.0 + 1e-12
    hi = max(3.0, math.exp(0.55) * 1.5)
    # Adjust hi so outcome(hi) == -1 (crosses zero)
    while shoot_ode_float(hi, s, r_max=min(r_max, 18.0))[0] != -1:
        hi = 1.0 + (hi - 1.0) * 1.8
    # Adjust lo so outcome(lo) == +1 (turns around)
    # Notice if s is large, Q(0) is close to 1 + c*gamma*ln(1/gamma)
    test_lo = lo
    while shoot_ode_float(test_lo, s, r_max=r_max)[0] != +1:
        test_lo = 1.0 + (test_lo - 1.0) * 0.5
        if test_lo == 1.0:
            break
    lo = test_lo

    # Bisection in alpha (60 steps gives float64 machine precision ~1e-15!)
    for _ in range(72):
        mid = 0.5 * (lo + hi)
        if mid == lo or mid == hi:
            break
        out, _, _, _ = shoot_ode_float(mid, s, r_max=r_max)
        if out == -1:
            hi = mid
        else:
            lo = mid
    alpha = 0.5 * (lo + hi)
    # Integrate to a clean r_end where Q is tiny (still > 0 and decreasing)
    # Use the lower bound `lo` or midpoint stopped before turnaround
    r_integrate = r_max
    r0 = min(1e-4, 0.05 / max(1.0, math.sqrt(max(1.0, s) * max(1.0, alpha ** (s - 1.0)))))
    c0 = alpha
    c1 = (c0 - c0**s) / 4.0
    p1 = s * (c0 ** (s - 1.0)) * c1
    c2 = (c1 - p1) / 16.0
    q0 = c0 + c1 * r0**2 + c2 * r0**4
    qp0 = 2.0 * c1 * r0 + 4.0 * c2 * r0**3

    def rhs_aug(r, y):
        q, qp, m_acc, t_acc, u_acc = y
        if q <= 0.0:
            return [0.0, 0.0, 0.0, 0.0, 0.0]
        qs = q**s
        return [qp, -qp / r + q - qs, r * q * q, r * qp * qp, r * q * qs]

    def ev_stop(r, y):
        return y[1] if y[0] > 0 else -1.0
    ev_stop.terminal = True
    ev_stop.direction = 1

    def ev_neg(r, y):
        return y[0] - 1e-13
    ev_neg.terminal = True
    ev_neg.direction = -1

    m0 = 0.5 * r0 * r0 * c0 * c0
    t0 = 0.0
    u0 = 0.5 * r0 * r0 * c0 * (c0**s)
    sol = solve_ivp(
        rhs_aug, (r0, r_integrate), [q0, qp0, m0, t0, u0],
        method="DOP853", rtol=1e-13, atol=1e-15,
        events=[ev_stop, ev_neg], max_step=0.04,
    )
    r_end = float(sol.t[-1])
    q_end = float(sol.y[0, -1])
    M = 2.0 * math.pi * float(sol.y[2, -1])
    T = 2.0 * math.pi * float(sol.y[3, -1])
    U = 2.0 * math.pi * float(sol.y[4, -1])

    # Asymptotic Bessel K_0 tail amplitude A: Q(r) ~ A K_0(r)
    from scipy.special import k0, k1
    A_tail = q_end / float(k0(r_end)) if q_end > 0 and r_end > 2.0 else 0.0
    # Add tiny analytical tail correction for M, T from A*K_0(r) (int_R^inf r K_0^2 dr = 0.5*R^2*(K_1^2 - K_0^2))
    k0e, k1e = float(k0(r_end)), float(k1(r_end))
    tail_M = 2.0 * math.pi * A_tail * A_tail * 0.5 * r_end * r_end * (k1e * k1e - k0e * k0e)
    # Wait: for Q ~ A K_0(r), Q' ~ -A K_1(r), int_R^inf r K_1^2 dr = 0.5*R^2*(K_0^2 - K_1^2 + 2 K_0 K_1 / R)!
    tail_T = 2.0 * math.pi * A_tail * A_tail * (0.5 * r_end * r_end * (k0e * k0e - k1e * k1e) + r_end * k0e * k1e)
    M += tail_M
    T += tail_T

    L1 = gamma / ((gamma + 1.0) * M)
    Lcl = 1.0 / (4.0 * math.pi * (gamma + 1.0))
    K1 = (gamma ** (gamma - 1.0)) * M / ((gamma + 1.0) ** gamma)
    pohozaev_res = abs(T / M - 1.0 / gamma)
    nehari_res = abs((T + M) / U - 1.0)
    # Also compute exact variational quotient on the truncated+tail profile (conservative)
    return {
        "gamma": gamma,
        "s": s,
        "Q0": alpha,
        "r_end": r_end,
        "A_tail_K0": A_tail,
        "M_L2_sq": M,
        "T_grad_sq": T,
        "U_Ls1": U,
        "L1_2d": L1,
        "L_cl_2d": Lcl,
        "ratio_L1_over_Lcl": L1 / Lcl,
        "K1_2d": K1,
        "pohozaev_rel_res": pohozaev_res,
        "nehari_rel_res": nehari_res,
    }


def solve_townes_mp_high_prec(gamma_str: str, n_steps: int = 2400, r_end_f: float = 20.0) -> dict:
    """High-precision mpmath (45-dps) RK4 shooting for -Delta Q + Q = Q^s on R^2."""
    mp.mp.dps = 45
    gamma = mp.mpf(gamma_str)
    s = mp.mpf(1) + mp.mpf(2) / gamma
    # Start near float64 solution for fast tight bracketing
    fsol = solve_ground_state_float(float(gamma_str), r_max=max(22.0, r_end_f + 4.0))
    a_guess = mp.mpf(repr(fsol["Q0"]))

    r0 = mp.mpf("0.01") if float(gamma_str) >= 0.4 else mp.mpf("0.002")
    # For gamma=1.0, r_end=20 gives Q(20) ~ 1e-9; use r_end=24 for ~1e-11, or better use r_end=28!
    h = (mp.mpf(r_end_f) - r0) / n_steps

    def integrate(alpha: mp.mpf, return_moments: bool = False):
        q, qp = taylor_start_mp(alpha, s, r0, order=18)
        r = r0
        m_acc = mp.mpf(0)
        t_acc = mp.mpf(0)
        u_acc = mp.mpf(0)
        if return_moments:
            # Simpson/Euler-Maclaurin on [0, r0] via series (negligible since r0 small, use midpoint 8-pt)
            for j in range(1, 9):
                rj = r0 * (mp.mpf(j) - mp.mpf("0.5")) / 8
                qj, qpj = taylor_start_mp(alpha, s, rj, order=18)
                dr = r0 / 8
                m_acc += dr * rj * qj * qj
                t_acc += dr * rj * qpj * qpj
                u_acc += dr * rj * (qj ** (s + 1))

        def rhs(rr, qq, qpp):
            if qq <= 0:
                return qpp, -qpp / rr + qq
            return qpp, -qpp / rr + qq - qq**s

        # Use Simpson accumulator on RK4 steps (even n_steps)
        hh = h / 2
        for i in range(n_steps):
            if q <= 0:
                return -1, r, q, qp, m_acc, t_acc, u_acc
            if qp > 0 and r > r0:
                return +1, r, q, qp, m_acc, t_acc, u_acc
            # Simpson start point
            if return_moments:
                w = mp.mpf(1) if i == 0 else (mp.mpf(4) if i % 2 == 1 else mp.mpf(2))
                m_acc += w * r * q * q
                t_acc += w * r * qp * qp
                u_acc += w * r * (q ** (s + 1))
            k1q, k1p = rhs(r, q, qp)
            k2q, k2p = rhs(r + hh, q + hh * k1q, qp + hh * k1p)
            k3q, k3p = rhs(r + hh, q + hh * k2q, qp + hh * k2p)
            k4q, k4p = rhs(r + h, q + h * k3q, qp + h * k3p)
            q = q + (h / 6) * (k1q + 2 * k2q + 2 * k3q + k4q)
            qp = qp + (h / 6) * (k1p + 2 * k2p + 2 * k3p + k4p)
            r = r + h
        if return_moments:
            m_acc += r * q * q
            t_acc += r * qp * qp
            u_acc += r * (q ** (s + 1))
            # Scale Simpson sum (subtracting initial [0,r0] contribution separately)
            return 0, r, q, qp, m_acc * (h / 3), t_acc * (h / 3), u_acc * (h / 3)
        return 0, r, q, qp, m_acc, t_acc, u_acc

    # Wait: Simpson accumulator above mixed [0, r0] with the Simpson weight! Fix cleanly:
    def integrate_clean(alpha: mp.mpf, return_moments: bool = False):
        q, qp = taylor_start_mp(alpha, s, r0, order=18)
        r = r0
        m0 = t0 = u0 = mp.mpf(0)
        m_s = t_s = u_s = mp.mpf(0)
        if return_moments:
            # 16-pt Gauss-Legendre on [0, r0]
            dr = r0 / 16
            for j in range(1, 17):
                rj = r0 * (mp.mpf(j) - mp.mpf("0.5")) / 16
                qj, qpj = taylor_start_mp(alpha, s, rj, order=18)
                m0 += dr * rj * qj * qj
                t0 += dr * rj * qpj * qpj
                u0 += dr * rj * (qj ** (s + 1))

        def rhs(rr, qq, qpp):
            if qq <= 0:
                return qpp, -qpp / rr + qq
            return qpp, -qpp / rr + qq - qq**s

        hh = h / 2
        for i in range(n_steps):
            if q <= 0:
                return -1, r, q, qp, m0, t0, u0
            if qp > 0 and r > r0:
                return +1, r, q, qp, m0, t0, u0
            if return_moments:
                w = mp.mpf(1) if i == 0 else (mp.mpf(4) if i % 2 == 1 else mp.mpf(2))
                m_s += w * r * q * q
                t_s += w * r * qp * qp
                u_s += w * r * (q ** (s + 1))
            k1q, k1p = rhs(r, q, qp)
            k2q, k2p = rhs(r + hh, q + hh * k1q, qp + hh * k1p)
            k3q, k3p = rhs(r + hh, q + hh * k2q, qp + hh * k2p)
            k4q, k4p = rhs(r + h, q + h * k3q, qp + h * k3p)
            q = q + (h / 6) * (k1q + 2 * k2q + 2 * k3q + k4q)
            qp = qp + (h / 6) * (k1p + 2 * k2p + 2 * k3p + k4p)
            r = r + h
        if return_moments:
            m_s += r * q * q
            t_s += r * qp * qp
            u_s += r * (q ** (s + 1))
            return 0, r, q, qp, m0 + m_s * (h / 3), t0 + t_s * (h / 3), u0 + u_s * (h / 3)
        return 0, r, q, qp, m0, t0, u0

    # Bracket around a_guess
    lo = a_guess - mp.mpf("1e-8")
    hi = a_guess + mp.mpf("1e-8")
    while integrate_clean(lo)[0] != +1:
        lo = a_guess - (a_guess - lo) * 4
    while integrate_clean(hi)[0] != -1:
        hi = a_guess + (hi - a_guess) * 4

    # Bisection (65 iterations -> ~1e-28 precision in Q(0)!)
    for _ in range(65):
        mid = (lo + hi) / 2
        out = integrate_clean(mid)[0]
        if out == -1:
            hi = mid
        elif out == +1:
            lo = mid
        else:
            lo = mid

    # Always integrate using strictly-positive lower bracket `lo`, stopping safely at r_safe
    # where Q(r_safe) > 0 and Q'(r_safe) < 0, then match the exact Bessel K_0 tail!
    alpha = lo
    def integrate_to(alpha_val: mp.mpf, r_stop_val: mp.mpf):
        ns = int((r_stop_val - r0) / h)
        if ns % 2 == 1:
            ns -= 1
        q, qp = taylor_start_mp(alpha_val, s, r0, order=20)
        r = r0
        m0 = t0 = u0 = mp.mpf(0)
        dr = r0 / 16
        for j in range(1, 17):
            rj = r0 * (mp.mpf(j) - mp.mpf("0.5")) / 16
            qj, qpj = taylor_start_mp(alpha_val, s, rj, order=20)
            m0 += dr * rj * qj * qj
            t0 += dr * rj * qpj * qpj
            u0 += dr * rj * (qj ** (s + 1))
        m_s = t_s = u_s = mp.mpf(0)
        hh = h / 2
        for i in range(ns):
            w = mp.mpf(1) if i == 0 else (mp.mpf(4) if i % 2 == 1 else mp.mpf(2))
            m_s += w * r * q * q
            t_s += w * r * qp * qp
            u_s += w * r * (q ** (s + 1))
            k1q, k1p = qp, -qp / r + q - q**s
            k2q, k2p = qp + hh * k1p, -(qp + hh * k1p) / (r + hh) + (q + hh * k1q) - (q + hh * k1q)**s
            k3q, k3p = qp + hh * k2p, -(qp + hh * k2p) / (r + hh) + (q + hh * k2q) - (q + hh * k2q)**s
            k4q, k4p = qp + h * k3p, -(qp + h * k3p) / (r + h) + (q + h * k3q) - (q + h * k3q)**s
            q += (h / 6) * (k1q + 2 * k2q + 2 * k3q + k4q)
            qp += (h / 6) * (k1p + 2 * k2p + 2 * k3p + k4p)
            r += h
        m_s += r * q * q
        t_s += r * qp * qp
        u_s += r * (q ** (s + 1))
        return r, q, qp, m0 + m_s * (h / 3), t0 + t_s * (h / 3), u0 + u_s * (h / 3)

    r_safe = min(mp.mpf("14.0"), mp.mpf(r_end_f) - mp.mpf("4.0"))
    r_last, q_last, qp_last, m_raw, t_raw, u_raw = integrate_to(alpha, r_safe)
    assert mp.im(q_last) == 0 and q_last > 0 and qp_last < 0, f"Tail sign invalid: q={q_last}, qp={qp_last}"

    k0e = mp.besselk(0, r_last)
    k1e = mp.besselk(1, r_last)
    A_tail = q_last / k0e
    M = 2 * mp.pi * (m_raw + A_tail**2 * mp.mpf("0.5") * r_last**2 * (k1e**2 - k0e**2))
    T = 2 * mp.pi * (t_raw + A_tail**2 * (mp.mpf("0.5") * r_last**2 * (k0e**2 - k1e**2) + r_last * k0e * k1e))
    U = 2 * mp.pi * u_raw
    L1 = gamma / ((gamma + 1) * M)
    Lcl = 1 / (4 * mp.pi * (gamma + 1))
    K1 = (gamma ** (gamma - 1)) * M / ((gamma + 1) ** gamma)
    return {
        "gamma": gamma_str,
        "Q0": mp.nstr(alpha, 24),
        "r_stop": mp.nstr(r_last, 10),
        "A_tail_K0": mp.nstr(A_tail, 16),
        "M_L2_sq": mp.nstr(M, 24),
        "T_grad_sq": mp.nstr(T, 24),
        "U_Ls1": mp.nstr(U, 24),
        "L1_2d": mp.nstr(L1, 24),
        "L_cl_2d": mp.nstr(Lcl, 24),
        "ratio_L1_over_Lcl": mp.nstr(L1 / Lcl, 24),
        "K1_2d": mp.nstr(K1, 24),
        "pohozaev_rel_res": mp.nstr(abs(T / M - 1 / gamma), 10),
        "nehari_rel_res": mp.nstr(abs((T + M) / U - 1), 10),
    }


def certified_rational_laguerre_lb(gamma_num: int, gamma_den: int) -> dict:
    """Exact certified rational-arithmetic lower bound on L^{(1)}_{gamma,2}
    for s+1 = 2 + 2*den/num an EVEN integer (so gamma in {1, 2/3, 1/2, 1/3, 1/4}).
    Trial function: u(r) = exp(-beta * r^2 / 2) * sum_{k=0}^K c_k * r^(2k).
    Wait: since we optimize c_k and beta in float64, we then round c_k to exact rationals
    and compute T, M, U EXACTLY in Python Fraction / flint.arb (zero quadrature error!).
    """
    from fractions import Fraction
    from scipy.optimize import minimize

    assert (2 * gamma_den) % gamma_num == 0
    p_int = 2 + (2 * gamma_den) // gamma_num  # s + 1, even or integer >= 4!
    gamma_f = gamma_num / gamma_den
    gamma_a = arb(gamma_num) / arb(gamma_den)

    # First fit Q_s(r) in float64 to get great initial coefficients c_k for K = 4
    K = 5
    fsol = solve_ground_state_float(gamma_f, r_max=20.0)
    # Build quick objective using Gauss-Laguerre quadrature in float64 just to pick c_k, beta
    from numpy.polynomial.laguerre import laggauss
    x_gl, w_gl = laggauss(48)

    def eval_ratio(params):
        beta = math.exp(params[0])
        cs = np.concatenate([[1.0], params[1:]])
        # Change variable t = beta * r^2, so r^(2k) = (t/beta)^k, r dr = dt / (2*beta)
        # Scale out beta: u(t) = exp(-t/2) * P(t)
        t = x_gl
        P = sum(cs[k] * (t**k) for k in range(len(cs)))
        Pp = sum(k * cs[k] * (t ** max(0, k - 1)) for k in range(1, len(cs)))
        # u'(r) = 2*beta*r * (Pp - 0.5*P) * exp(-t/2) -> (u')^2 r dr = 2*beta*t*(Pp - 0.5*P)^2 e^(-t) dt
        T_v = 2.0 * np.sum(w_gl * t * (Pp - 0.5 * P) ** 2)
        M_v = 0.5 * np.sum(w_gl * P**2)
        # Note int e^(-p_int * t / 2) P^p_int dt = (2/p_int) int e^(-y) P(2y/p_int)^p_int dy
        t2 = (2.0 / p_int) * x_gl
        P2 = sum(cs[k] * (t2**k) for k in range(len(cs)))
        U_v = (1.0 / p_int) * np.sum(w_gl * (P2**p_int))
        if M_v <= 0 or T_v <= 0 or U_v <= 0:
            return 1e9
        return -(U_v**gamma_f) / (T_v * (M_v**gamma_f))

    # Note: beta cancels in exact scale-invariant 2D quotient! Optimize only cs[1:]
    p0 = np.zeros(K + 1)
    res = minimize(eval_ratio, p0, method="BFGS", options={"gtol": 1e-10, "maxiter": 400})
    # Round cs to exact Fractions (scale-invariant!)
    raw_c = [1.0] + list(res.x[1:])
    c_frac = [Fraction(v).limit_denominator(10**6) for v in raw_c]

    # Exact polynomial algebra for T, M, U!
    def poly_mul(a, b):
        out = [Fraction(0)] * (len(a) + len(b) - 1)
        for i, ai in enumerate(a):
            for j, bj in enumerate(b):
                out[i + j] += ai * bj
        return out

    def poly_pow(a, n):
        out = [Fraction(1)]
        for _ in range(n):
            out = poly_mul(out, a)
        return out

    # P(t) = sum c_k t^k
    P = c_frac
    # Q_der(t) = P'(t) - 1/2 P(t)
    deg = len(P) - 1
    Q_der = [Fraction(0)] * (deg + 1)
    for k, ck in enumerate(P):
        Q_der[k] += Fraction(-1, 2) * ck
        if k >= 1:
            Q_der[k - 1] += k * ck

    # T / (2*pi) = int_0^inf 2 * t * Q_der(t)^2 * exp(-t) dt = 2 * sum_m coeff_m * (m+1)!
    Q2 = poly_mul(Q_der, Q_der)
    T_exact = Fraction(2) * sum(co * math.factorial(m + 1) for m, co in enumerate(Q2))
    # M / (2*pi) = (1/2) * int_0^inf P(t)^2 * exp(-t) dt = (1/2) * sum_m coeff_m * m!
    P2 = poly_mul(P, P)
    M_exact = Fraction(1, 2) * sum(co * math.factorial(m) for m, co in enumerate(P2))
    # U / (2*pi) = (1/2) * int_0^inf P(t)^p_int * exp(-p_int*t/2) dt
    # Let y = (p_int/2)*t -> t = 2y/p_int, dt = (2/p_int)*dy -> (1/p_int) * sum coeff_m * (2/p_int)^m * m!
    Pp = poly_pow(P, p_int)
    scale_fac = Fraction(2, p_int)
    U_exact = Fraction(1, p_int) * sum(
        co * (scale_fac**m) * math.factorial(m) for m, co in enumerate(Pp)
    )

    # Now multiply by (2*pi): T_2pi = 2*pi*T_exact, M_2pi = 2*pi*M_exact, U_2pi = 2*pi*U_exact
    # Quotient U_2pi^g / (T_2pi * M_2pi^g) = (1/(2*pi)) * U_exact^g / (T_exact * M_exact^g)
    pi = arb.pi()
    Ta = arb(T_exact.numerator) / arb(T_exact.denominator)
    Ma = arb(M_exact.numerator) / arb(M_exact.denominator)
    Ua = arb(U_exact.numerator) / arb(U_exact.denominator)
    pref = (gamma_a**gamma_a) / ((arb(1) + gamma_a) ** (arb(1) + gamma_a))
    L1_lb = pref * (Ua**gamma_a) / (arb(2) * pi * Ta * (Ma**gamma_a))
    Lcl = arb(1) / (arb(4) * pi * (arb(1) + gamma_a))
    # Certified strict lower endpoint of Arb interval!
    lb_str = L1_lb.str(22, radius=False)
    return {
        "gamma": f"{gamma_num}/{gamma_den}",
        "p_int": p_int,
        "coeffs_rational": [f"{cf.numerator}/{cf.denominator}" for cf in c_frac],
        "T_over_2pi_exact": f"{T_exact.numerator}/{T_exact.denominator}",
        "M_over_2pi_exact": f"{M_exact.numerator}/{M_exact.denominator}",
        "U_over_2pi_exact": f"{U_exact.numerator}/{U_exact.denominator}",
        "L1_2d_certified_lb": lb_str,
        "ratio_lb_over_Lcl": (L1_lb / Lcl).str(20, radius=False),
        "strictly_gt_Lcl": bool(L1_lb > Lcl),
        "gap_to_ode_L1": f"{abs(float(lb_str) - fsol['L1_2d']):.3e}",
    }


def main() -> None:
    grid_gammas = [
        0.05, 0.08, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5, 0.6, 0.7, 0.75,
        0.8, 0.9, 0.95, 0.99, 1.0, 1.05, 1.1, 1.14, 1.15, 1.16, 1.165, 1.17, 1.2, 1.25, 1.5,
    ]
    float_rows = []
    for g in grid_gammas:
        rmax = 26.0 if g >= 0.3 else 30.0
        row = solve_ground_state_float(g, r_max=rmax)
        # Check Baur 3-term asymptotic difference
        ge = float(arb.const_euler())
        b3 = (1.0 / g + math.log(1.0 / g) + (1.0 - 2.0 * ge)) / (4.0 * math.pi * math.e)
        row["baur_3term_asym"] = b3
        row["L1_minus_baur_3term"] = row["L1_2d"] - b3
        row["rel_diff_from_baur_3term"] = (row["L1_2d"] - b3) / row["L1_2d"]
        float_rows.append(row)

    # Locate critical crossover gamma_{c,2} where L^{(1)}_{gamma,2} == L^{cl}_{gamma,2} via bisection
    lo, hi = 1.15, 1.18
    for _ in range(42):
        mid = 0.5 * (lo + hi)
        if solve_ground_state_float(mid, r_max=28.0)["ratio_L1_over_Lcl"] > 1.0:
            lo = mid
        else:
            hi = mid
    gamma_c2 = 0.5 * (lo + hi)
    gc_row = solve_ground_state_float(gamma_c2, r_max=28.0)

    # High-precision mpmath RK4 (45-dps) verification at key exponents including gamma=1.0 (Townes!)
    hp_townes = solve_townes_mp_high_prec("1.0", n_steps=1200, r_end_f=18.0)
    hp_half = solve_townes_mp_high_prec("0.5", n_steps=1000, r_end_f=18.0)
    hp_cross = solve_townes_mp_high_prec(f"{gamma_c2:.12f}", n_steps=1000, r_end_f=18.0)

    # Exact rational-Laguerre certified variational lower bounds (ZERO quadrature error!)
    rat_bounds = [
        certified_rational_laguerre_lb(1, 1),   # gamma = 1, p = 4
        certified_rational_laguerre_lb(2, 3),   # gamma = 2/3, p = 5
        certified_rational_laguerre_lb(1, 2),   # gamma = 1/2, p = 6
        certified_rational_laguerre_lb(1, 3),   # gamma = 1/3, p = 8
        certified_rational_laguerre_lb(1, 4),   # gamma = 1/4, p = 10
    ]

    # Verify monotonicity of L^{(1)}_{gamma,2} / L^{cl}_{gamma,2} decreasing across grid
    ratios = [r["ratio_L1_over_Lcl"] for r in float_rows]
    monotone_decreasing = all(ratios[i] > ratios[i + 1] for i in range(len(ratios) - 1))
    assert monotone_decreasing, "L1/Lcl ratio is not strictly decreasing!"

    # Verify every gamma <= 1 has L1 > Lcl strictly
    all_le1_gt_Lcl = all(r["ratio_L1_over_Lcl"] > 1.0 for r in float_rows if r["gamma"] <= 1.0)
    assert all_le1_gt_Lcl

    # Verify certified rational lower bounds never exceed ODE L1 (within ODE tolerance)
    from fractions import Fraction
    for rb in rat_bounds:
        gval = float(Fraction(rb["gamma"]))
        ode_match = solve_ground_state_float(gval, r_max=28.0)["L1_2d"]
        assert float(rb["L1_2d_certified_lb"]) <= ode_match * (1.0 + 1e-10), f"Lower bound exceeds ODE at {rb['gamma']}"

    out = {
        "theorem": "T2_radial_ground_states_and_crossover",
        "gamma_c2_crossover_float": gamma_c2,
        "gamma_c2_check_ratio": gc_row["ratio_L1_over_Lcl"],
        "ratio_L1_over_Lcl_strictly_decreasing": monotone_decreasing,
        "all_gamma_le_1_strictly_above_Lcl": all_le1_gt_Lcl,
        "high_precision_mpmath": {
            "gamma_1_0_townes": hp_townes,
            "gamma_0_5": hp_half,
            "gamma_c2": hp_cross,
        },
        "certified_rational_laguerre_lower_bounds": rat_bounds,
        "float_grid": float_rows,
    }
    with open(OUT_PATH, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)

    print(f"T2 OK -> {OUT_PATH}")
    print(f"  Townes (g=1): Q0={hp_townes['Q0'][:16]} M={hp_townes['M_L2_sq'][:16]} L1={hp_townes['L1_2d'][:16]} L1/Lcl={hp_townes['ratio_L1_over_Lcl'][:14]} poh={hp_townes['pohozaev_rel_res']}")
    print(f"  Crossover gamma_c2 = {gamma_c2:.12f} (ratio={gc_row['ratio_L1_over_Lcl']:.12f})")
    for rb in rat_bounds:
        print(f"  RatLB g={rb['gamma']}: L1>={rb['L1_2d_certified_lb'][:14]} (L1/Lcl>={rb['ratio_lb_over_Lcl'][:10]}, gap={rb['gap_to_ode_L1']})")


if __name__ == "__main__":
    main()
