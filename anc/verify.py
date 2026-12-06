#!/usr/bin/env python3
"""Standalone verification suite for:
Equivalence of best linear unbiased consolidation and Hill's conflation characterizes
the normal distribution.

Uses only the Python 3 standard library (fractions, math) so that offline container replay
runs with zero external dependencies.
"""
from fractions import Fraction
import math


def main():
    # 1. Lemma 3.1: Non-polar 1D ray-ratio evaluation of the Gaussian integral:
    #    int_{-oo}^{oo} (int_{-oo}^{oo} |y| exp(-(1+t^2)y^2/2) dy) dt = int_{-oo}^{oo} 2/(1+t^2) dt = 2*pi,
    #    checked by composite Simpson's rule on [-20, 20] plus exact tail.
    n_t = 4000
    a_t, b_t = -20.0, 20.0
    dt = (b_t - a_t) / n_t
    f_ray = lambda t: 2.0 / (1.0 + t * t)
    s = f_ray(a_t) + f_ray(b_t)
    for k in range(1, n_t):
        s += (4.0 if k % 2 == 1 else 2.0) * f_ray(a_t + k * dt)
    outer_quad = s * (dt / 3.0) + 4.0 * (0.5 * math.pi - math.atan(20.0))
    assert abs(outer_quad - 2.0 * math.pi) < 1e-12
    print("[PASS] 1. Non-polar 1D ray-ratio normalization integral verified.")

    # 2. Lemma 3.2: Exact rational completion-of-square identity over Q(z, y, a, b):
    for z in (Fraction(-3, 2), Fraction(1), Fraction(7, 4)):
        for y in (Fraction(-2), Fraction(0), Fraction(5, 3)):
            for a in (Fraction(1, 2), Fraction(2), Fraction(5, 2)):
                for b in (Fraction(1, 3), Fraction(3, 2)):
                    lhs = (z - y) ** 2 / (a * a) + (y * y) / (b * b)
                    rhs = (z * z) / (a * a + b * b) + ((a * a + b * b) / (a * a * b * b)) * (
                        y - (b * b * z) / (a * a + b * b)
                    ) ** 2
                    assert lhs == rhs
    print("[PASS] 2. Exact rational Gaussian conflation vs BLUE completion of the square verified.")

    # 3. Exact rational check of Taylor derivatives of psi((x + eps*y)/(1 + eps^2)) at eps = 0
    #    and Riccati/Wronskian ODE factorization (w' + x*w == f'' + 2*x*f' + (x^2 + 1)*f):
    #    Test on generic degree-4 polynomial psi(u) = c0 + c1*u + c2*u^2 + c3*u^3 + c4*u^4 over Q.
    c = [Fraction(2), Fraction(-3), Fraction(5, 2), Fraction(-1, 3), Fraction(7, 4)]
    psi_p = lambda u: c[1] + 2 * c[2] * u + 3 * c[3] * u * u + 4 * c[4] * (u**3)
    psi_pp = lambda u: 2 * c[2] + 6 * c[3] * u + 12 * c[4] * u * u
    for x in (Fraction(-2), Fraction(0), Fraction(3, 2)):
        for y in (Fraction(-1), Fraction(2, 3), Fraction(5, 2)):
            # u(eps) = (x + eps*y)*(1 - eps^2 + O(eps^4)) = x + y*eps - x*eps^2 + O(eps^3)
            # psi(u(eps)) = psi(x) + psi'(x)*(y*eps - x*eps^2) + 1/2 psi''(x)*y^2*eps^2 + O(eps^3)
            d1 = y * psi_p(x)
            d2 = y * y * psi_pp(x) - 2 * x * psi_p(x)
            # Exact rational check against finite-difference formula in Q at h = 1/100000:
            psi_q = lambda u: c[0] + c[1] * u + c[2] * u * u + c[3] * u**3 + c[4] * u**4
            hq = Fraction(1, 100000)
            hp = psi_q((x + hq * y) / (1 + hq * hq))
            h0 = psi_q(x)
            hm = psi_q((x - hq * y) / (1 + hq * hq))
            assert abs(float((hp - hm) / (2 * hq) - d1)) < 1e-6
            assert abs(float((hp - 2 * h0 + hm) / (hq * hq) - d2)) < 1e-6

        # Check w = f' + x*f => w' + x*w = f'' + 2*x*f' + (x^2 + 1)*f on psi:
        fp = psi_p(x)
        fpp = psi_pp(x)
        fx = c[0] + c[1] * x + c[2] * x * x + c[3] * x**3 + c[4] * x**4
        w = fp + x * fx
        wp = fpp + fx + x * fp
        assert wp + x * w == fpp + 2 * x * fp + (x * x + 1) * fx
    print("[PASS] 3. Exact BLUE expansion derivatives and ODE factorization verified.")

    # 4. Proposition 2.3(1): Exact rational moment check on the strictly positive counterexample
    #    f_ce(x) = sqrt(V)/(125*sqrt(2*pi)) * (82 + 16*V*x^2 + 9*V^2*x^4) * exp(-V*x^2/2), V = 53/25.
    #    Under Z ~ N(0, 1), W = V * X^2 has E[1] = 1, E[W] = 1, E[W^2] = 3, E[W^3] = 15, E[W^4] = 105:
    V = Fraction(53, 25)
    # Integral of f_ce(x) dx = (82*1 + 16*1 + 9*3)/125 = 125/125 = 1:
    mass = Fraction(82 * 1 + 16 * 1 + 9 * 3, 125)
    assert mass == Fraction(1)
    # Second moment E[X^2] = (1/V) * (82*1 + 16*3 + 9*15)/125 = (1/V)*(265/125) = (25/53)*(53/25) = 1:
    m2_ce = Fraction(82 * 1 + 16 * 3 + 9 * 15, 125) / V
    assert m2_ce == Fraction(1)
    # Fourth moment E[X^4] = (1/V^2) * (82*3 + 16*15 + 9*105)/125 = (1/V^2)*(1431/125) = 135/53:
    m4_ce = Fraction(82 * 3 + 16 * 15 + 9 * 105, 125) / (V * V)
    assert m4_ce == Fraction(135, 53)
    # Curvature ratio kappa_ce = -f_ce''(0)/f_ce(0) = V * (82 - 32)/82 = (53/25)*(50/82) = 53/41:
    kappa_ce = V * Fraction(82 - 32, 82)
    assert kappa_ce == Fraction(53, 41)
    # Variance-matching identity 1/2 * kappa_ce * (mu4_ce - 1) == 1:
    assert Fraction(1, 2) * kappa_ce * (m4_ce - 1) == Fraction(1)
    print("[PASS] 4. Exact rational moments and O(eps^2) variance-matching counterexample verified.")

    # 5. Theorem 2.2(2): Numerical check of the O(eps^4) KL divergence Fisher-type coefficient
    #    and finite-epsilon D_KL(p_eps || q_eps) / eps^4 agreement using pure-stdlib quadrature:
    Vf = float(V)
    kf = float(kappa_ce)
    norm_c = math.sqrt(Vf / (2.0 * math.pi)) / 125.0
    n_x = 3600
    a_x, b_x = -8.0, 8.0
    dx = (b_x - a_x) / n_x
    xs = [a_x + (i + 0.5) * dx for i in range(n_x)]

    def eval_fce_and_derivs(x):
        u = Vf * x * x
        e = norm_c * math.exp(-0.5 * u)
        P = 82.0 + 16.0 * u + 9.0 * u * u
        # f(x) = P(u)*e, du/dx = 2*Vf*x
        # f'(x) = Vf*x*(32 + 36*u - P)*e = Vf*x*(-50 + 20*u - 9*u^2)*e
        Q1 = -50.0 + 20.0 * u - 9.0 * u * u
        fp = Vf * x * Q1 * e
        # f''(x) = Vf * [ Q1 + 2*u*(20 - 18*u) - u*Q1 ] * e
        fpp = Vf * (Q1 + 2.0 * u * (20.0 - 18.0 * u) - u * Q1) * e
        return P * e, fp, fpp

    kl_coeff = 0.0
    f_vals = []
    for x in xs:
        fx, fp, fpp = eval_fce_and_derivs(x)
        f_vals.append(fx)
        if fx > 1e-25:
            delta2 = 0.5 * (fpp + 2.0 * x * fp + (2.0 + kf * (x * x - 1.0)) * fx)
            kl_coeff += 0.5 * (delta2 * delta2 / fx) * dx
    assert abs(kl_coeff - 0.03968938) < 2e-6

    # Direct 2D midpoint quadrature at eps = 0.02:
    eps_val = 0.02
    n_y = 240
    dy = 16.0 / n_y
    ys = [-8.0 + (j + 0.5) * dy for j in range(n_y)]
    wy = [eval_fce_and_derivs(y)[0] * dy for y in ys]

    q_raw = []
    for i, x in enumerate(xs):
        fe = eval_fce_and_derivs(eps_val * x)[0]
        q_raw.append(f_vals[i] * fe)
    z_q = sum(q_raw) * dx
    q_eps = [v / z_q for v in q_raw]

    dkl_num = 0.0
    scale = 1.0 + eps_val * eps_val
    for i, x in enumerate(xs):
        sx = scale * x
        pe = scale * sum(eval_fce_and_derivs(sx - eps_val * ys[j])[0] * wy[j] for j in range(n_y))
        qe = q_eps[i]
        if pe > 1e-22 and qe > 1e-22:
            z_e = (pe - qe) / qe
            dkl_num += qe * ((1.0 + z_e) * math.log1p(z_e) - z_e) * dx
    assert abs(dkl_num / (eps_val**4) - kl_coeff) < 3e-4
    print(f"[PASS] 5. Quartic KL divergence coefficient ({kl_coeff:.8f}) verified against direct convolution.")
    print("ALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
