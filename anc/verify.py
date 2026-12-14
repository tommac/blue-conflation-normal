#!/usr/bin/env python3
"""Standalone verification suite for:
Equivalence of best linear unbiased consolidation and Hill's conflation characterizes
the normal distribution (v3.0.0).

Uses only the Python 3 standard library (fractions, math) with explicit RuntimeError
guards (immune to python -O) so offline container replay in python:3.12.7-slim runs
with zero external dependencies.
"""
from fractions import Fraction
import math


def check(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(f"VERIFICATION FAILED: {msg}")


def poly_add(a: dict, b: dict) -> dict:
    out = dict(a)
    for k, v in b.items():
        nv = out.get(k, Fraction(0)) + v
        if nv == 0:
            out.pop(k, None)
        else:
            out[k] = nv
    return out


def poly_mul(a: dict, b: dict) -> dict:
    out: dict = {}
    for k1, v1 in a.items():
        for k2, v2 in b.items():
            k = tuple(x + y for x, y in zip(k1, k2))
            nv = out.get(k, Fraction(0)) + v1 * v2
            if nv == 0:
                out.pop(k, None)
            else:
                out[k] = nv
    return out


def poly_scale(c: Fraction, a: dict) -> dict:
    if c == 0:
        return {}
    return {k: c * v for k, v in a.items()}


def simpson_1d(fn, a: float, b: float, n: int) -> float:
    check(n % 2 == 0 and n > 0, "Simpson subinterval count must be positive even")
    h = (b - a) / n
    s = fn(a) + fn(b)
    for k in range(1, n):
        s += (4.0 if k % 2 == 1 else 2.0) * fn(a + k * h)
    return s * (h / 3.0)


def phi_kl(z: float) -> float:
    """Cancellation-free evaluation of Phi(z) = (1 + z) ln(1 + z) - z for z > -1."""
    check(z > -1.0, f"Domain violation in phi_kl: z={z}")
    if abs(z) < 1e-2:
        # For |z| < 1e-2, alternating series sum_{j=2}^{10} (-1)^j z^j / (j*(j-1)) has remainder < 1e-24:
        acc = 0.0
        zp = z * z
        sign = 1.0
        for j in range(2, 11):
            acc += sign * zp / (j * (j - 1))
            zp *= z
            sign = -sign
        return acc
    return (1.0 + z) * math.log1p(z) - z


def main() -> None:
    # 0. Sanity-check phi_kl series vs direct formula at transition |z| = 1e-2:
    for z_t in (-1e-2, 1e-2):
        direct_phi = (1.0 + z_t) * math.log1p(z_t) - z_t
        series_phi = sum(((-1.0) ** j) * (z_t**j) / (j * (j - 1)) for j in range(2, 11))
        check(abs(direct_phi - series_phi) < 1e-16, "phi_kl transition consistency failed")

    # 1. Lemma 3.1: Separable product of 1D Gaussian Simpson quadratures (int_{-10}^{10} e^{-x^2/2} dx)^2
    #    compared against the 1D ray-substituted rational integral int_{-25}^{25} 2/(1+t^2) dt + arctan tail.
    #    On |x| >= 10, exp(-x^2/2) <= (|x|/10) exp(-x^2/2) => int_{|x|>=10} <= 0.2 * exp(-50) < 4e-23.
    i_1d_gauss = simpson_1d(lambda x: math.exp(-0.5 * x * x), -10.0, 10.0, 2000)
    tail_gauss_1d = 0.2 * math.exp(-50.0)
    check(tail_gauss_1d < 4e-23, "Gaussian 1D tail bound check")
    i_gauss_sq = i_1d_gauss * i_1d_gauss

    ray_quad = simpson_1d(lambda t: 2.0 / (1.0 + t * t), -25.0, 25.0, 4000)
    ray_total = ray_quad + 4.0 * (0.5 * math.pi - math.atan(25.0))
    check(abs(ray_total - 2.0 * math.pi) < 1e-13, f"1D rational ray integral mismatch: {ray_total}")
    check(abs(i_gauss_sq - ray_total) < 1e-12, f"Separable Gaussian square vs 1D rational mismatch: {i_gauss_sq}")
    print("[PASS] 1. Separable 1D-product Gaussian quadrature vs. 1D rational ray integral verified.")

    # 2. Lemma 3.2: Symbolic polynomial-ring identity over Q[z, y, a, b]:
    #    (a^2 + b^2) * [ b^2 (z - y)^2 + a^2 y^2 ] == a^2 b^2 z^2 + [ (a^2 + b^2) y - b^2 z ]^2
    z = {(1, 0, 0, 0): Fraction(1)}
    y = {(0, 1, 0, 0): Fraction(1)}
    a = {(0, 0, 1, 0): Fraction(1)}
    b = {(0, 0, 0, 1): Fraction(1)}
    a2 = poly_mul(a, a)
    b2 = poly_mul(b, b)
    a2_plus_b2 = poly_add(a2, b2)
    z_minus_y = poly_add(z, poly_scale(Fraction(-1), y))
    lhs_sq = poly_mul(
        a2_plus_b2,
        poly_add(poly_mul(b2, poly_mul(z_minus_y, z_minus_y)), poly_mul(a2, poly_mul(y, y))),
    )
    inner = poly_add(poly_mul(a2_plus_b2, y), poly_scale(Fraction(-1), poly_mul(b2, z)))
    rhs_sq = poly_add(poly_mul(poly_mul(a2, b2), poly_mul(z, z)), poly_mul(inner, inner))
    check(lhs_sq == rhs_sq, "Symbolic completion-of-square identity failed in Q[z, y, a, b]")
    print("[PASS] 2. Symbolic completion-of-square identity verified identically in Q[z, y, a, b].")

    # 3. Lemma 4.1 & Theorem 2.1: Exact formal power-series expansion in Q[x, y][[eps]]/(eps^3)
    #    and symbolic operator factorization (d/dx + x)^2[F] == F'' + 2 x F' + (x^2 + 1) F.
    px = {(1, 0, 0): Fraction(1)}
    py = {(0, 1, 0): Fraction(1)}
    pe = {(0, 0, 1): Fraction(1)}
    u_series = poly_mul(
        poly_add(px, poly_mul(pe, py)),
        poly_add({(0, 0, 0): Fraction(1)}, poly_scale(Fraction(-1), poly_mul(pe, pe))),
    )
    u_mod_e3 = {k: v for k, v in u_series.items() if k[2] <= 2}
    expected_u = {
        (1, 0, 0): Fraction(1),
        (0, 1, 1): Fraction(1),
        (1, 0, 2): Fraction(-1),
    }
    check(u_mod_e3 == expected_u, f"u(eps) mod eps^3 mismatch: {u_mod_e3}")
    inv_chk = {
        k: v
        for k, v in poly_mul(
            {(0, 0, 0): Fraction(1), (0, 0, 2): Fraction(1)},
            {(0, 0, 0): Fraction(1), (0, 0, 2): Fraction(-1)},
        ).items()
        if k[2] <= 2
    }
    check(inv_chk == {(0, 0, 0): Fraction(1)}, "Formal inverse (1+eps^2)^(-1) mod eps^3 failed")

    def d_dx(poly: dict) -> dict:
        out = {}
        for k, v in poly.items():
            if k[0] > 0:
                nk = (k[0] - 1,) + k[1:]
                out[nk] = out.get(nk, Fraction(0)) + v * k[0]
        return out

    x_var = {(1, 0, 0, 0, 0, 0, 0): Fraction(1)}
    one_var = {(0, 0, 0, 0, 0, 0, 0): Fraction(1)}
    F_sym: dict = {}
    for j in range(6):
        cj = [0] * 7
        cj[0] = j
        cj[1 + j] = 1
        F_sym[tuple(cj)] = Fraction(1)
    w_sym = poly_add(d_dx(F_sym), poly_mul(x_var, F_sym))
    lhs_ode = poly_add(d_dx(w_sym), poly_mul(x_var, w_sym))
    rhs_ode = poly_add(
        d_dx(d_dx(F_sym)),
        poly_add(
            poly_scale(Fraction(2), poly_mul(x_var, d_dx(F_sym))),
            poly_mul(poly_add(poly_mul(x_var, x_var), one_var), F_sym),
        ),
    )
    check(lhs_ode == rhs_ode, "Symbolic (d/dx + x)^2 ODE factorization failed")
    print("[PASS] 3. Symbolic Q[x,y][[eps]]/(eps^3) expansion and (d/dx + x)^2 factorization verified.")

    # 4. Proposition 2.3(1)-(2): Exact symbolic derivation of D(u) in Q[u], exact rational moments,
    #    5-row degree-grouped table of Diff(u, t) (t = eps^2), and exact rational bound M_exact < 23.
    V = Fraction(53, 25)
    gm = {0: Fraction(1)}
    for two_j in range(2, 12, 2):
        gm[two_j] = Fraction(two_j - 1) * gm[two_j - 2]  # recurrence m_{2j} = (2j - 1) m_{2j - 2}
    check(
        (gm[0], gm[2], gm[4], gm[6], gm[8], gm[10])
        == (Fraction(1), Fraction(1), Fraction(3), Fraction(15), Fraction(105), Fraction(945)),
        "Gaussian even-moment recurrence failed",
    )

    mass = Fraction(82 * 1 + 16 * 1 + 9 * 3, 125)
    m2_ce = Fraction(82 * 1 + 16 * 3 + 9 * 15, 125) / V
    m4_ce = Fraction(82 * 3 + 16 * 15 + 9 * 105, 125) / (V * V)
    kappa_ce = V * Fraction(82 - 32, 82)
    check(mass == Fraction(1) and m2_ce == Fraction(1), "f_ce standardization failed")
    check(m4_ce == Fraction(135, 53) and kappa_ce == Fraction(53, 41), "f_ce m4 or kappa mismatch")
    check(Fraction(1, 2) * kappa_ce * (m4_ce - 1) == Fraction(1), "Second-order variance-matching identity failed")

    P_u = {(0,): Fraction(82), (1,): Fraction(16), (2,): Fraction(9)}
    Pp_u = {(0,): Fraction(16), (1,): Fraction(18)}
    Q1_u = poly_add(poly_scale(Fraction(2), Pp_u), poly_scale(Fraction(-1), P_u))
    Q1p_u = {(0,): Fraction(20), (1,): Fraction(-18)}
    u_1 = {(1,): Fraction(1)}
    fpp_u = poly_scale(
        V,
        poly_add(
            poly_add(Q1_u, poly_scale(Fraction(2), poly_mul(u_1, Q1p_u))),
            poly_scale(Fraction(-1), poly_mul(u_1, Q1_u)),
        ),
    )
    two_x_fp_u = poly_scale(Fraction(2), poly_mul(u_1, Q1_u))
    pot_u = poly_mul({(0,): Fraction(2) - kappa_ce, (1,): kappa_ce / V}, P_u)
    D_u = poly_scale(Fraction(1, 2), poly_add(poly_add(fpp_u, two_x_fp_u), pot_u))
    D_expected = {
        (0,): Fraction(-24),
        (1,): Fraction(19938, 205),
        (2,): Fraction(-8372, 205),
        (3,): Fraction(3366, 1025),
    }
    check(D_u == D_expected, f"D(u) mismatch: {D_u}")

    d_mom = [
        sum(D_u[(k,)] * gm[2 * (k + m)] for k in range(4)) / (Fraction(125) * (V**m))
        for m in range(3)
    ]
    check(d_mom[0] == 0 and d_mom[1] == 0, f"Zeroth or second moment of Delta_2 nonzero: {d_mom}")
    check(d_mom[2] == Fraction(41424, 115169), f"Fourth-moment defect mismatch: {d_mom[2]}")

    a_lin = {(1, 0, 0, 0): Fraction(1), (0, 1, 1, 1): Fraction(-1)}
    c_lin = {(1, 1, 0, 0): Fraction(1), (0, 0, 1, 1): Fraction(1)}
    u1_4, u2_4 = poly_mul(a_lin, a_lin), poly_mul(c_lin, c_lin)
    one4 = {(0, 0, 0, 0): Fraction(1)}
    P1_4 = poly_add(
        poly_scale(Fraction(82), one4),
        poly_add(poly_scale(Fraction(16), u1_4), poly_scale(Fraction(9), poly_mul(u1_4, u1_4))),
    )
    P2_4 = poly_add(
        poly_scale(Fraction(82), one4),
        poly_add(poly_scale(Fraction(16), u2_4), poly_scale(Fraction(9), poly_mul(u2_4, u2_4))),
    )
    prod_4 = poly_mul(P1_4, P2_4)

    one_plus_t = {(0, 0): Fraction(1), (0, 1): Fraction(1)}
    pows = [{(0, 0): Fraction(1)}]
    for _ in range(8):
        pows.append(poly_mul(pows[-1], one_plus_t))

    Np: dict = {}
    for (vxp, ep, sp, ip), val in prod_4.items():
        if sp % 2 == 1:
            continue
        check(vxp % 2 == 0 and ep % 2 == 0 and ip % 2 == 0, "Parity invariant violated")
        Np = poly_add(Np, poly_mul({(vxp // 2, ep // 2): val * gm[sp]}, pows[4 - ip // 2]))

    A0, A1, A2 = poly_scale(Fraction(82), pows[2]), poly_scale(Fraction(16), pows[1]), {(0, 0): Fraction(9)}
    B0, B1, B2 = poly_scale(Fraction(82), pows[2]), poly_mul({(0, 1): Fraction(16)}, pows[1]), {(0, 2): Fraction(9)}
    Nz = poly_add(
        poly_mul(A0, B0),
        poly_add(
            poly_scale(gm[2], poly_add(poly_mul(A0, B1), poly_mul(A1, B0))),
            poly_add(
                poly_scale(gm[4], poly_add(poly_mul(A0, B2), poly_add(poly_mul(A1, B1), poly_mul(A2, B0)))),
                poly_add(
                    poly_scale(gm[6], poly_add(poly_mul(A1, B2), poly_mul(A2, B1))),
                    poly_scale(gm[8], poly_mul(A2, B2)),
                ),
            ),
        ),
    )

    Pu_2 = {(0, 0): Fraction(82), (1, 0): Fraction(16), (2, 0): Fraction(9)}
    Ptu_2 = {(0, 0): Fraction(82), (1, 1): Fraction(16), (2, 2): Fraction(9)}
    Diff = poly_add(poly_mul(Np, Nz), poly_scale(Fraction(-125 * 125), poly_mul(poly_mul(Pu_2, Ptu_2), pows[8])))

    check(len(Diff) == 43, f"Expected 43 nonzero monomials in z_eps numerator, got {len(Diff)}")
    check(min(k[1] for k in Diff) == 1, "O(1) terms did not cancel identically in z_eps")
    t1_coeff = {(k,): Diff.get((k, 1), Fraction(0)) / Fraction(125 * 125 * 82) for k in range(4)}
    check(t1_coeff == D_expected, f"Leading t^1 rational numerator of z_eps did not match D(u): {t1_coeff}")
    check(Diff.get((4, 1), Fraction(0)) == 0, "Unexpected u^4*t^1 term in z_eps")

    # Verify the 5 degree-grouped exact rational sums S_k = sum_{m=0}^9 |c_{k,m}| 4^{-m} in Table 1:
    expected_rows = {
        0: (7, Fraction(6989490675, 128), Fraction(1, 82), Fraction(279579627, 537920000)),
        1: (8, Fraction(1394243057625, 4096), Fraction(1, 54), Fraction(3717981487, 755712000)),
        2: (9, Fraction(2228373296425, 16384), Fraction(1, 9), Fraction(89134931857, 7557120000)),
        3: (10, Fraction(764267124375, 65536), Fraction(2809, 5625), Fraction(381658018199, 83968000000)),
        4: (9, Fraction(170773059375, 262144), Fraction(2809, 5625), Fraction(17056054179, 67174400000)),
    }
    M_exact = Fraction(0)
    for k in range(5):
        exp_cnt, exp_Sk, w_k, exp_contrib = expected_rows[k]
        row_terms = [(m, val) for (ku, m), val in Diff.items() if ku == k]
        Sk = sum(abs(val) * (Fraction(1, 4) ** (m - 1)) for m, val in row_terms)
        contrib = Sk * w_k / Fraction(125 * 125 * 82)
        check(len(row_terms) == exp_cnt and Sk == exp_Sk and contrib == exp_contrib, f"Table 1 row k={k} mismatch")
        M_exact += contrib
    check(M_exact == Fraction(2730772647205579, 123936768000000), f"M_exact changed: {M_exact}")
    check(M_exact < Fraction(23), "Exact rational bound M_exact < 23 failed")
    print(f"[PASS] 4. Exact Q[u, eps^2] z_eps table (43 terms, 5 rows) and M_exact = {float(M_exact):.6f} < 23 verified.")

    # 5. Theorem 2.2(2) & Proposition 2.3(2): Dual-grid 1D numerical quadrature with analytical tail bound
    #    for I_KL(f_ce), plus cancellation-free finite-eps evaluation of D_KL(p_eps || q_eps) / eps^4.
    d_flt = [float(D_expected[(k,)]) for k in range(4)]

    def kl_integrand(y: float) -> float:
        u = y * y
        du = d_flt[0] + u * (d_flt[1] + u * (d_flt[2] + u * d_flt[3]))
        pu = 82.0 + u * (16.0 + 9.0 * u)
        return (du * du / pu) * math.exp(-0.5 * u)

    # Normalized analytical tail majorant on |y| >= R = 14:
    # For u = y^2 >= 196, |D(u)| <= 4*u^3 and P(u) >= 9*u^2 => D(u)^2 / P(u) <= (16/9)*u^4 < 2*y^8.
    # For y >= 14, y^7 / R^7 <= exp(7*(y-R)) <= exp((y^2-R^2)/4) => int_R^oo y^8 e^{-y^2/2} dy <= 2*R^7*e^{-R^2/2}.
    # Including the 1/(250*sqrt(2*pi)) prefactor and both tails (+/-y) gives 8*R^7*e^{-R^2/2}/(250*sqrt(2*pi)) < 3.8e-37.
    R = 14.0
    tail_kl = (8.0 * (R**7) * math.exp(-0.5 * R * R)) / (250.0 * math.sqrt(2.0 * math.pi))
    check(3.6e-37 < tail_kl < 3.8e-37, f"Analytical KL tail bound out of expected band: {tail_kl}")

    pref = 2.0 / (250.0 * math.sqrt(2.0 * math.pi))
    i_kl_2000 = pref * simpson_1d(kl_integrand, 0.0, R, 2000)
    i_kl_4000 = pref * simpson_1d(kl_integrand, 0.0, R, 4000)
    grid_shift = abs(i_kl_4000 - i_kl_2000)
    check(grid_shift < 1e-14, f"1D Simpson grid sensitivity too large: {grid_shift}")
    check(abs(i_kl_4000 - 0.039689747877281) < 1e-12, f"I_KL value mismatch: {i_kl_4000}")

    # Cancellation-free evaluation of z_eps directly from Diff(u, t) and phi_kl(z):
    diff_flt = [(k[0], k[1], float(v)) for k, v in Diff.items()]
    nz_flt = [(k[1], float(v)) for k, v in Nz.items()]

    eps_list = (1e-2, 2e-3, 5e-4)
    scaled_vals = []
    diffs = []
    for eps in eps_list:
        t = eps * eps
        t_pows = [1.0]
        for _ in range(11):
            t_pows.append(t_pows[-1] * t)
        nz_val = sum(c * t_pows[m] for m, c in nz_flt)
        one_pt = 1.0 + t
        inv_1pt = 1.0 / one_pt
        inv_1pt_4 = inv_1pt**4
        denom_pref = 125.0 * 125.0 * (one_pt**8)

        def dkl_y(y: float) -> float:
            u = (y * y) * inv_1pt
            u_pows = [1.0, u, u * u, u * u * u, u * u * u * u]
            diff_val = sum(c * u_pows[ku] * t_pows[kt] for ku, kt, c in diff_flt)
            pu = 82.0 + u * (16.0 + 9.0 * u)
            ptu = 82.0 + (t * u) * (16.0 + 9.0 * (t * u))
            ze = diff_val / (denom_pref * pu * ptu)
            q_hat = (pu * ptu) / (nz_val * inv_1pt_4)
            return q_hat * phi_kl(ze) * math.exp(-0.5 * y * y)

        dkl_val = (2.0 / math.sqrt(2.0 * math.pi)) * simpson_1d(dkl_y, 0.0, R, 2000)
        scaled = dkl_val / (eps**4)
        scaled_vals.append(scaled)
        diffs.append(abs(scaled - i_kl_4000))

    r1 = diffs[0] / diffs[1]
    r2 = diffs[1] / diffs[2]
    check(24.5 < r1 < 25.5 and 15.5 < r2 < 16.5, f"KL rate diagnostic ratios off: {(r1, r2)}")
    check(diffs[2] < 2e-7, f"KL limit discrepancy at eps=5e-4 too large: {diffs[2]}")
    print(
        f"[PASS] 5. Dual-grid I_KL(f_ce) = {i_kl_4000:.12f} (grid shift {grid_shift:.1e}, tail {tail_kl:.2e} < 3.8e-37); "
        f"scaled KL = ({scaled_vals[0]:.10f}, {scaled_vals[1]:.10f}, {scaled_vals[2]:.10f}), "
        f"residuals = ({diffs[0]:.2e}, {diffs[1]:.2e}, {diffs[2]:.2e}), ratios = ({r1:.2f}, {r2:.2f})."
    )
    print("ALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
