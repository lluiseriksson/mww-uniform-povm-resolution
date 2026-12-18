#!/usr/bin/env python3
"""
Layer 3: Comprehensive pytest suite (-W error) with adversarial negative controls.
"""

import json
import os
import sys
from fractions import Fraction

import mpmath as mp
import pytest

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO_ROOT, "verify"))

import verify_zero_float as vzf  # noqa: E402
import hp_check as hpc  # noqa: E402

mp.mp.dps = 50


def test_ast_audit_zero_float():
    path = os.path.join(REPO_ROOT, "verify", "verify_zero_float.py")
    assert vzf.ast_audit(path) == (0, 0, 0)


def test_mww_double_sum_collapse_exact():
    for d in range(2, 16):
        for a in range(1, d):
            b = d - a
            assert vzf.mww_double_sum(a, b) == vzf.F_closed(a, b)


def test_exact_step_ratios_and_monotonicity():
    for d in range(2, 18):
        for a in range(1, d // 2):
            b = d - a
            lhs = vzf.F_closed(a + 1, b - 1) / vzf.F_closed(a, b)
            rhs = (Fraction(a + 1, a) ** a) / (Fraction(b, b - 1) ** (b - 1))
            assert lhs == rhs
            assert lhs < 1
        for a in range(1, d):
            b = d - a
            lhs_comp = vzf.F_closed(a + 1, b) / vzf.F_closed(a, b)
            rhs_comp = (Fraction(a + 1, a) ** a) / (Fraction(d + 1, d) ** d)
            assert lhs_comp == rhs_comp
            assert lhs_comp < 1


def test_theorem2_parity_interlacing_and_sawtooth():
    for d in range(2, 61):
        lam = hpc.lambda_dyson(d, 2)
        thresh = mp.sqrt(2 / (mp.pi * (d + mp.mpf("0.5"))))
        if d % 2 == 0:
            m = d // 2
            lb = mp.sqrt(2 / (mp.pi * (d + mp.mpf("0.5") + mp.mpf(1) / (8 * m))))
            assert lb < lam < thresh
        else:
            assert thresh < lam < mp.sqrt(2 / (mp.pi * d))
    # Adversarial negative control: sqrt(d)*lambda(U_d) is NOT monotone across odd -> even steps!
    for m in range(1, 30):
        odd_scaled = mp.sqrt(2 * m + 1) * hpc.lambda_dyson(2 * m + 1, 2)
        even_scaled = mp.sqrt(2 * m + 2) * hpc.lambda_dyson(2 * m + 2, 2)
        assert odd_scaled > even_scaled


def test_theorem3_dyson_hierarchy_and_scaling():
    for d in range(2, 31):
        l1 = hpc.lambda_dyson(d, 1)
        l2 = hpc.lambda_dyson(d, 2)
        l4 = hpc.lambda_dyson(d, 4)
        assert l1 > l2 > l4
        # Exact scaling F^{(4)}(a, b) == F^{(2)}(2a, 2b)
        a = d // 2
        b = d - a
        assert abs(l4 - hpc.F_dyson(2 * a, 2 * b, 2)) < mp.mpf("1e-45")
        if d % 2 == 0:
            assert abs(l4 - hpc.lambda_dyson(2 * d, 2)) < mp.mpf("1e-45")
        else:
            # Adversarial negative control: odd d breaks lambda(U_d^{(4)}) == lambda(U_{2d}^{(2)})!
            assert l4 > hpc.lambda_dyson(2 * d, 2)


def test_theorem4_asymmetric_prior_adversarial_departure():
    # Adversarial negative control: balanced split a = floor(d/2) FAILS to minimize F_d(a; q) for q < 1/2!
    assert vzf.F_asym_exact(6, 4, Fraction(3, 10)) < vzf.F_asym_exact(5, 5, Fraction(3, 10))
    assert vzf.F_asym_exact(11, 9, Fraction(2, 5)) < vzf.F_asym_exact(10, 10, Fraction(2, 5))
    # Verify exact binomial sandwich for all a in 1..d-1
    for q in [Fraction(2, 5), Fraction(3, 10), Fraction(1, 5)]:
        for d in [4, 7, 10]:
            for a in range(1, d):
                b = d - a
                t = (q * a) / ((1 - q) * b + q * a)
                pa = Fraction(vzf.binom(d, a), 1) * (t ** a) * ((1 - t) ** b)
                exc = vzf.F_asym_exact(a, b, q) - (1 - 2 * q)
                assert Fraction(2, a + 1) * q * pa <= exc <= 2 * q * pa


def test_theorem5_werner_complex_vs_real_submultiplicativity():
    # Complex: W_d^{(2)} > lambda(U_d)^2 for all d = 2..30
    for d in range(2, 31):
        assert vzf.W_complex_exact(d) > vzf.lambda_U(d) ** 2
    # Real: sharp dichotomy at d=2 vs d >= 3!
    # Adversarial negative control: d=2 has W_2^{(1)} > lambda(U_2^R)^2, while d >= 3 reverses!
    assert hpc.W_werner_dyson(2, 1) > hpc.lambda_dyson(2, 1) ** 2
    for d in range(3, 41):
        assert hpc.W_werner_dyson(d, 1) < hpc.lambda_dyson(d, 1) ** 2
    # Exact rational odd-d verification
    assert vzf.W_R_odd_sq(3) == Fraction(1, 12)
    assert vzf.lam_R_odd_sq(3) == Fraction(1, 3)
    assert vzf.W_R_odd_sq(3) < vzf.lam_R_odd_sq(3) ** 2


def test_adversarial_non_uniform_operator_strict_uniqueness():
    # Adversarial negative control for Theorem 1(c) strict global uniqueness:
    # A traceless diagonal operator in d=3 with spectrum (1/3, 1/6, -1/2) has rank split (a=2, b=1)
    # and ||xi||_1 = 1, and MUST strictly exceed F(2, 1) = 4/9!
    # Evaluate exact spherical integral in d=3:
    # For xi = diag(mu1, mu2, mu3) with mu1 > mu2 > 0 > mu3, on simplex x1+x2+x3=1 (uniform, area 1/2):
    # ||U_3(xi)||_1 = 3 * 2 * int_{x1+x2<=1} |mu1 x1 + mu2 x2 + mu3 (1-x1-x2)| dx1 dx2.
    # For (1/3, 1/6, -1/2): mu1 x1 + mu2 x2 - 1/2 (1-x1-x2) = (5/6) x1 + (2/3) x2 - 1/2.
    # Zero line hits x1 = 3/5 (at x2=0) and x2 = 3/4 (at x1=0).
    # Negative region is triangle (0,0)-(3/5,0)-(0,3/4) of area (1/2)(3/5)(3/4) = 9/40.
    # Average value of (1/2 - (5/6)x1 - (2/3)x2) on that triangle is (1/3)*(1/2 + 0 + 0) = 1/6.
    # Integral of negative part = (9/40)*(1/6) = 3/80.
    # Since mean of mu1 x1 + mu2 x2 + mu3 x3 on simplex is (1/3)(mu1+mu2+mu3) = 0,
    # E|...| = 2 * (integral of neg part) / (area 1/2) = 4 * (3/80) = 3/20, times d=3 -> 9/20 = 0.45!
    # Compare 9/20 = 81/180 > 80/180 = 4/9 = F(2, 1)!!
    val_nonunif = Fraction(9, 20)
    val_unif = vzf.F_closed(2, 1)
    assert val_unif == Fraction(4, 9)
    assert val_nonunif > val_unif
    assert val_nonunif - val_unif == Fraction(1, 180)
    # Also verify 9/20 via 50-digit quadrature over the simplex!
    def inner(x1):
        # x2 in [0, 1 - x1], integrand = |(5/6)x1 + (2/3)x2 - 1/2|
        c = mp.mpf(5) / 6 * x1 - mp.mpf(1) / 2
        if c >= 0:
            return mp.quad(lambda x2: c + mp.mpf(2) / 3 * x2, [0, 1 - x1])
        x2_zero = -c * mp.mpf(3) / 2
        if x2_zero >= 1 - x1:
            return mp.quad(lambda x2: -(c + mp.mpf(2) / 3 * x2), [0, 1 - x1])
        return (
            mp.quad(lambda x2: -(c + mp.mpf(2) / 3 * x2), [0, x2_zero])
            + mp.quad(lambda x2: (c + mp.mpf(2) / 3 * x2), [x2_zero, 1 - x1])
        )
    q_val = 6 * (mp.quad(inner, [0, mp.mpf(3) / 5]) + mp.quad(inner, [mp.mpf(3) / 5, 1]))
    assert abs(q_val - mp.mpf(9) / 20) < mp.mpf("1e-45")


def test_zero_float_and_hp_reports_exist():
    zf_path = os.path.join(REPO_ROOT, "verify", "zero_float_certs.json")
    hp_path = os.path.join(REPO_ROOT, "verify", "hp_check_report.json")
    assert os.path.isfile(zf_path)
    assert os.path.isfile(hp_path)
    with open(zf_path, "r", encoding="utf-8") as f:
        zf = json.load(f)
    with open(hp_path, "r", encoding="utf-8") as f:
        hp = json.load(f)
    assert zf["collapse_checks"] == 190
    assert mp.mpf(hp["max_quad_err"]) < mp.mpf("1e-42")

def test_real_product_measurement_kernel_zero():
    """Adversarial control (Hardy-Wootters local-tomography failure):
    X = (1/4) A otimes A with A = [[0, 1], [-1, 0]] oplus 0_{d-2} is real symmetric,
    traceless, has trace norm 1, and satisfies <u otimes v, X (u otimes v)> = 0
    for all real vectors u, v in R^d, so lambda(U_d^R otimes U_d^R) = 0 for all d >= 2."""
    from fractions import Fraction
    # Check exact algebraic properties in d = 2, 3, 4 on exact integer/rational vectors
    for d in [2, 3, 4]:
        # Build A (d x d skew-symmetric)
        A = [[Fraction(0) for _ in range(d)] for _ in range(d)]
        A[0][1] = Fraction(1)
        A[1][0] = Fraction(-1)
        # X = (1/4) A kron A (d^2 x d^2)
        n = d * d
        X = [[Fraction(0) for _ in range(n)] for _ in range(n)]
        for i in range(d):
            for j in range(d):
                for k in range(d):
                    for l in range(d):
                        X[i * d + k][j * d + l] = Fraction(1, 4) * A[i][j] * A[k][l]
        # Symmetry X^T == X and Tr(X) == 0
        for r in range(n):
            assert X[r][r] == 0
            for c in range(n):
                assert X[r][c] == X[c][r]
        # Exact trace norm: A has singular values (1, 1, 0, ..., 0), so ||A||_1 = 2, ||X||_1 = (1/4)*2*2 = 1.
        # Verify X^2 is a rank-4 orthogonal projection scaled by 1/16, so Tr(sqrt(X^2)) = 4 * (1/4) = 1:
        X2 = [[sum(X[r][m] * X[m][c] for m in range(n)) for c in range(n)] for r in range(n)]
        for r in range(n):
            for c in range(n):
                expected = Fraction(1, 16) if (r == c and (r // d) < 2 and (r % d) < 2) else Fraction(0)
                assert X2[r][c] == expected
        # Product expectation <u otimes v, X (u otimes v)> == 0 for arbitrary real vectors u, v
        for u in ([Fraction(1), Fraction(2)] + [Fraction(3)] * (d - 2),
                  [Fraction(-5), Fraction(7)] + [Fraction(1)] * (d - 2)):
            for v in ([Fraction(4), Fraction(-3)] + [Fraction(2)] * (d - 2),
                      [Fraction(11), Fraction(13)] + [Fraction(-2)] * (d - 2)):
                uv = [u[i] * v[k] for i in range(d) for k in range(d)]
                quad = sum(uv[r] * X[r][c] * uv[c] for r in range(n) for c in range(n))
                assert quad == 0
