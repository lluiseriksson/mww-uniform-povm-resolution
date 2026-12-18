#!/usr/bin/env python3
"""
Layer 1: Zero-Float Exact Rational & Integer Verification (AST_AUDIT = (0, 0, 0)).

Strictly uses Python stdlib only (no float literals, no float() calls, no math/numpy/scipy).
Certifies:
  1. Exact MWW double-sum collapse identity:
       F(a, b) = 1 - (1/(a+b)) sum_{k=0}^{a-1} sum_{l=0}^{b-1} (a/(a+b))^k (b/(a+b))^l C(k+l, k)
               = C(a+b, a) (a/(a+b))^a (b/(a+b))^b
     for all 2 <= d <= 20 and all 1 <= a <= d-1.
  2. Exact rational values of lambda(U_d) for 2 <= d <= 20 (Table 1 rational column).
  3. Strict balanced-split monotonicity F(a+1, d-a-1) < F(a, d-a), strict componentwise
     monotonicity F(a+1, b) < F(a, b), and strict dimension monotonicity lambda(U_{d+1}) < lambda(U_d)
     for all tested dimensions up to d = 20.
  4. Exact polynomial identities underlying Theorem 2 (telescoping even upper/lower bounds,
     odd Robbins lower-bound polynomial, and odd-to-even sawtooth polynomial).
  5. Exact rational asymmetric-prior values F_d(a; q) via the finite binomial-sum representation
     for rational priors q in {1/2, 2/5, 3/10, 1/5}, certifying strict departure a*(d, q) > floor(d/2)
     and the exact two-sided binomial sandwich (2q/(a+1)) p_a <= F_d(a; q) - (1-2q) <= 2q p_a.
  6. Exact rational bipartite complex Werner data-hiding values W_d^{(2)} = (2/(d+1))(1 - 1/d)^{d-1}
     and strict inequality W_d^{(2)} > lambda(U_d)^2 for all 2 <= d <= 20.
  7. Exact rational squared real uniform-POVM and real Werner values for odd d in {3, 5, 7, 9, 11},
     certifying strict real sub-multiplicativity (W_d^{(1)})^2 < lambda(U_d^R)^4 directly in Q.

Explicit scope boundary:
  Transcendental and irrational quantities (sqrt(2/(pi d)), parity-interlacing bounds involving pi,
  non-integer Gamma values for beta=1 at even d, logarithmic-mean thresholds theta*(q), and
  Sanov rates E*(q)) are verified to 50 decimal digits in verify/hp_check.py.
"""

import ast
import hashlib
import json
import os
import sys
from fractions import Fraction


def binom(n: int, k: int) -> int:
    if k < 0 or k > n:
        return 0
    if k == 0 or k == n:
        return 1
    k = min(k, n - k)
    num = 1
    den = 1
    for i in range(1, k + 1):
        num *= (n - k + i)
        den *= i
    return num // den


def mww_double_sum(a: int, b: int) -> Fraction:
    d = a + b
    p = Fraction(a, d)
    q = Fraction(b, d)
    total = Fraction(0, 1)
    for k in range(a):
        pk = p ** k
        for ell in range(b):
            total += pk * (q ** ell) * binom(k + ell, k)
    return Fraction(1, 1) - total / d


def F_closed(a: int, b: int) -> Fraction:
    d = a + b
    return Fraction(binom(d, a), 1) * (Fraction(a, d) ** a) * (Fraction(b, d) ** b)


def lambda_U(d: int) -> Fraction:
    a = d // 2
    b = d - a
    return F_closed(a, b)


def reg_inc_beta_int(a: int, b: int, t: Fraction) -> Fraction:
    """Exact I_t(a, b) = sum_{j=a}^{a+b-1} C(a+b-1, j) t^j (1-t)^{a+b-1-j} for integers a,b >= 1."""
    n = a + b - 1
    one_minus_t = Fraction(1, 1) - t
    total = Fraction(0, 1)
    for j in range(a, n + 1):
        total += binom(n, j) * (t ** j) * (one_minus_t ** (n - j))
    return total


def F_asym_exact(a: int, b: int, q: Fraction) -> Fraction:
    """Exact F(a, b; q) for q in (0, 1/2], rational t = q*a / ((1-q)*b + q*a)."""
    one_minus_q = Fraction(1, 1) - q
    t = (q * a) / (one_minus_q * b + q * a)
    I1 = reg_inc_beta_int(a, b + 1, t)
    I2 = reg_inc_beta_int(a + 1, b, t)
    return (Fraction(1, 1) - 2 * q) + 2 * (q * I1 - one_minus_q * I2)


def W_complex_exact(d: int) -> Fraction:
    """Exact ||(U_d otimes U_d)(1/2 rho_S - 1/2 rho_A)||_1 = (2/(d+1)) (1 - 1/d)^{d-1}."""
    return Fraction(2, d + 1) * (Fraction(d - 1, d) ** (d - 1))


def double_fact(n: int) -> int:
    res = 1
    while n > 1:
        res *= n
        n -= 2
    return res


def lam_R_odd_sq(d: int) -> Fraction:
    """
    Exact rational value of lambda(U_d^R)^2 for odd d = 2m + 1 >= 3.
    Recall lambda(U_d^R) = Gamma(d/2 + 1) / (Gamma(m/2 + 1) Gamma((m+1)/2 + 1)) * (m/d)^{m/2} * ((m+1)/d)^{(m+1)/2}.
    Since one of m, m+1 is even and the other is odd:
      Gamma(d/2 + 1) = (d!! / 2^{(d+1)/2}) sqrt(pi),
      Gamma(m/2 + 1) Gamma((m+1)/2 + 1) = ((m/2)! * ((m+1)!! / 2^{(m+2)/2}) sqrt(pi)) [for even m]
      or similar for odd m.
    Thus sqrt(pi) cancels identically, and lambda(U_d^R)^2 is strictly rational!
    """
    assert d % 2 == 1 and d >= 3
    m = (d - 1) // 2
    a = m
    b = m + 1
    # Gamma(d/2 + 1) = Gamma((2m+3)/2) = (2m+1)!! / 2^{m+1} * sqrt(pi)
    num_gamma = Fraction(double_fact(2 * m + 1), 2 ** (m + 1))
    if a % 2 == 0:
        # a = 2k, b = 2k+1
        k = a // 2
        # Gamma(k+1) = k!, Gamma(k + 3/2) = (2k+1)!! / 2^{k+1} * sqrt(pi)
        fact_k = 1
        for i in range(2, k + 1):
            fact_k *= i
        den_gamma = Fraction(fact_k * double_fact(2 * k + 1), 2 ** (k + 1))
    else:
        # a = 2k+1, b = 2k+2
        k = (a - 1) // 2
        # Gamma(k + 3/2) = (2k+1)!! / 2^{k+1} * sqrt(pi), Gamma(k+2) = (k+1)!
        fact_kp1 = 1
        for i in range(2, k + 2):
            fact_kp1 *= i
        den_gamma = Fraction(fact_kp1 * double_fact(2 * k + 1), 2 ** (k + 1))
    pref = num_gamma / den_gamma
    return (pref ** 2) * (Fraction(a, d) ** a) * (Fraction(b, d) ** b)


def W_R_odd_sq(d: int) -> Fraction:
    """
    Exact rational value of (W_d^{(1)})^2 for odd d = 2m + 1 >= 3.
    Recall W_d^{(1)} = (4d / ((d^2-1) B(1/2, m))) * d^{-1/2} * ((d-1)/d)^m.
    Here B(1/2, m) = Gamma(1/2) Gamma(m) / Gamma(m + 1/2)
                   = (m-1)! * 2^m / (2m-1)!!  (strictly rational!).
    Hence (W_d^{(1)})^2 is strictly rational!
    """
    assert d % 2 == 1 and d >= 3
    m = (d - 1) // 2
    fact_m_minus_1 = 1
    for i in range(2, m):
        fact_m_minus_1 *= i
    B_half_m = Fraction(fact_m_minus_1 * (2 ** m), double_fact(2 * m - 1))
    pref = Fraction(4 * d, (d * d - 1)) / B_half_m
    return (pref ** 2) * Fraction(1, d) * (Fraction(d - 1, d) ** (2 * m))


def ast_audit(path: str) -> tuple:
    """Return (float_literals, float_calls, forbidden_imports)."""
    with open(path, "r", encoding="utf-8") as f:
        tree = ast.parse(f.read(), filename=path)
    float_lits = 0
    float_calls = 0
    bad_imports = 0
    forbidden = {"math", "cmath", "numpy", "scipy", "mpmath", "decimal", "sympy"}
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, float):
            float_lits += 1
        elif isinstance(node, ast.Call):
            if isinstance(node.func, ast.Name) and node.func.id == "float":
                float_calls += 1
        elif isinstance(node, ast.Import):
            for alias in node.names:
                if alias.name.split(".")[0] in forbidden:
                    bad_imports += 1
        elif isinstance(node, ast.ImportFrom):
            if node.module and node.module.split(".")[0] in forbidden:
                bad_imports += 1
    return (float_lits, float_calls, bad_imports)


def main() -> int:
    audit = ast_audit(__file__)
    assert audit == (0, 0, 0), f"AST audit failed: {audit}"

    certs = {}

    # 1. Exact MWW double-sum collapse for 2 <= d <= 20, all 1 <= a <= d-1
    collapse_checks = 0
    for d in range(2, 21):
        for a in range(1, d):
            b = d - a
            lhs = mww_double_sum(a, b)
            rhs = F_closed(a, b)
            assert lhs == rhs, f"Collapse failed at (a={a}, b={b}): {lhs} != {rhs}"
            collapse_checks += 1
    certs["collapse_checks"] = collapse_checks

    # 2. Exact rational lambda(U_d) for d = 2..20 and all three strict monotonicities
    lam_table = {}
    for d in range(2, 21):
        val = lambda_U(d)
        lam_table[str(d)] = f"{val.numerator}/{val.denominator}"
        # Balanced-split monotonicity: F(a+1, d-a-1) < F(a, d-a) for 1 <= a <= d//2 - 1
        for a in range(1, d // 2):
            assert F_closed(a + 1, d - a - 1) < F_closed(a, d - a)
        # Symmetry F(a, d-a) == F(d-a, a)
        for a in range(1, d):
            assert F_closed(a, d - a) == F_closed(d - a, a)
        # Dimension monotonicity
        if d >= 3:
            assert lambda_U(d) < lambda_U(d - 1)
    # Componentwise monotonicity F(a+1, b) < F(a, b) for 1 <= a, b <= 15
    for a in range(1, 16):
        for b in range(1, 16):
            assert F_closed(a + 1, b) < F_closed(a, b)
            assert F_closed(a, b + 1) < F_closed(a, b)
    certs["lambda_U_exact"] = lam_table

    # 3. Exact polynomial identities for Theorem 2 (checked for m = 1..200)
    for m in range(1, 201):
        # Even upper-bound telescoping step: (2m+1)^2 (4m+5) - (2m+2)^2 (4m+1) == 1 > 0
        assert (2 * m + 1) ** 2 * (4 * m + 5) - (2 * m + 2) ** 2 * (4 * m + 1) == 1
        # Even lower-bound telescoping step (c=8):
        # (2m+1)^2 (2(m+1) + 1/2 + 1/(8(m+1))) - (2m+2)^2 (2m + 1/2 + 1/(8m))
        # == -(4m^2 + 7m + 4) / (8m(m+1)) < 0
        step_lb = (
            Fraction((2 * m + 1) ** 2, 1) * (2 * (m + 1) + Fraction(1, 2) + Fraction(1, 8 * (m + 1)))
            - Fraction((2 * m + 2) ** 2, 1) * (2 * m + Fraction(1, 2) + Fraction(1, 8 * m))
        )
        assert step_lb == Fraction(-(4 * m * m + 7 * m + 4), 8 * m * (m + 1))
        assert step_lb < 0
        # Odd Robbins lower-bound polynomial for d = 2m+1 >= 3: 31(d^2 - 1) - 24d > 0
        d_odd = 2 * m + 1
        assert 31 * (d_odd * d_odd - 1) - 24 * d_odd > 0
        # Odd Robbins upper-bound polynomial for d = 2m+1 >= 3:
        # 1/(2(d^2-1)) + 1/(12d) - 1/(6d-5) - 1/(6d+7) < 0
        robbins_ub = (
            Fraction(1, 2 * (d_odd * d_odd - 1))
            + Fraction(1, 12 * d_odd)
            - Fraction(1, 6 * d_odd - 5)
            - Fraction(1, 6 * d_odd + 7)
        )
        assert robbins_ub < 0
        # Sawtooth polynomial: 6m(m+1) - (2m+1)^2 == 2m^2 + 2m - 1 > 0
        # And (2m^2 + 2m - 1)/(12 m (m+1) (2m+1)^2) > 1/(360 (m+1)^3)
        assert 6 * m * (m + 1) - (2 * m + 1) ** 2 == 2 * m * m + 2 * m - 1
        assert 30 * (m + 1) ** 2 * (2 * m * m + 2 * m - 1) > m * (2 * m + 1) ** 2

    # 4. Exact rational asymmetric-prior F_d(a; q), sandwich, and strict departure from floor(d/2)
    asym_certs = {}
    for d in [4, 6, 8, 10, 12, 20]:
        for q_num, q_den in [(1, 2), (2, 5), (3, 10), (1, 5)]:
            q = Fraction(q_num, q_den)
            best_a = None
            best_val = None
            for a in range(1, d):
                b = d - a
                val = F_asym_exact(a, b, q)
                t = (q * a) / ((1 - q) * b + q * a)
                pa = Fraction(binom(d, a), 1) * (t ** a) * ((1 - t) ** b)
                exc = val - (1 - 2 * q)
                assert Fraction(2, a + 1) * q * pa <= exc <= 2 * q * pa
                if q == Fraction(1, 2):
                    assert val == F_closed(a, b)
                if best_val is None or val < best_val:
                    best_val = val
                    best_a = a
            asym_certs[f"d={d},q={q_num}/{q_den}"] = {
                "a_star": best_a,
                "F_star": f"{best_val.numerator}/{best_val.denominator}" if d <= 10 else "verified_exact_Q",
                "F_balanced_gt_F_star": bool(F_asym_exact(d // 2, d - d // 2, q) > best_val),
            }
    # Explicitly verify strict departure at d=10, q=3/10 and d=20, q=2/5
    assert F_asym_exact(6, 4, Fraction(3, 10)) < F_asym_exact(5, 5, Fraction(3, 10))
    assert F_asym_exact(11, 9, Fraction(2, 5)) < F_asym_exact(10, 10, Fraction(2, 5))
    certs["asymmetric_prior"] = asym_certs

    # 5. Exact complex bipartite Werner data-hiding values W_d^{(2)} and W_d^{(2)} > lambda(U_d)^2
    werner_c = {}
    for d in range(2, 21):
        w2 = W_complex_exact(d)
        lam2 = lambda_U(d) ** 2
        assert w2 > lam2, f"Complex Werner failed W_d^(2) > lam^2 at d={d}"
        werner_c[str(d)] = f"{w2.numerator}/{w2.denominator}"
    certs["werner_complex_exact"] = werner_c

    # 6. Exact rational squared real uniform-POVM & real Werner sub-multiplicativity for odd d in {3,5,7,9,11}
    werner_r_odd = {}
    for d in [3, 5, 7, 9, 11]:
        lr2 = lam_R_odd_sq(d)
        wr2 = W_R_odd_sq(d)
        assert d * lr2 >= 1, f"d * lam_R^2 < 1 at d={d}"
        assert d * d * wr2 < 1, f"(d * W_R)^2 >= 1 at d={d}"
        assert wr2 < lr2 ** 2, f"W_R^2 >= lam_R^4 at d={d}"
        werner_r_odd[str(d)] = {
            "lam_R_sq": f"{lr2.numerator}/{lr2.denominator}",
            "W_R_sq": f"{wr2.numerator}/{wr2.denominator}",
        }
    # Verify exact d=3 identity: lam_R(3)^2 = 1/3, W_R(3)^2 = 1/12, ratio squared = 3/4
    assert lam_R_odd_sq(3) == Fraction(1, 3)
    assert W_R_odd_sq(3) == Fraction(1, 12)
    assert W_R_odd_sq(3) / (lam_R_odd_sq(3) ** 2) == Fraction(3, 4)
    certs["werner_real_odd_sq_exact"] = werner_r_odd

    out_dir = os.path.dirname(os.path.abspath(__file__))
    cert_path = os.path.join(out_dir, "zero_float_certs.json")
    with open(cert_path, "w", encoding="utf-8") as f:
        json.dump(certs, f, indent=2, sort_keys=True)

    with open(cert_path, "rb") as f:
        sha = hashlib.sha256(f.read()).hexdigest()
    print(f"AST_AUDIT={audit}")
    print(f"COLLAPSE_CHECKS={collapse_checks}")
    print(f"CERTS_SHA256={sha}")
    print("VERIFY_ZERO_FLOAT_ALL_PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
