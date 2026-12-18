#!/usr/bin/env python3
"""
Layer 2: 50-Digit Arbitrary-Precision Verification (mpmath, mp.dps = 50).

Verifies all decimal and transcendental values reported in Tables 1-4 and Appendix A:
  1. Direct 50-digit tanh-sinh numerical quadrature (mp.quad, method='tanh-sinh')
     of the Beta-integral representations of F^{(beta)}(a, b), F(a, b; q), and
     bipartite Werner W_d^{(beta)} (beta in {1, 2}, d in {2, 3, 4, 5}) against
     their closed forms (15 quadrature checks total).
  2. Exact parity-interlacing bounds and odd-to-even sawtooth drop for all 2 <= d <= 101,
     plus exact O(d^{-2}) parity-split asymptotics (+1/32 even vs +17/32 odd).
  3. Dyson-index hierarchy lambda(U_d^{(1)}) > lambda(U_d^{(2)}) > lambda(U_d^{(4)})
     and quaternionic-complex scaling for EVERY integer d = 2..50.
  4. Asymmetric-prior logarithmic-mean rank fraction theta*(q), Sanov rate E*(q),
     and exact Specht-ratio identity exp(E*(q)) = (h-1) h^{1/(h-1)} / (e ln h).
  5. Bipartite Werner data-hiding constants W_d^{(beta)} for beta in {1, 2} and
     2 <= d <= 200, plus exact odd-d real Stirling prefactor (1 - d^{-2})^{-1}
     for odd d = 3..51 and analytic threshold checks.

All numeric values in hp_check_report.json are stored with 30 significant digits
so that downstream table-parity rounding is performed ONCE directly from 30-digit
ground truth (zero double-rounding).
"""

import json
import os
import sys
import mpmath as mp

mp.mp.dps = 50


def F_dyson(a: int, b: int, beta) -> mp.mpf:
    a_m = mp.mpf(a)
    b_m = mp.mpf(b)
    d_m = a_m + b_m
    bt = mp.mpf(beta)
    ua = bt * a_m / 2
    ub = bt * b_m / 2
    ud = bt * d_m / 2
    return (
        (mp.gamma(ud + 1) / (mp.gamma(ua + 1) * mp.gamma(ub + 1)))
        * ((a_m / d_m) ** ua)
        * ((b_m / d_m) ** ub)
    )


def lambda_dyson(d: int, beta) -> mp.mpf:
    a = d // 2
    b = d - a
    return F_dyson(a, b, beta)


def F_asym_hp(a: int, b: int, q) -> mp.mpf:
    qm = mp.mpf(q)
    t = (qm * a) / ((1 - qm) * b + qm * a)
    I1 = mp.betainc(a, b + 1, 0, t, regularized=True)
    I2 = mp.betainc(a + 1, b, 0, t, regularized=True)
    return (1 - 2 * qm) + 2 * (qm * I1 - (1 - qm) * I2)


def W_werner_dyson(d: int, beta) -> mp.mpf:
    dm = mp.mpf(d)
    bt = mp.mpf(beta)
    Bval = mp.beta(bt / 2, bt * (dm - 1) / 2)
    return (
        (4 * dm / (bt * (dm * dm - 1) * Bval))
        * (dm ** (-bt / 2))
        * ((1 - 1 / dm) ** (bt * (dm - 1) / 2))
    )


def R_stirling(x) -> mp.mpf:
    xm = mp.mpf(x)
    return mp.loggamma(xm + 1) - (xm * mp.log(xm) - xm + mp.mpf("0.5") * mp.log(2 * mp.pi * xm))


def main() -> int:
    report = {}

    # 1. Direct 50-digit tanh-sinh quadrature for F^{(beta)}, F(a,b;q), and W_d^{(beta)}
    quad_err_max = mp.mpf(0)
    quad_count = 0
    for (a, b, beta, q) in [
        (1, 1, 2, mp.mpf("0.5")),
        (1, 2, 2, mp.mpf("0.5")),
        (2, 3, 2, mp.mpf("0.5")),
        (2, 3, 1, mp.mpf("0.5")),
        (2, 3, 4, mp.mpf("0.5")),
        (3, 2, 2, mp.mpf("0.3")),
        (6, 4, 2, mp.mpf("0.3")),
    ]:
        d = a + b
        ua = mp.mpf(beta) * a / 2
        ub = mp.mpf(beta) * b / 2
        Bval = mp.beta(ua, ub)
        t = (q * a) / ((1 - q) * b + q * a)
        integrand = lambda u: abs(((1 - q) / a) * u - (q / b) * (1 - u)) * (u ** (ua - 1)) * ((1 - u) ** (ub - 1)) / Bval
        val_quad = d * (
            mp.quad(integrand, [0, t], method="tanh-sinh")
            + mp.quad(integrand, [t, 1], method="tanh-sinh")
        )
        val_closed = F_dyson(a, b, beta) if q == mp.mpf("0.5") else F_asym_hp(a, b, q)
        err = abs(val_quad - val_closed)
        if err > quad_err_max:
            quad_err_max = err
        assert err < mp.mpf("1e-42"), f"F quad mismatch at {(a, b, beta, q)}: err={err}"
        quad_count += 1

    # Direct tanh-sinh quadrature for bipartite Werner W_d^{(beta)} (beta in {1, 2}, d in {2, 3, 4, 5})
    for beta in [1, 2]:
        for d in [2, 3, 4, 5]:
            dm = mp.mpf(d)
            bt = mp.mpf(beta)
            ua = bt / 2
            ub = bt * (dm - 1) / 2
            Bval = mp.beta(ua, ub)
            mu = 1 / dm
            # Smooth change of variables u = sin^2(theta) eliminates u^{-1/2} endpoint singularities for beta=1
            th_mu = mp.asin(mp.sqrt(mu))
            integrand_th = lambda th: (
                2 * abs(mp.sin(th) ** 2 - mu)
                * (mp.sin(th) ** (2 * ua - 1))
                * (mp.cos(th) ** (2 * ub - 1))
                / Bval
            )
            val_quad = (dm * dm / (dm * dm - 1)) * (
                mp.quad(integrand_th, [0, th_mu], method="tanh-sinh")
                + mp.quad(integrand_th, [th_mu, mp.pi / 2], method="tanh-sinh")
            )
            val_closed = W_werner_dyson(d, beta)
            err = abs(val_quad - val_closed)
            if err > quad_err_max:
                quad_err_max = err
            assert err < mp.mpf("1e-42"), f"Werner quad mismatch at (d={d}, beta={beta}): err={err}"
            quad_count += 1

    report["quad_method"] = "tanh-sinh"
    report["quad_checks"] = quad_count
    report["max_quad_err"] = mp.nstr(quad_err_max, 6)

    # 2. Table 1 & parity interlacing / sawtooth for all 2 <= d <= 101
    t1 = []
    t1_ds = set(list(range(2, 13)) + [20, 21, 50, 51, 100, 101])
    for d in range(2, 102):
        lam = lambda_dyson(d, 2)
        sep = mp.sqrt(2 / (mp.pi * (d + mp.mpf("0.5"))))
        if d % 2 == 0:
            m = d // 2
            lb = mp.sqrt(2 / (mp.pi * (2 * m + mp.mpf("0.5") + mp.mpf(1) / (8 * m))))
            assert lb < lam < sep
        else:
            ub = mp.sqrt(2 / (mp.pi * d))
            assert sep < lam < ub
            if d + 1 <= 101:
                assert mp.sqrt(d) * lam > mp.sqrt(d + 1) * lambda_dyson(d + 1, 2)
        if d in t1_ds:
            base = mp.sqrt(2 / (mp.pi * d))
            c2_eff = (d * d) * (lam / base - 1 + mp.mpf(1) / (4 * d))
            t1.append({
                "d": d,
                "lam_30": mp.nstr(lam, 30),
                "sqrt_d_lam_30": mp.nstr(mp.sqrt(d) * lam, 30),
                "thresh_30": mp.nstr(sep, 30),
                "c2_eff_30": mp.nstr(c2_eff, 30),
            })
    report["table1"] = t1

    # 3. Dyson-index hierarchy and scaling for EVERY integer d = 2..50
    t2 = []
    t2_ds = {2, 3, 4, 5, 6, 8, 10, 20, 50}
    for d in range(2, 51):
        lR = lambda_dyson(d, 1)
        lC = lambda_dyson(d, 2)
        lH = lambda_dyson(d, 4)
        assert lR > lC > lH
        if d % 2 == 0:
            assert abs(lH - lambda_dyson(2 * d, 2)) < mp.mpf("1e-45")
        else:
            assert abs(lH - F_dyson(d - 1, d + 1, 2)) < mp.mpf("1e-45")
            assert lH > lambda_dyson(2 * d, 2)
        if d in t2_ds:
            t2.append({
                "d": d,
                "lam_R_30": mp.nstr(lR, 30),
                "lam_C_30": mp.nstr(lC, 30),
                "lam_H_30": mp.nstr(lH, 30),
                "ratio_RC_30": mp.nstr(lR / lC, 30),
                "ratio_HC_30": mp.nstr(lH / lC, 30),
            })
    report["table2_dyson"] = t2

    # Strict convexity phi''(u) = 1/u - psi_1(u+1) > 0
    for u_str in ["0.01", "0.1", "0.5", "1.0", "2.0", "10.0", "100.0"]:
        u = mp.mpf(u_str)
        assert (1 / u - mp.psi(1, u + 1)) > 0

    # 4. Asymmetric-prior logarithmic-mean threshold theta*(q), Sanov rate E*(q), and Specht ratio
    t3 = []
    for q_num, q_den in [(9, 20), (2, 5), (3, 10), (1, 5), (1, 10)]:
        q = mp.mpf(q_num) / mp.mpf(q_den)
        L_mean = (1 - 2 * q) / mp.log((1 - q) / q)
        th_star = (1 - q - L_mean) / (1 - 2 * q)
        E_star = mp.log(L_mean) - th_star * mp.log(q) - (1 - th_star) * mp.log(1 - q)
        E_half = -mp.log(2 * mp.sqrt(q * (1 - q)))
        assert mp.mpf("0.5") < th_star < 1
        assert E_star > E_half > 0
        # Verify exact Specht-ratio identity exp(E*(q)) = (h-1) h^{1/(h-1)} / (e ln h)
        h = (1 - q) / q
        specht = (h - 1) * (h ** (1 / (h - 1))) / (mp.e * mp.log(h))
        assert abs(mp.exp(E_star) - specht) < mp.mpf("1e-46")
        a_stars = {}
        emp_rates = {}
        for d in [10, 20, 50, 100]:
            best_a = None
            best_exc = None
            for a in range(1, d):
                exc = F_asym_hp(a, d - a, q) - (1 - 2 * q)
                if best_exc is None or exc < best_exc:
                    best_exc = exc
                    best_a = a
            a_stars[str(d)] = best_a
            emp_rates[str(d)] = mp.nstr(-mp.log(best_exc) / d, 12)
        t3.append({
            "q": f"{q_num}/{q_den}",
            "L_mean_30": mp.nstr(L_mean, 30),
            "theta_star_30": mp.nstr(th_star, 30),
            "E_star_30": mp.nstr(E_star, 30),
            "E_half_30": mp.nstr(E_half, 30),
            "a_stars": a_stars,
            "emp_rates": emp_rates,
        })
    report["table3_asym"] = t3

    # 5. Bipartite Werner data hiding: Complex (beta=2) and Real (beta=1) for d = 2..200
    t4 = []
    for d in [2, 3, 4, 5, 6, 8, 10, 20, 50, 100]:
        wC = W_werner_dyson(d, 2)
        lC2 = lambda_dyson(d, 2) ** 2
        wR = W_werner_dyson(d, 1)
        lR2 = lambda_dyson(d, 1) ** 2
        assert wC > lC2
        if d == 2:
            assert wR > lR2
        else:
            assert wR < lR2
            assert d * wR < mp.sqrt(8 / (mp.pi * mp.e)) < 1 <= d * lR2
        t4.append({
            "d": d,
            "W_C_30": mp.nstr(wC, 30),
            "lam_C2_30": mp.nstr(lC2, 30),
            "ratio_C_30": mp.nstr(wC / lC2, 30),
            "W_R_30": mp.nstr(wR, 30),
            "lam_R2_30": mp.nstr(lR2, 30),
            "ratio_R_30": mp.nstr(wR / lR2, 30),
        })
    for d in range(3, 201):
        assert W_werner_dyson(d, 2) > lambda_dyson(d, 2) ** 2
        assert W_werner_dyson(d, 1) < lambda_dyson(d, 1) ** 2

    # 6. Exact odd-d real Stirling prefactor (1 - d^{-2})^{-1} and Theorem 5 analytic thresholds
    for d in range(3, 52, 2):
        lhs = d * (lambda_dyson(d, 1) ** 2)
        rhs = (4 / mp.pi) * ((1 - mp.mpf(1) / (d * d)) ** (-1)) * mp.exp(
            2 * R_stirling(mp.mpf(d) / 2)
            - 2 * R_stirling(mp.mpf(d - 1) / 4)
            - 2 * R_stirling(mp.mpf(d + 1) / 4)
        )
        assert abs(lhs - rhs) < mp.mpf("1e-46"), f"Odd real Stirling mismatch at d={d}"

    assert abs(4 * W_werner_dyson(4, 1) - 8 * mp.sqrt(3) / (5 * mp.pi)) < mp.mpf("1e-48")
    assert 8 * mp.sqrt(3) / (5 * mp.pi) < 1
    assert (mp.mpf(36) / 35) ** 2 < mp.pi * mp.e / 8
    assert mp.exp(mp.mpf(2) / 9) < 4 / mp.pi
    assert mp.mpf(7) / 8 > mp.e / mp.pi
    assert mp.mpf(9) / 10 > mp.e / mp.pi

    report["table4_werner"] = t4
    report["limits"] = {
        "sqrt_2_over_pi": mp.nstr(mp.sqrt(2 / mp.pi), 30),
        "pi_over_e": mp.nstr(mp.pi / mp.e, 30),
        "sqrt_pi_over_2e": mp.nstr(mp.sqrt(mp.pi / (2 * mp.e)), 30),
        "sqrt_8_over_pi_e": mp.nstr(mp.sqrt(8 / (mp.pi * mp.e)), 30),
        "two_over_e": mp.nstr(2 / mp.e, 30),
        "two_over_pi": mp.nstr(2 / mp.pi, 30),
        "four_over_pi": mp.nstr(4 / mp.pi, 30),
    }

    out_dir = os.path.dirname(os.path.abspath(__file__))
    out_path = os.path.join(out_dir, "hp_check_report.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(report, f, indent=2)

    print(f"QUAD_CHECKS={quad_count} METHOD=tanh-sinh MAX_QUAD_ERR={report['max_quad_err']}")
    print("HP_ALL_PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
