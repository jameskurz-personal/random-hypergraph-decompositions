"""Verify all absorber-density bounds, global packing exponent tables,
hypergraph suspension inequalities, and sparse-reserve scaling conditions.
Deterministic, standard-library only, single thread.
"""
from fractions import Fraction
from math import comb, isqrt


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    for d in range(2, isqrt(n) + 1):
        if n % d == 0:
            return False
    return True


def next_prime(n: int) -> int:
    p = max(2, n)
    while not is_prime(p):
        p += 1
    return p


def d_plus_hyper(r: int, q: int, P: int) -> Fraction:
    """Original polynomial suspension bound D_+ for K_q^(r) with k = q - 1 and prime P >= k."""
    k = q - 1
    assert P >= k and r >= 3 and q > r
    term1 = Fraction(comb(k, r - 1), 1)
    term2 = (
        Fraction(2, r) * (P ** (r - 2)) * comb(k - 1, r - 1)
        + 2 * k * (P ** (r - 3)) * comb(k - 2, r - 2)
        + 2 * (P ** (r - 2)) * comb(k - 1, r - 2)
    )
    return max(term1, term2)


def d_sus_hyper(r: int, q: int, P: int) -> Fraction:
    """Exact rooted density D_sus of the prime-power polynomial suspension booster."""
    k = q - 1
    assert r >= 3 and k >= max(4, r) and P >= k
    C = comb(q, r)
    return Fraction((2 * (P ** (r - 1)) - 1) * C, k * P - k + 1)


def d_lower_triple(k: int) -> Fraction:
    """Blockwise lower bound (9.1) for K_{k+1}^(3), k >= 4."""
    assert k >= 4
    C = comb(k + 1, 3)
    denom = Fraction(k, 2 * k - 2) + Fraction(1, (k - 1) ** 2)
    return C / denom


def verify_headline_table() -> None:
    # 1. Cycles C_l (l >= 3): D = l / (l - 2), ordinary r-density = (l - 1)/(l - 2) <= D
    for ell in range(3, 25):
        D = Fraction(ell, ell - 2)
        m2 = Fraction(ell - 1, ell - 2)
        assert m2 < D
        # Link path and (b+1)-cycle densities b/(b-1) <= D
        assert Fraction(ell, ell - 1) <= D

    # 2. Complete bipartite K_{2,t} (t >= 2): D = 2, ordinary 2-density = (2t-1)/t < 2
    for t in range(2, 25):
        b = 2 * t
        D = Fraction(2, 1)
        m2 = Fraction(2 * t - 1, t)
        assert m2 < D
        assert Fraction(b, b - 1) <= D

    # 3. Hypergraph simplices K_{r+1}^(r) (r >= 3): D = 2^r - 1
    for r in range(3, 12):
        D = Fraction(2**r - 1, 1)
        fake_edge_dens = Fraction(comb(r + 1, r) - 1, 1)
        assert fake_edge_dens == r <= D
        assert D >= r  # ensures sn >> n^{1-1/r} log n for Delcourt-Postle Thm 1.7
    assert Fraction(1, 2**3 - 1) == Fraction(1, 7)

    # 4. K_5^(3): tightened interval [66/5, 230/13] (improving [90/7, 310/13])
    lb_k53_gen = d_lower_triple(4)
    lb_k53_tight = Fraction(10, 1) / (Fraction(4, 6) + Fraction(1, 11))
    ub_k53_f4 = d_sus_hyper(3, 5, 4)
    ub_k53_coset = Fraction(230, 13)
    ub_k53_f5 = d_sus_hyper(3, 5, 5)
    ub_k53_dplus = d_plus_hyper(3, 5, 5)
    assert lb_k53_gen == Fraction(90, 7)
    assert lb_k53_tight == Fraction(66, 5)
    assert lb_k53_gen < lb_k53_tight < ub_k53_coset < ub_k53_f4 < ub_k53_f5 < ub_k53_dplus
    # Charge comparisons in Theorem 6 / K_5^(3) lower bound proof
    max_charge = Fraction(4, 6) + Fraction(1, 11)
    assert max_charge == Fraction(25, 33)
    assert Fraction(5, 9) < max_charge
    assert Fraction(4, 6) < max_charge
    assert Fraction(3, 6) + Fraction(1, 7) + Fraction(1, 9) < max_charge
    assert Fraction(3, 6) < max_charge  # strictness charge on a negative block with >= 2 roots
    assert Fraction(1, ub_k53_coset) == Fraction(13, 230)
    # Fake edge density for K_5^(3): (C(5,3)-1)/(5-3) = 9/2 <= 230/13
    assert Fraction(comb(5, 3) - 1, 5 - 3) == Fraction(9, 2) <= ub_k53_coset

    # 4b. Loose r-cycles C_b^(r), r >= 3, b >= 3: D = b / (b(r-1) - 2)
    for r in range(3, 7):
        for b in range(3, 11):
            D = Fraction(b, b * (r - 1) - 2)
            m_ord = Fraction(b - 1, b * (r - 1) - r)
            assert m_ord <= D
            assert D >= Fraction(1, r)
            # Exponent -1/D = -(r-1) + 2/b is strictly below the codegree scale -1
            assert -Fraction(1, D) == -(r - 1) + Fraction(2, b) < -1

    # 5. Asymptotic scaling 1/D_sus ~ (r!/2) q^{3-2r} for fixed r, growing q
    for r in (3, 4, 5):
        q = 2000
        P = next_prime(q - 1)
        D = d_sus_hyper(r, q, P)
        fact_r = 1
        for i in range(2, r + 1):
            fact_r *= i
        ratio = float((Fraction(1, D)) / (Fraction(fact_r, 2) * Fraction(1, q ** (2 * r - 3))))
        assert 0.98 < ratio < 1.02, f"Unexpected asymptotic ratio {ratio} at r={r}, q={q}"
        # Fake-edge density (C(q,r)-1)/(q-r) <= D
        assert Fraction(comb(q, r) - 1, q - r) <= D

    print(
        f"[PASS] Headline exponent table: K_4^(3) -> 1/7, "
        f"K_5^(3) in [{lb_k53_tight}, {ub_k53_coset}] (exp 13/230), "
        f"loose C_b^(r) -> (r-1)-2/b, C_l -> (l-2)/l, K_{{2,t}} -> 1/2"
    )


def verify_suspension_and_triple_bounds() -> None:
    """Verify exact rational inequalities for E(s, j) and blockwise triple charge (9.1)."""
    checks = 0
    for r in range(3, 12):
        for k in range(max(r, 4), 31):
            for P in (k, k + 1, 2 * k):
                C = comb(k + 1, r)
                D = Fraction((2 * (P ** (r - 1)) - 1) * C, k * P - k + 1)

                def E(s: int, j: int) -> Fraction:
                    return (
                        (Fraction(2 * (k - r + 1), r) + j)
                        * comb(k, r - 1)
                        * (Fraction(s, k) ** (r - 1))
                    )

                # Auxiliary dominance estimates used in Section 9.3
                assert D / C >= Fraction(2 * (P ** (r - 2)), k) >= 2
                assert E(k * P, 2) - E(k * P, 1) == comb(k, r - 1) * (P ** (r - 1)) >= D

                # Rooted test endpoints (convexity in s covers intermediate values)
                for j in (1, 2):
                    for s in (k + 2 - j, k * P):
                        assert E(s, j) <= C + D * (s + j - k - 1)
                # Ordinary test endpoints on the full shadow
                for j in (0, 1, 2):
                    for s in (r + 1 - j, k * P):
                        assert E(s, j) <= 1 + D * (s + j - r)
                # Fake-edge density (C-1)/(k+1-r) <= D
                assert Fraction(C - 1, k + 1 - r) <= D

                # Triple blockwise lower bound (9.1) and all overlap cases 2 <= h <= k-2
                if r == 3:
                    charge = Fraction(k, 2 * k - 2) + Fraction(1, (k - 1) ** 2)
                    # Check every overlap case h in {2, ..., k-2}
                    for h in range(2, k - 1):
                        if h == 2:
                            Bx = (k - 1) ** 2
                        elif h == 3:
                            if k == 5:
                                Bx = 9  # proved >= 9 (sharp 10)
                            else:
                                Bx = 1 + k * (((k - 1) + 1) // 2 - 1)
                        else:
                            Bx = 2 * k - 2 + (h - 3) * (k - 1 - h)
                        assert Fraction(k + 1, Bx) <= charge
                    lb = Fraction(C, 1) / charge
                    assert Fraction(k * (k - 1) ** 2, 3) < lb <= D
                checks += 1

    print(f"[PASS] Suspension E(s,j) & triple blockwise bounds verified across {checks} parameter triples")


def verify_sparse_reserve_exponents() -> None:
    """Check exponent thresholds for the Theta(log n / log log n) sparse-reserve law."""
    # Graph cliques K_q (q >= 3): Cq > 3, alpha/q < Cq - 3, a < c / (q^2 (2 + C))
    for q in range(3, 15):
        c = q * (q - 1) // 2
        C = Fraction(3, q) + Fraction(1, 10)
        assert C * q > 3
        alpha = Fraction(q, 2) * (C * q - 3)
        assert Fraction(0) < alpha / q < C * q - 3
        # Upper second-moment log-exponent: 3 - (Cq - alpha/q) < 0
        assert 3 - (C * q - alpha / q) < 0
        # Lower first-moment n-exponent: -c/q + a*q*(2+C) < 0
        a = Fraction(c, 2 * q * q * (2 + C))
        assert -Fraction(c, q) + a * q * (2 + C) < 0

    # Cycles C_l (l >= 4): D = l/(l-2), condition C * l/(l-2) > 3
    for ell in range(4, 20):
        D = Fraction(ell, ell - 2)
        C = Fraction(3, 1) / D + Fraction(1, 10)
        assert C * D > 3
        alpha = (D / 2) * (C * D - 3)
        assert Fraction(0) < alpha / D < C * D - 3
        assert 3 - (C * D - alpha / D) < 0

    print("[PASS] Sparse-reserve scaling exponents (K_q for q=3..14 and C_l for l=4..19)")


if __name__ == "__main__":
    verify_headline_table()
    verify_suspension_and_triple_bounds()
    verify_sparse_reserve_exponents()
    print("ALL EXPONENT AND TABLE CHECKS PASSED")
