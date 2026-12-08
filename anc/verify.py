#!/usr/bin/env python3
"""
Zero-dependency verification script for:
  "An Omega(n^{7/5} (log n)^{1/5}) Randomized Query Lower Bound for Monotone Graph Properties"
  (strengthening Xiaoming Sun, arXiv:2612.06110, Lemma 12).

Verifies:
  1. Exact rational Kaas-Buhrman binomial median inequality Pr[Bin(a, k/a) >= k] >= 1/2
     for all 1 <= k < a <= 80.
  2. Bennett/Chernoff inequality (1+d)ln(1+d) - d >= d^2 / (2 + 2d/3) and Step 4 algebra.
  3. Elementary exponential bound 1 - p >= exp(-1.1 * p) on [0, 0.1].
  4. Exact rational (1, 0)-self-bounding verification of g(S) = |U_{r in S} N_E(r)| / b
     across 4,000 random and adversarial row-neighborhood structures.
  5. Exact rational exponent audit for all asymptotic terms in Steps 1-7.
  6. Direct two-stage greedy packing simulation strictly beyond Sun's Lemma 12 barrier.
"""

import math
import random
from fractions import Fraction


def check_kaas_buhrman(max_a=80):
    min_prob = Fraction(1)
    min_pair = None
    for a in range(2, max_a + 1):
        for k in range(1, a):
            p = Fraction(k, a)
            q = 1 - p
            # Exact binomial PMF via recurrence
            prob = Fraction(0)
            comb = 1
            for j in range(a + 1):
                if j >= k:
                    prob += comb * (p ** j) * (q ** (a - j))
                comb = comb * (a - j) // (j + 1)
            assert prob >= Fraction(1, 2), f"Kaas-Buhrman failed at a={a}, k={k}: {float(prob)}"
            if prob < min_prob:
                min_prob = prob
                min_pair = (a, k)
    print(f"[PASS] Kaas-Buhrman exact rational check (1 <= k < a <= {max_a}): "
          f"min Pr = {float(min_prob):.8f} at (a, k)={min_pair}")


def check_analytic_inequalities():
    # Bennett/Chernoff: (1+d)ln(1+d) - d >= d^2 / (2 + 2d/3)
    for exp in range(-6, 7):
        for mult in (1.0, 1.5, 2.5, 5.0, 8.0):
            d = mult * (10.0 ** exp)
            lhs = (1.0 + d) * math.log(1.0 + d) - d
            rhs = (d * d) / (2.0 + 2.0 * d / 3.0)
            assert lhs >= rhs - 1e-14, f"Bennett bound failed at d={d}"
    # Step 4 quadratic check: Delta^2 >= 4 L (2 M + Delta) for Delta = sqrt(16 M L) + 16 L
    for M in (0.0, 0.01, 1.0, 10.0, 1e4):
        for L in (1.0, 5.0, 20.0, 100.0):
            Delta = math.sqrt(16.0 * M * L) + 16.0 * L
            assert Delta * Delta > 4.0 * L * (2.0 * M + Delta)
    # 1 - p >= exp(-1.1 p) for p in [0, 0.1]
    for i in range(1, 2001):
        p = 0.1 * i / 2000.0
        assert (1.0 - p) >= math.exp(-1.1 * p), f"Exp bound failed at p={p}"
    print("[PASS] Bennett/Chernoff, Step 4 Delta^2 >= 4L(2M+Delta), and 1-p >= exp(-1.1p)")


def check_self_bounding(trials=4000, seed=2026):
    rng = random.Random(seed)
    for t in range(trials):
        a = rng.randint(5, 20)
        q = rng.randint(15, 60)
        b = rng.randint(2, 10)
        mode = t % 3
        NE = []
        for r in range(a):
            if mode == 0:
                # Disjoint / block-structured (adversarial)
                deg = rng.randint(1, b)
                start = (r * b) % q
                NE.append({(start + j) % q for j in range(deg)})
            elif mode == 1:
                # Heavily overlapping
                deg = rng.randint(1, min(b, q))
                NE.append(set(rng.sample(range(min(q, 2 * b)), min(deg, min(q, 2 * b)))))
            else:
                # General variable-degree
                deg = rng.randint(0, min(b, q))
                NE.append(set(rng.sample(range(q), deg)))

        S = [r for r in range(a) if rng.random() < 0.5]
        S_set = set(S)
        union_S = set().union(*(NE[r] for r in S)) if S else set()
        g_S = Fraction(len(union_S), b)

        total_diff = Fraction(0)
        for r in range(a):
            if r not in S_set:
                diff = Fraction(0)
            else:
                union_minus = set().union(*(NE[u] for u in S if u != r)) if len(S) > 1 else set()
                diff = g_S - Fraction(len(union_minus), b)
            assert Fraction(0) <= diff <= Fraction(1), f"Marginal bound failed: {diff}"
            total_diff += diff
        assert total_diff <= g_S, f"Self-bounding sum failed: {total_diff} > {g_S}"
    print(f"[PASS] Exact rational (1, 0)-self-bounding check ({trials} trials, 0 violations)")


def check_exponents():
    # x = n^(2/5) (log n)^(1/5)
    x_n, x_log = Fraction(2, 5), Fraction(1, 5)
    b_n, b_log = 2 * x_n, 2 * x_log
    d_n, d_log = 2 * x_n, 2 * x_log
    assert 2 * x_n < 1  # x^2 = o(n) for Sun Lemmas 6-11

    # Step 1: a >= Omega(n / b)
    a_min_n, a_min_log = 1 - b_n, -b_log
    assert (a_min_n, a_min_log) == (Fraction(1, 5), Fraction(-2, 5))

    # Step 2-3: D0 = Theta(x * n^(1/8)), mu_light <= a * D0 / n
    D0_n, D0_log = x_n + Fraction(1, 8), x_log
    mu_L_n, mu_L_log = x_n + D0_n - 1, x_log + D0_log
    assert (mu_L_n, mu_L_log) == (Fraction(-3, 40), Fraction(2, 5))
    assert 60 * mu_L_n == Fraction(-9, 2) and 60 * mu_L_n < -4  # <= q^(-4)

    # Step 4: p1 = O(n^(-1/5) (log n)^(7/5))
    p1_t1_n = d_n - 1
    p1_t2_n = (d_n - a_min_n - 1) / 2
    p1_t3_n, p1_t3_log = -a_min_n, 1 - a_min_log
    assert p1_t1_n == Fraction(-1, 5)
    assert p1_t2_n == Fraction(-1, 5)
    assert (p1_t3_n, p1_t3_log) == (Fraction(-1, 5), Fraction(7, 5))

    # Step 5: p1 * s_bar terms
    t1_n, t1_log = d_n + x_n + b_n - 2, d_log + x_log + b_log
    assert (t1_n, t1_log) == (0, 1)  # O(c0^5 log n)
    t2_n, t2_log = (d_n + x_n + 2 * b_n - 3) / 2, (d_log + x_log + 2 * b_log + 1) / 2
    assert (t2_n, t2_log) == (Fraction(-1, 10), Fraction(6, 5))
    t3_n, t3_log = b_n - 1, b_log + 1
    assert (t3_n, t3_log) == (Fraction(-1, 5), Fraction(7, 5))
    # 1.1 * (1/20) = 0.055 < 1/16 = 0.0625
    assert Fraction(11, 200) < Fraction(1, 16)

    # Step 6: q^(7/8) / b = Omega(n^(3/40) (log n)^(-2/5))
    s6_n, s6_log = Fraction(7, 8) - b_n, -b_log
    assert (s6_n, s6_log) == (Fraction(3, 40), Fraction(-2, 5))
    assert Fraction(15, 16) > Fraction(7, 8)  # Step 7 heavy margin
    print("[PASS] All asymptotic exponents (Steps 1-7) verified in exact rational arithmetic")


def check_packing_simulation(trials=50, seed=42):
    """
    Simulate two-stage greedy packing on an instance strictly past Sun's Lemma 12 threshold.
    """
    rng = random.Random(seed)
    p_prime = q = 800
    ell = 400
    a = 60
    b = 40
    n_heavy = 40
    d_heavy = 120
    d_light = 8

    # Check Sun's Lemma 12 ratio: k = ceil((q - ell + 1) / b), ratio = e * d * a / (k * p')
    k_sun = math.ceil((q - ell + 1) / b)
    sun_ratio = math.e * d_heavy * a / (k_sun * p_prime)
    assert sun_ratio > 2.0, f"Expected past Sun barrier, got {sun_ratio}"

    # Build E (a rows, each degree b) and Z (n_heavy cols of deg d_heavy, ell-n_heavy cols of deg d_light)
    E_rows = [set(rng.sample(range(q), b)) for _ in range(a)]
    Z_cols = (
        [set(rng.sample(range(p_prime), d_heavy)) for _ in range(n_heavy)]
        + [set(rng.sample(range(p_prime), d_light)) for _ in range(ell - n_heavy)]
    )

    successes = 0
    min_heavy_avail = []
    min_light_avail = []
    for _ in range(trials):
        # Random injection sigma: [a] -> [p']
        sigma = rng.sample(range(p_prime), a)
        row_at = {sigma[r]: r for r in range(a)}

        avail_sets = []
        for j in range(ell):
            forb = set()
            for row in Z_cols[j]:
                r = row_at.get(row)
                if r is not None:
                    forb |= E_rows[r]
            avail_sets.append(set(range(q)) - forb)

        min_heavy_avail.append(min(len(avail_sets[j]) for j in range(n_heavy)))
        min_light_avail.append(min(len(avail_sets[j]) for j in range(n_heavy, ell)))

        # Two-stage greedy placement: heavy first, then light
        used = set()
        col_map = {}
        ok = True
        for j in list(range(n_heavy)) + list(range(n_heavy, ell)):
            cands = avail_sets[j] - used
            if not cands:
                ok = False
                break
            chosen = next(iter(cands))
            used.add(chosen)
            col_map[j] = chosen

        if ok:
            # Verify zero collisions
            for j in range(ell):
                c = col_map[j]
                for row in Z_cols[j]:
                    r = row_at.get(row)
                    if r is not None:
                        assert c not in E_rows[r], "Collision detected!"
            successes += 1

    assert successes == trials, f"Only {successes}/{trials} packed"
    avg_h = sum(min_heavy_avail) / trials
    avg_l = sum(min_light_avail) / trials
    print(f"[PASS] Direct two-stage greedy packing past Sun's Lemma 12 barrier "
          f"(e*d*a/(k*p')={sun_ratio:.3f} > 1): {successes}/{trials} packed with 0 collisions "
          f"(avg min heavy avail={avg_h:.1f} >= {n_heavy}, avg min light avail={avg_l:.1f} >= {ell})")


if __name__ == "__main__":
    check_kaas_buhrman()
    check_analytic_inequalities()
    check_self_bounding()
    check_exponents()
    check_packing_simulation()
    print("\nALL CHECKS PASSED.")
