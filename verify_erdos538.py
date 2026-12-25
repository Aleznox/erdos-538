#!/usr/bin/env python3
"""Verify exact values of M_5(N) for Erdős problem #538, all N <= 200000.

M_r(N) = max sum_{a in A} 1/a over A subset of {1..N} such that every m
has at most r representations m = p*a with p prime, a in A.

Equivalently M_r(N) = H_N - (cheapest removed set R), where R hits every
constraint: for each m, at least |{p prime divisor of m : m/p <= N}| - r
elements of {m/p : p | m prime, m/p <= N} must be removed (when positive).
Indeed the representations of m are exactly the pairs (p, m/p) with p a
prime divisor of m and m/p in A.

Constraint enumeration is complete: if m is a constraint, it has at least
r+1 prime divisors p_i with m/p_i <= N; writing P = prod p_i and
m = t*P, the largest value t*P/p_1 (p_1 smallest) is <= N, so the tuple
(p_i) and t are enumerated below and m is recovered. (Note m can exceed
2N, e.g. m = 255255 at N = 100000; enumerating only m <= 2N would miss
constraints. The r = 2 control below catches exactly that bug.)

Optimality of each removed set is certified by a MILP solve (HiGHS via
scipy.optimize.milp, zero MIP gap) at the start of each table interval;
monotonicity (constraints only grow with N, and the same removed set is
checked admissible at the interval end) extends optimality to the whole
interval. Costs and admissibility are checked in exact rational
arithmetic. This rests on floating-point MILP optimality, as does the
earlier VERIFIED r <= 4 table (tqvefx); the exact-arithmetic parts
(admissibility, costs, criticality) do not.

Controls:
  * r = 2, N = 500: cheapest removed cost must equal 0.962193508494931...,
    the value H_500 - M_2(500) published in tqvefx (VERIFIED 24 Dec 2026).
  * r = 5 threshold: no constraint for N = 15014, exactly one for
    N = 15015 (m = 30030), cheapest removal {15015}.
  * Every removed element in every interval is critical: putting it back
    violates some constraint at the interval start (sensitivity control).
"""
import json
import os
import sys
import time
from fractions import Fraction

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import lil_matrix

R = 5
N_MAX = 200000


def primes_upto(n):
    sieve = bytearray(b"\x01") * (n + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(n ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * len(sieve[i * i :: i])
    return [i for i in range(n + 1) if sieve[i]]


def constraints(N, r):
    """All (m, [m/p for p | m prime, m/p <= N]) with len > r."""
    primes = primes_upto(N)
    ms = set()

    def rec(start, chosen, prod):
        if len(chosen) == r + 1:
            tmax = (N * chosen[0]) // prod
            for t in range(1, tmax + 1):
                ms.add(t * prod)
            return
        for i in range(start, len(primes)):
            p = primes[i]
            newprod = prod * p
            if chosen:
                rem = r + 1 - len(chosen) - 1
                lb = newprod // chosen[0]
                for j in range(rem):
                    lb *= primes[i + 1 + j]
                    if lb > N:
                        break
                if lb > N:
                    break
            else:
                lb = 1
                for j in range(r):
                    lb *= primes[i + 1 + j]
                if lb > N:
                    break
            chosen.append(p)
            rec(i + 1, chosen, newprod)
            chosen.pop()

    rec(0, [], 1)
    if not ms:
        return []
    maxm = max(ms)
    spf = np.zeros(maxm + 1, dtype=np.int32)
    for p in primes_upto(maxm):
        idx = np.arange(p, maxm + 1, p)
        mask = spf[idx] == 0
        spf[idx[mask]] = p
    cons = []
    for m in sorted(ms):
        x, ps = m, []
        while x > 1:
            q = int(spf[x])
            ps.append(q)
            while x % q == 0:
                x //= q
        aa = sorted(m // q for q in ps if m // q <= N)
        if len(aa) > r:
            cons.append((m, aa))
    return cons


def milp_optimum(cons, r):
    """Cheapest removed set hitting all constraints; returns (cost, removed)."""
    vars_ = sorted({a for _, aa in cons for a in aa})
    if not vars_:
        return 0.0, []
    idx = {a: i for i, a in enumerate(vars_)}
    A = lil_matrix((len(cons), len(vars_)))
    lb = np.empty(len(cons))
    for i, (_, aa) in enumerate(cons):
        for a in aa:
            A[i, idx[a]] = 1
        lb[i] = len(aa) - r
    res = milp(
        np.array([1.0 / a for a in vars_]),
        integrality=np.ones(len(vars_)),
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(A.tocsr(), lb, np.inf),
        options={"time_limit": 300, "mip_rel_gap": 0},
    )
    assert res.status == 0 and res.mip_gap == 0.0, (res.status, res.mip_gap)
    removed = [vars_[i] for i in range(len(vars_)) if res.x[i] > 0.5]
    return res.fun, removed


def cons_at(cons_max, N, r):
    """Constraints at N derived from those at N_MAX (aa only shrinks)."""
    out = []
    for m, aa in cons_max:
        sub = [a for a in aa if a <= N]
        if len(sub) > r:
            out.append((m, sub))
    return out


def check_admissible_critical(cons, removed, r):
    rem = set(removed)
    for m, aa in cons:
        hits = [a for a in aa if a in rem]
        assert len(hits) >= len(aa) - r, ("inadmissible", m, aa)
    # criticality: each removed element is the unique hitter of some
    # tight constraint (hits == len(aa)-r and it is among them)
    critical = set()
    for m, aa in cons:
        hits = [a for a in aa if a in rem]
        if len(hits) == len(aa) - r:
            critical.update(hits)
    assert critical == rem, ("non-critical removed", rem - critical)


def main():
    t0 = time.time()
    # --- controls ---
    cost2, _ = milp_optimum(constraints(500, 2), 2)
    assert abs(cost2 - 0.962193508494931) < 1e-9, cost2
    print(f"control r=2 N=500 cost {cost2:.12f} == published tqvefx value")
    assert constraints(15014, R) == []
    c15 = constraints(15015, R)
    assert c15 == [(30030, [2310, 2730, 4290, 6006, 10010, 15015])], c15
    print("control r=5 threshold: M_5(N)=H_N for N<=15014, first constraint at 15015")

    # --- table ---
    here = os.path.dirname(os.path.abspath(__file__))
    table = json.load(open(os.path.join(here, "table_r5_200k.json")))
    assert table["r"] == R and table["n_max"] == N_MAX
    intervals = table["intervals"]
    assert intervals[0]["n_start"] == 15015 and intervals[-1]["n_end"] == N_MAX
    for prev, cur in zip(intervals, intervals[1:]):
        assert cur["n_start"] == prev["n_end"] + 1, "gap in table"

    cons_max = constraints(N_MAX, R)
    print(f"{len(cons_max)} constraints at N={N_MAX}; {len(intervals)} intervals")
    for k, row in enumerate(intervals):
        removed = row["removed"]
        exact_cost = sum(Fraction(1, a) for a in removed)
        assert exact_cost == Fraction(row["cost_num"], row["cost_den"])
        assert max(removed) <= row["n_start"]
        cons_start = cons_at(cons_max, row["n_start"], R)
        check_admissible_critical(cons_start, removed, R)
        # admissible at interval end => admissible throughout (constraints
        # only grow); optimality at start + monotonicity => optimal throughout
        cons_end = cons_at(cons_max, row["n_end"], R)
        rem = set(removed)
        for m, aa in cons_end:
            assert sum(1 for a in aa if a in rem) >= len(aa) - R, (m, aa)
        opt_cost, _ = milp_optimum(cons_start, R)
        assert abs(opt_cost - float(exact_cost)) < 1e-12, (
            row["n_start"], opt_cost, float(exact_cost))
        if k % 50 == 0:
            print(f"  interval {k}/{len(intervals)} N>={row['n_start']} "
                  f"removed={len(removed)} cost={float(exact_cost):.12f} "
                  f"({time.time()-t0:.0f}s)")
    last = intervals[-1]
    print(f"M_5(N) = H_N for N <= 15014; table of {len(intervals)} intervals "
          f"covers 15015..{N_MAX}; at N={N_MAX}: removed {len(last['removed'])} "
          f"elements, H_N - M_5(N) = {last['cost_float']:.12f}")
    print(f"PASS in {time.time()-t0:.0f}s")


if __name__ == "__main__":
    main()
