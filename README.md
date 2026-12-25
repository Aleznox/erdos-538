# Erdős #538 — exact values of M_5(N) for all N ≤ 200000

Let M_r(N) be the largest reciprocal sum ∑_{a∈A} 1/a over A ⊆ {1,…,N}
such that every integer m has at most r representations m = p·a with p
prime and a ∈ A (Erdős problem #538).

## Claim

**M_5(N) is determined exactly for every N ≤ 200000**: M_5(N) = H_N for
N ≤ 15014, and for 15015 ≤ N ≤ 200000, M_5(N) = H_N − c(N) where c(N) is
the exact rational cost of the removed set tabulated in
`table_r5_200k.json` (365 intervals on which the optimal removed set is
constant). At N = 200000 the optimal removed set has 313 elements and
H_N − M_5(N) = 0.003560784548…; at N = 100000, 88 elements and
0.001832510143….

Context located on 25 Dec 2026: exact tables exist for r = 2 (N ≤ 500),
r = 3 (N ≤ 3000) and r = 4 (N ≤ 10000) in submission tqvefx (VERIFIED
24 Dec 2026), extending 19r9ip (r = 2, 3, N ≤ 200). No exact r = 5 values
were located on 25 Dec 2026 (web search; a search miss is not proof of
novelty — re-check before submitting, the r ≤ 4 authors are active).
The first N with M_5(N) < H_N is 15015 = 2·3·5·7·11·13/2, matching the
threshold pattern p₁⋯p_{r+1}/2 noted in tqvefx (15, 105, 1155 for
r = 2, 3, 4).

## Method

M_r(N) = H_N − (cheapest removed set R), where R must meet, for every m,
the constraint that at least |{p | m prime : m/p ≤ N}| − r elements of
{m/p : p | m prime, m/p ≤ N} are removed: the representations of m are
exactly those pairs (p, m/p). Constraint enumeration is complete via
prime (r+1)-tuples: a constraint m has r+1 prime divisors p_i with
m/p_i ≤ N, and writing m = t·∏p_i, the largest value t·∏p_i/p₁ ≤ N, so
enumerating tuples and t recovers m. (Enumerating only m ≤ 2N is WRONG:
m = 255255 is a constraint already at N = 100000. The r = 2 control in
the verifier catches that bug — it changes H_500 − M_2(500) in the third
decimal.)

Each interval's removed set is checked admissible and critical (every
element's return violates a constraint) in exact rational arithmetic,
and optimal by a zero-gap MILP solve (HiGHS) at the interval start;
constraints only grow with N, so admissibility at the interval end plus
optimality at the start gives optimality throughout. Optimality thus
rests on floating-point MILP, as in tqvefx; admissibility, costs and
criticality are exact. Independent cross-check: CP-SAT with scaled
integer weights round(10¹⁵/a) proves the same optimal exact cost at
N = 100000 and N = 200000 (OPTIMAL, bound = objective).

Scope: finite exact table for r = 5 only; the asymptotic constant for
#538 is untouched. Uniqueness of optimal removed sets is not claimed.

## Verification

```
pip install numpy scipy
python3 verify_erdos538.py
```

About 12 seconds. Controls: r = 2, N = 500 reproduces the published
H_500 − M_2(500) = 0.962193508495… from tqvefx; r = 5 threshold at
N = 15015; then all 365 intervals rechecked as above.

## Disclosure

Search, proof encoding and text were produced with AI assistance
(Muse Spark, Meta), authorised by Aleznox, who did not personally
check the mathematics. No peer review. MIT licence.
