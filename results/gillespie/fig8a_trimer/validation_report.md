# Validation report — multisegment_gillespie.jl
Date: 2025-08-30 (headless validation on ms-a2 / nuc12, julia 1.11.3)
Scope: code audit + statistical validation of existing fig8a_trimer data + small-scale L=2000 fresh run.

## Task 1 — Code audit (multisegment_gillespie.jl, 395 lines)

### 1a. Rate bookkeeping total_rate() vs execute_event!() — PASS
Every branch uses identical rate expressions and identical gating conditions
(evaluated on the same lattice state — total_rate() L272 is called immediately
before execute_event! L281 with no mutation in between):

| event            | total_rate (L129-156)                  | execute_event! (L158-231)        | match |
|------------------|----------------------------------------|----------------------------------|-------|
| binding          | L133: nbind[typ]*ka*m                  | L164: n*ka*m                     | yes   |
| wrap left/right  | L139-144: kp each if open run          | L175-189: kp each                | yes   |
| peel (b>=2)      | L146-148: 2*km                         | L191-203: two consecutive km     | yes   |
| dissociate (b==1)| L149-150: km                           | L205-210: single km              | yes   |
| diffuse l/r      | L152-153: D per open neighbour         | L212-228: D each                 | yes   |

The cumulative-window selection (u = total*rand(), L159) therefore partitions
[0,total) exactly; @error L230 never fires (verified empirically: empty stderr
on the L=2000 run).

### 1b. Conservation / occupancy — PASS
- do_bind! L117: set_block!(pos,pos+a-1,id) occupies exactly a sites; edge state
  l+r=m-1 (L113). pick_bindpos L99-109 only returns positions from the cache of
  verified open runs.
- dissociate! L122: set_block!(p.pos, p.pos+bound_len-1, 0) clears bound_len=a
  sites (only reached when m-l-r==1, L206); swap-remove L123 is safe at i==end.
- wrap left L177-178: adds [pos-a, pos-1], p.pos updated; wrap right L185-186:
  adds [pos+blen, pos+blen+a-1] (blen = OLD bound_len, correct since r just
  decreased). Nothing freed — conservation holds (+a each).
- peel left L194-195: clears [pos,pos+a-1], pos→pos+a; peel right L200-201:
  clears [pos+blen-a, pos+blen-1] (rightmost a). −a each.
- diffuse left L214-216: clears rightmost site pos+blen-1, sets pos-1; diffuse
  right L223-225: clears leftmost pos, sets pos+blen. Net zero; precondition
  target-open checked at selection.
- All new occupancy is preconditioned on is_open_run at selection time and the
  lattice is mutated atomically per event → no double-occupancy/leak possible.
  Empirical support: reduced run coverage max 0.927 < 1, min 0.0.

### 1c. bindpos cache — PASS
- set_block! L92 passes window (s-a+1 .. e). A start-position i has its a-run
  [i,i+a-1] overlapping the changed block [s,e] iff i ≤ e and i ≥ s-a+1 — the
  window covers exactly those positions, no more, no less.
- refresh_bindpos! L63-83 recomputes each bp[ii] against the current lattice and
  adjusts nbind by ±1 only on actual flips; wrap-safe step count L66
  (steps = ((hi-lo)%L + L)%L + 1) handles hi > L (boundary-crossing blocks).
- Initial state (L251-254): bindpos=trues(L), nbind=L for each species — empty
  lattice, every position starts an open run. Correct.
- nbind never goes negative (decrement only when bp flips true→false).

### 1d. Determinism — PASS
- Single Random.seed!(seed) at L301 (start of main()); all randomness flows from
  the one global RNG: rand(1:n) L100, rand(1:L) L102, rand(0:m-1) L113,
  total*rand() L159, -log(rand()) L280. No other seed!()/Xoshiro/Mersenne
  anywhere in the file (grep confirms). Same seed → identical trajectory.
- Empirically verified: two seed=1 reduced runs are byte-identical (md5 equal).

## Task 2 — Statistical validation (existing data)

### 2a. Equilibrium t=100 — PASS
- MC mean = 0.911075, std = 0.0038848, SEM = 0.00079298 (24 seeds)
- ODE (Tsit5) = 0.91097758
- |MC − ODE| = 9.74e-5 ≤ 2*SEM = 0.001586. PASS.

### 2b. Std profile over t∈[0.05,100] — PASS (mild note)
- min = 0.00180 (t=0.05), mean = 0.00313, max = 0.00718 (t≈54)
- All within the plausible band: >>1e-6, <<0.1. Min slightly below the 0.003
  lower bound only because early times have small absolute coverage; not an
  impossibility flag.

### 2c. Aggregate vs seeds — PASS
- 24 seed files present (seed_1..seed_24.csv).
- aggregated t=0.05 theta1 = 0.13843333333333332; mean of the 24 seed files at
  t=0.05 = 0.13843333333333338 (max |seed−agg| = 0.00723, single-seed spread).
  Exact agreement to 1e-16 — aggregation is correct.
- Example seeds: seed_1 t=0.05 → 0.1356, seed_2 → 0.1312.

### 2d. MC curve shape — PARTIAL (expectation mismatch, not a bug)
- First values: t=0 → 0.0; t=0.05 → 0.1384; t=0.10 → 0.2550; t=0.15 → 0.3513;
  t=0.20 → 0.4341; t=0.25 → 0.5021. Last: 0.9102, 0.9106, 0.9108, 0.9111.
- NOT ~0 at t=0.05: coverage is already 0.138 there. This is physically
  expected — initial binding rate nbind*ka*m = 10000·0.5·3 = 15000/s, so by
  t=0.05 the lattice is substantially filled (≈750 bindings × 2 sites).
- Rises to 0.911 at t=100 ✓, but the 24-seed MEAN is not strictly monotone:
  largest dips ≈ −0.00086 (at t≈96.4, 14.8, 99.7 …) and a small overshoot
  (max mean 0.9126 at t≈54.3 > equilibrium 0.9111). All within the std band
  (~0.003–0.007) — statistical fluctuation of the finite 24-seed mean, not a
  code issue. The ODE reference is strictly monotone (max at t=100).

## Task 3 — Small-scale fresh run (L=2000, D=10, seed=1, t∈[0,20], dt=0.05)

### 3a. Completion — PASS
- No "@error event selection failed": stderr file is 0 bytes, COMPLETED_OK, exit 0.
- Wall time ≈ 2.2 s (3.5 s user, incl. compile) — far below the 90 s budget.

### 3b. Coverage invariants — PASS for [0,1]; strict monotonicity FAILS (expected)
- INRANGE: all 401 recorded points in [0,1] ✓ (min 0.0, max 0.927).
- Non-decreasing to 1e-12: FALSE — 150/400 intervals have dips of −0.001 to
  −0.007 (e.g. t=2.85: 0.905→0.900). This is expected: fig8a_trimer is NOT a
  binding-only phase — peeling (km=0.1) and dissociation run from t=0, so a
  single trajectory fluctuates around the rising mean. The dips are ~1–7
  particles (2–14 sites), consistent with equilibrium fluctuations
  (single-L=2000-run std ≈ 0.0075). Not a leak/double-occupancy symptom.

### 3c. Coverage at t=20 vs full-size — MARGINAL (report both, explain)
- Reduced L=2000 (seed 1): theta1@20 = 0.919
- Full-size 24-seed mean @20 = 0.9121, std = 0.003349, SEM = 0.000684
- |diff| = 0.0069 vs stated tolerance 2*SEM+0.005 = 0.00637 → exceeds by 0.0005.
- Interpretation: the stated tolerance only budgets the full-size SEM; a single
  L=2000 trajectory has variance ≈ 5× the L=10000 single-seed variance
  (std ≈ 0.0033·sqrt(5) ≈ 0.0075), so 0.0069 is ~0.9σ of the reduced-run noise —
  statistically consistent, no bias indicated. Flagged as a soft deviation.

### 3d. Reproducibility — PASS
- Two identical seed=1 runs → outputs byte-identical: diff exit 0,
  md5 21c998706c1b33cc1b975a057238706b for both files, 401 rows each.

## Anomalies / notes
1. "Coverage ~0 at t=0.05" expectation (2d) does not hold: 0.138 at t=0.05,
   consistent with the fast-binding regime (ka·m·L = 15000/s at t=0).
2. The 24-seed mean is not strictly monotone (dips ≤ 0.00086, overshoot 0.9126
   @54.3 vs 0.9111 @100) — statistical, within 1σ of the std band.
3. L=2000 single run has frequent small dips (≤ −0.007) — expected because
   peeling/dissociation are active from t=0 (not a binding-only phase).
4. 3c deviation 0.0069 vs 0.00637 tolerance — within single-run L=2000 noise.

## Overall: PASS (all audit sub-items + equilibrium stats + reproducibility);
monotonicity expectations in 2d/3b hold only approximately (fluctuation),
which is physical, not a code defect.
