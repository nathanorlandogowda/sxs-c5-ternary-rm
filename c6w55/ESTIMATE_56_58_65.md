# Estimated laptop time for the same exact computation at weights 56, 58, 65 (2026-12-07). Nothing launched.

## Basis: measured times for w = 55
- C: L1 229 s, L2 533 s, L3 + L4 139 s.
- Python second checks: L1 ~10 min, L3 ~1 min, L2 1.7 h. The L2 GL(4,3) sweep dominates: about 2 min of CPU per L1 rep, 309 reps.

## How the work grows
- The R3 slice bound sets the largest slice weight. With |G| ≤ w−1, it is about 22–23 for w = 56, about 23–24 for w = 58 and about 25 for w = 65.
- The number of L1 reps grows about 2.5× per extra unit of slice weight (74 reps at weight 21, 180 at weight 22).
- The L2 sweep time is proportional to that rep count.
- L3/L4 grow with the pair budget, but stayed in minutes at w = 55.

## Estimates
| w | L1 reps swept (est.) | C pipeline | Python second check | total |
|---|---|---|---|---|
| 56 | ~750 | ~0.5 h | ~5 h | **~6 h** |
| 58 | ~1,900 | ~1–1.5 h | ~11 h | **~13 h** |
| 65 | ~4,700+ | ~3 h | ~26 h+ | **~1.5–3 days** |
| all three | | | | **~2–4 days** |

## Caveats
- Each weight first needs its own versions of R1–R3: a single-pair direction, a small pair bound, and the slice bound. These are a theory step, not just compute.
  - For w = 65 the pair bound may be much weaker. That would enlarge L2/L3 beyond these numbers, perhaps by 10× or more.
  - If a reduction fails for some weight, that weight's estimate does not apply.
- The Python L2 sweep is about 80% of the time. A faster independent second check, such as a second C implementation, would cut the totals roughly in half.
- These are order-of-magnitude estimates, uncertain by about ×2 to ×3.
