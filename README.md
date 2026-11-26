# High-Girth `(d, 3)`-Biregular Frankl Theorem & Elementary Linear-Hypergraph Fibre-Counting Tail

Self-contained, zero-dependency, exact-rational machine verification for two union-closed hypergraph results (see [`PAPER.md`](PAPER.md) for complete proofs):

1. **Theorem 5A (All $d \ge 3$, $k = 3$):** Every ground point in a finite $(d, 3)$-biregular hypergraph of incidence girth $g \ge 38$ (and $g \ge 22$ for all $d \ge 12$) belongs to strictly more than $50\%$ of all distinct unions.
   - **Part I ($3 \le d \le 25$):** Exact arbitrary-precision integer outer-cone certificates (`certificates/theorem5a_part1_d3_to_25.json`), verified read-only bit-for-bit by `src/verify_cones.py`.
   - **Part II ($d \ge 26 \to \infty$):** 8-step closed-form elementary proof checked in exact `Fraction` arithmetic by `src/verify_theorem5a_part2.py` (exact final excess coefficient $3021/445 > 6.7887$).
2. **Theorem 5B (Elementary Fibre-Counting Tail at girth $g \ge 6$, zero LLL):** Proves $\Pr[x \notin U] \le \bigl(1 + d\max\{0, 1 - k(d-1)q^{k-1}\}\bigr)^{-1}$ with $q = 1 - 2^{-(d-1)}$, certifying every point strictly above $50\%$ for all $k \ge K_0(d)$ at $g \ge 6$: $K_0(3) = 14$, $K_0(4) = 39$, $K_0(5) = 97$, $K_0(6) = 229$ (`src/verify_theorem5b_tail.py`).
3. **Positive $d = 4$ Map & Finite-Depth Oscillation Experiment:** Complete exact certificates for $k \in \{3, 4\} \cup [15, 38]$ (`certificates/theorem5c_d4_positive_map.json`) plus $10^{-160}$ outward-rounded interval enclosures for pure-boundary orbits at depths $381\dots400$ on $k \in [5, 14]$ (`src/verify_d4_oscillations.py`; $k \in [5, 14]$ remains open asymptotically).

## Quick Verification (Python 3.10+, Standard Library Only)

```bash
# 1. Verify Theorem 5A Part II (all d >= 26 to infinity, exact Fraction)
python3 src/verify_theorem5a_part2.py

# 2. Verify Theorem 5B Fibre-Counting Tail (girth >= 6, K_0 = 14, 39, 97, 229)
python3 src/verify_theorem5b_tail.py

# 3. Read-only bit-for-bit replay of ALL exact integer cone certificates (5A Part I + d=4 map)
python3 src/verify_cones.py --suite all

# 4. Verify finite-depth d=4 oscillation enclosures (depths 381..400, 10^{-160} grid)
python3 src/verify_d4_oscillations.py
```

## Audit Trail

Every theorem statement, rational bound, and verifier assertion in this repository was independently audited by Codex (`gpt-6.2-astra`, read-only) on 26 November 2026, following blind multi-model referee passes (Claude Fable 5.2 and Gemini 4 Neon). All downward-rounded frequency bounds match the archived exact rational certificates directly.

## Licence

MIT License.
