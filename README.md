# Adjacency Stability Bounds for Pre-fixed FIFA World Cup 2026 Article 12.6 Assignments

**Author:** Kenji Sato (phase-shift-research (independent)) · X: [@ks_iq404](https://x.com/ks_iq404)  
**Date:** 2026-12-31  
**License:** MIT (code, see `LICENSE`), CC BY 4.0 (text, tables, and JSON results, see `LICENSE-DATA.txt`)  
**External data:** None (0 bytes; rules encoded directly from FIFA World Cup 26 Regulations Article 12.6 / Annex C, approved 2026-05-08)

## Summary

Under FIFA World Cup 26 Regulations Article 12.6 and Annex C (8 winner slots, 5 allowed third-place groups each, 40 allowed pairings), there are $\binom{12}{8} = 495$ qualifying patterns of 8 third-place groups and 13,939 total legal assignments across all patterns. Two qualifying patterns are adjacent (7,920 undirected edges) if they differ by swapping one qualifying group for one non-qualifying group.

We compare local stability against a pre-fixed assignment table over all 495 patterns:
- **Local optimal worst-case reassignment distance:** 88 patterns achieve worst-case distance **2**, and 407 patterns achieve worst-case distance **3**.
- **Pre-fixed global assignment table worst-case distance $K^*$** (minimum over all legal 495-pattern tables of the maximum Hamming distance across all 7,920 adjacent edges): **$4 \le K^* \le 5$**.
  - **Lower bound ($K^* \ge 4$):** For $K = 3$, simultaneous arc-consistency pruning empties **69 patterns** on round 2 (round 1 removes 4,505 assignments; round 2 removes 4,342). An independent sequential AC-3 implementation also proves infeasibility (first empty pattern: `ABCDEGJK`).
  - **Upper bound ($K^* \le 5$):** `results/table_k5.json` provides a complete verified 495-pattern table (`min_conflicts_r0_s5134`) satisfying Hamming distance $\le 5$ on all **7,920 undirected edges** (`VALID_7920_edges`).
- **$K = 4$ remains open:** AC-3 leaves 13,831 assignments surviving, and the heuristic min-conflicts search stopped at 265 violating edges.

## Verification and Reproduction

The script `code/analyze_wc26.py` uses **only the Python standard library** (no network access or external packages).

```bash
python3 code/analyze_wc26.py
```

Built-in checks:
- **Two independent enumerators:** slot-driven DFS vs. group-driven DFS agree with **0 mismatches** across all 495 patterns (13,939 legal assignments).
- **Two lower-bound implementations:** simultaneous AC pruning and sequential AC-3 both prove $K = 3$ infeasible.
- **Verifier negative controls (all recorded as rejected in `results/summary.json`, not `assert`ed):** (1) missing pattern (`pattern_set_mismatch`), (2) forbidden pairing (`forbidden_pair_1A_G`), and (3) stricter distance bound $K = 4$ on the $K = 5$ table (`distance_exceeded_1395_edges`).

## Limitations

- Models only the 40-pair feasibility constraint of Article 12.6 / Annex C; does not include travel distance, rest days, fairness objectives, or the official FIFA assignment table's own worst-case distance.
- Whether $K^* = 4$ or $K^* = 5$ is not resolved here (exact settlement likely requires a SAT/CP solver).
- Both DFS enumerators and AC checks reside in a single script file and share the constraint dictionary and distance helper. Enumerator mismatch counts, $K=3$ infeasibility, and negative-control rejections are recorded in `results/summary.json` rather than enforced by `assert` statements. Note that re-running `code/analyze_wc26.py` overwrites `results/` (verify existing files against `MANIFEST.sha256` first with `sha256sum -c MANIFEST.sha256`).

## Related Work

- Qi, C. (2026). *A Four-Section Bracket for the 48-team World Cup* (`arXiv:2606.19554v1`). Proposes redesigning the qualifying structure into four decoupled sections to avoid global coupling across the 495 patterns.
- He, Z. (2026). World Cup 2026 third-place assignment analysis (`https://zilinhe.com/projects/worldcup.html`). Evaluates total reshuffling under an 88-pair relaxation (excluding only same-group rematches) rather than the Article 12.6 40-pair worst-case edge bound.
- Vitek, D. (2026). `wc2026_third_place` (`https://github.com/drvitek/wc2026_third_place`). Reproduces the actual assignment table via fixed weights rather than proving minimax bounds $4 \le K^* \le 5$.

## AI Assistance Disclosure

AI assistants (Antigravity Gemini Helium, OpenAI Codex, and Anthropic Claude) were used for literature search, code drafting, and independent pre-publication auditing. All numerical results and `results/table_k5.json` are deterministically reproducible via `code/analyze_wc26.py`.
