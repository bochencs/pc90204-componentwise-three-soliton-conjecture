# AI Trajectory — PC-90204 (Proof of the Componentwise Three-Soliton Conjecture for Simple Nonlinear Dispersion Branches)

Date: 2026-12-17 UTC
Model: GPT-6 series (xhigh)
Full redacted session record: [`trace/session_trace.jsonl`](trace/session_trace.jsonl) (284 chronological events, `2026-12-17T09:32:29.404Z` to `2026-12-17T09:51:27.556Z`)

**Timestamp provenance:** [`trace/session_trace.jsonl`](trace/session_trace.jsonl) carries the original per-event UTC wall-clock timestamps from the local session log (`2026-12-17T09:32:29.404Z` to `2026-12-17T09:51:27.556Z`; system clock outputs labeled `CST` reflect the local `UTC+8` timezone). In commit `75ac3ea`, a headless JSON stdout export without per-line timestamps fell back to synthetic `2.1 s` sequential offsets anchored to the log file's completion `ctime`; all 284 event records and all proof, code, and verification files are unchanged.

## Chronological Summary of Working Sessions

1. **Literature scope and multiplicity-retaining weighted degenerations (`2026-12-17T09:32:29.404Z` – Stage 1)**:
   - Reviewed Shi (`arXiv:2611.04953v1`, `arXiv:2611.22194v1`, and `arXiv:2612.20393v1`) to map the exact remaining open regimes: general plane cofactors without whole-variety 3SC, rational-pole cubic branches, displaced asymptotes, centered-end curves of degree $\ge 3$, and higher-dimensional components missing zero or cylinders with arbitrary flat variables in the cofactor.
   - Proved Lemma 1 retaining multiplicities in $S_3[P^\omega] \in (D^\omega(p_1), D^\omega(p_2), D^\omega(p_3))$, and evaluated explicit transverse partial derivatives excluding repeated hyperbola and cubic-graph factors in $D^\omega$ (Lemmas 2–3).
2. **Plane asymptotic classification (Stage 2)**:
   - Eliminated both rational-pole cubic branches $x^2 F$ and $x F$ via phase matching and two-triple Laurent expansions (`det = -2079`, incompatible $c$ values).
   - Reduced curves with displaced asymptotes to $\deg_y C = 1$ and $W = (1+x^2)y + x = 0$ via double-zero fiber differentiation, and eliminated centered-end curves of degree $\ge 3$ with $d \ge 6$ by showing that $d \in \{10, 12\}$ forces two independent saturated hyperbolic phases confining $V$ to a quadric.
3. **Higher-dimensional quadric reconstruction and cylinder flat-variable elimination (Stage 3)**:
   - Reconstructed a single irreducible ambient quadric $Q - 1 \sim C$ for $C(0) \neq 0$ from tangent-plane sections at a generic smooth point, and eliminated flat variables on cylinders $C = W(z_1, z_2)$ using the universal pair phase across generic linear slices $P_M(z) = P(z, Mz)$.
4. **Symbolic and Lean 4.35.0 verification (`2026-12-17T09:51:27.556Z` – Stage 4)**:
   - Verified all symbolic and rational eliminations in `verify_pc90204.py`, formalized 19 supporting algebraic and degree-count theorems in `PC90204.lean` under Lean 4.35.0 (standard axioms only), and cross-checked Gröbner bases and multi-soliton sign sums in `hirota_all_orders_crosscheck.py`.
