# Proof of the Componentwise Three-Soliton Conjecture for Simple Nonlinear Dispersion Branches

**PC-90204 · Nonlinear waves & Hirota bilinear equations**

We prove Shi Zhenhua's componentwise three-soliton conjecture ([arXiv:2611.04953v1](https://arxiv.org/abs/2611.04953v1); [arXiv:2611.22194v1](https://arxiv.org/abs/2611.22194v1); [arXiv:2612.20393v1](https://arxiv.org/abs/2612.20393v1), Conjecture 1.1) in full generality:

**Theorem.** Let $s \ge 2$ and let $0 \neq P \in \mathbb{C}[z_1, \ldots, z_s]$ satisfy $P(-z) = P(z)$ and $P(0) = 0$. Let $C \in \mathbb{C}[z_1, \ldots, z_s]$ be an irreducible factor of $P$ of total degree $\ge 2$ with $C^2 \nmid P$, and set $V = \{p \in \mathbb{C}^s : C(p) = 0\}$. If Hirota's three-soliton polynomial $S_3[P](p_1, p_2, p_3)$ vanishes identically on $V^3$, then $S_N[P](p_1, \ldots, p_N)$ vanishes identically on $V^N$ **for every $N \ge 4$**.

## Proof Architecture

[PROOF.md](PROOF.md) establishes a complete asymptotic reduction in the plane and lifts it to arbitrary dimension $s \ge 2$:

1. **Multiplicity-retaining weighted degenerations and simple limiting branches (§§2–3):** Lemma 1 proves $S_3[P^\omega] \in (D^\omega(p_1), D^\omega(p_2), D^\omega(p_3))$ in the three-argument polynomial ring (preserving vanishing of first transverse partial derivatives whenever $B^2 \mid D^\omega$). Explicit transverse partial-derivative evaluations exclude repeated hyperbola and cubic-graph factors in $D^\omega$, proving central symmetry $C(-z) \sim C(z)$ and simplicity of every nonlinear limiting branch (Lemmas 2–3).
2. **Complete plane classification without whole-variety assumptions (§§4–6):**
   - *Growing branches (§4):* Parabolic branches reduce via `[I, Theorem 9.17]` to graphs through zero or irreducible even symbols; for cubic branches, the remaining monomial-augmented cases $C^\omega \in \{x^2 F, x F\}$ are excluded by asymptotic phase matching and two-triple Laurent coefficient eliminations (`det = -2079` and incompatible values of $c$).
   - *Displaced asymptotes (§5):* Phase comparison with a centered horizontal end forces $L_0(x) = x(x^2 - 1)$; double-zero differentiation along multi-point fibers forces $\deg_y C = 1$ and reduces $C$ up to linear change to $W = (1 + x^2)y + x = 0$ with $P = W[\alpha x + \beta y(xy + 2)]$.
   - *Centered ends only (§6):* Directional degree bounds eliminate $d = 6, 8$ and $d \ge 14$, while in degrees $d = 10, 12$ two saturated $(M=3, w=d-6)$ directions force two independent hyperbolic phases $R(p_y, q_y) = R(L(p), L(q))$ and confine $V$ to a quadric, leaving only $C = xy - 1$, $P = C$, or $P = \ell C$.
3. **Higher dimensions $s \ge 3$ (§7):** For $C(0) \neq 0$, tangent-plane sections through a generic smooth point $p \in V$ are all centered hyperbolas whose second derivatives reconstruct a single irreducible ambient quadric $Q - 1 \sim C$ (`[I, Theorem 9.15]`). For $C(0) = 0$, after `[II, Theorem 3.1]` (cones) and `[III, Theorem 1.4(b)]` ($\ge 3$ essential variables), two-variable cylinders $C = C(z_1, z_2)$ are closed by generic linear slices $P_M(z) = P(z, Mz)$, with the common phase on $W$ eliminating all flat variables from $P$.

## Offline Verification

Exact SymPy symbolic/rational verification, 19 formal algebraic and degree-count theorems in [PC90204.lean](PC90204.lean) (Lean 4.35.0 with Mathlib `v4.35.0`, standard axioms `[propext, Classical.choice, Quot.sound]` only), and independent Gröbner-basis / unscaled Laurent / finite-field multi-soliton checks:

```sh
python3 -B verify_pc90204.py --lean
python3 -B hirota_all_orders_crosscheck.py
shasum -a 256 -c SHA256SUMS.txt
```

If Mathlib `.olean` artifacts are not pre-populated in `MATHLIB_CACHE`, run `lake exe cache get && lake build` before passing `--lean`.
