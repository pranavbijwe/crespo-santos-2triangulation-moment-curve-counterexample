# Counterexample to Crespo Ruiz & Santos Conjecture `conj:rigid-k=2`

**Exact algebraic and zero-field disproof at $n = 10$** of Conjecture `conj:rigid-k=2` in Luis Crespo Ruiz and Francisco Santos, *"Realizations of multiassociahedra via rigidity"*, *Discrete & Computational Geometry* **73** (2025), 973–1015 (`DOI: 10.1007/s00454-024-00698-y`, `arXiv:2212.14265v2`).

**Sole human author:** Pranav Bijwe (MIT License).

---

## Result

Conjecture `conj:rigid-k=2` asserts that $2$-triangulations of the $n$-gon are isostatic (bases of the bar-and-joint rigidity matroid) for **arbitrary** distinct points along the moment curve in $\mathbb{R}^4$. We exhibit an exact $2$-triangulation $T$ of the $10$-gon and distinct ordered parameters $t_0 < t_1 < \cdots < t_9$ such that

```math
\mathrm{rank}\,R(T,p(\gamma)) = 29 < 30 = 4\cdot 10 - 10,
\qquad p_i = (t_i, t_i^2, t_i^3, t_i^4),
```

where $\gamma \in (23,24)$ is the unique positive real root of

```math
Q(G) = 12 G^5 - 244 G^4 - 905 G^3 - 1134 G^2 - 594 G - 108.
```

Hence $T$ is **not isostatic** at $p(\gamma)$, disproving Conjecture `conj:rigid-k=2` already at $n = 10$. In fact, $T$ is a **circuit** of the rigidity matroid at $p(\gamma)$: its primitive integer self-stress $\omega_R(G) \in \mathbb{Z}[G]^{30}$ satisfies $\omega_R(G)^T R(T,p(G)) \equiv 0 \pmod{Q(G)}$ on all $40$ columns, and all $30/30$ entries are nonzero mod $Q$.

Two independent proofs are given in [`PROOF.md`](PROOF.md):

1. **Exact algebraic circuit proof over $K = \mathbb{Q}(\gamma)$.**
   - Exact Gaussian elimination over $K = \mathbb{Q}[G]/(Q)$ gives rank $29$ and a $1$-dimensional left kernel on **all three** equivalent rigidity matrices $R$, $P_4$, and $C_4$ (Theorem `thm:3matroids`).
   - Exact primitive integer self-stresses in $\mathbb{Z}[G]^{30}$ satisfy $\omega^T M \equiv 0 \pmod{Q}$ on every column, with $30/30$ entries nonzero mod $Q$ for each of $R$, $P_4$, $C_4$.
2. **Zero-algebraic-field IVT proof.**
   - The rigid-motion pinning determinant is exactly $15 G^2 (G+1)^3 (G+2)(G+4)(3G+7)(7G^2+34G+44) > 0$ for all $G > 0$, so pinning preserves rank for every $G > 0$.
   - Exact Bareiss integer determinants of the $30\times 30$ pinned bar-and-joint matrix satisfy $\det \widetilde{R}(T,23) < 0 < \det \widetilde{R}(T,24)$; by the Intermediate Value Theorem there is a real $\gamma \in (23,24)$ with $\det \widetilde{R}(T,\gamma) = 0$, hence rank $29 < 30$. No number field is needed.

---

## Scope statement

- **Refuted:** Conjecture `conj:rigid-k=2` (isostaticity for *arbitrary* distinct points on the moment curve in $\mathbb{R}^4$). Consequently, the hypothesis of the conditional Theorem `thm:fan-k=2` fails at $n = 10$, so its conclusion cannot be invoked at arbitrary positions such as $p(\gamma)$.
- **Not refuted:** Theorem `thm:rigid` (generic isostaticity for $k = 2$, already proved in the paper), Conjecture `conj:rigid` (generic isostaticity for general $k$, still open), and the existence of polytopal realizations for some choice of positions. Indeed, our $T$ has **full rank $30$** at $G = 1$ (standard positions $t = 1,2,\ldots,10$), at $G = 23$, and at $G = 24$; the rank drop occurs only at the special algebraic parameter $\gamma$.

---

## Exact witness

### Quintic and root

```math
\begin{aligned}
Q(G) &= 12 G^5 - 244 G^4 - 905 G^3 - 1134 G^2 - 594 G - 108,\\
Q(23) &= -2{,}669{,}879 < 0 < 1{,}419{,}876 = Q(24),\\
\gamma &= 23.68908662835343391394701920533890174237085022073267158\ldots
\end{aligned}
```

$Q$ is irreducible over $\mathbb{Q}$, has $3$ real roots and exactly $1$ positive root, and by the Descartes sign pattern ($12 > 0$ and all five lower coefficients $< 0$) it has exactly one sign change. Thus $[\mathbb{Q}(\gamma):\mathbb{Q}] = 5$.

### Edges of the $2$-triangulation $T$

Vertices $0,1,\ldots,9$ in cyclic order:

```text
(0,1) (0,2) (0,3) (0,6) (0,8) (0,9)
(1,2) (1,3) (1,5) (1,6) (1,9)
(2,3) (2,4) (2,5)
(3,4) (3,5) (3,8) (3,9)
(4,5) (4,6) (4,7) (4,8)
(5,6) (5,7)
(6,7) (6,8) (6,9)
(7,8) (7,9) (8,9)
```

$T$ has $30 = 4\cdot 10 - 10$ edges, contains all $10$ boundary edges and all $10$ length-2 diagonals, has **zero** $3$-crossings among all $\binom{30}{3} = 4{,}060$ triples, and is maximal (all $15$ non-edges create a $3$-crossing). It has $6$ $2$-stars.

### Moment-curve parameters $t_i(\gamma)$

With $t_i(G) = 1 + \lfloor i/2\rfloor (1+G) + (i \bmod 2)$:

| $i$ | $t_i(G)$ | $t_i(\gamma)$ (20 digits) |
| ---: | :---: | :---: |
| $0$ | $1$ | $1.0$ |
| $1$ | $2$ | $2.0$ |
| $2$ | $G+2$ | $25.689086628353433914$ |
| $3$ | $G+3$ | $26.689086628353433914$ |
| $4$ | $2G+3$ | $50.378173256706867828$ |
| $5$ | $2G+4$ | $51.378173256706867828$ |
| $6$ | $3G+4$ | $75.067259885060301742$ |
| $7$ | $3G+5$ | $76.067259885060301742$ |
| $8$ | $4G+5$ | $99.756346513413735656$ |
| $9$ | $4G+6$ | $100.75634651341373566$ |

Consecutive gaps alternate $1, \gamma, 1, \gamma, 1, \gamma, 1, \gamma, 1$, so $t_0(\gamma) < \cdots < t_9(\gamma)$.

---

## Verification summary

| Matrix / check at $\gamma$ | Exact result | Independent check |
| :--- | :---: | :--- |
| $R(T,p(\gamma))$ rank over $\mathbb{Q}(\gamma)$ | $29$, left kernel dim $1$ | Python exact elimination; Lean self-stress |
| $P_4(T,t(\gamma))$ rank over $\mathbb{Q}(\gamma)$ | $29$, left kernel dim $1$ | Python exact elimination |
| $C_4(T,q(\gamma))$ rank over $\mathbb{Q}(\gamma)$ | $29$, left kernel dim $1$ | Python exact elimination |
| $\omega_R(G)^T R(T,p(G)) \bmod Q(G)$ | $0$ on all $40$ columns | Lean `self_stress_orthogonal` by `decide`; Python exact |
| Nonzero self-stress entries mod $Q$ | $30/30$ on $R, P_4, C_4$ | Python exact; Lean `stress_entries_nontrivial` |
| Pinning determinant $\det B_{\mathrm{pin}}(G)$ | $15 G^2 (G+1)^3 (G+2)(G+4)(3G+7)(7G^2+34G+44) > 0$ | Python symbolic |
| Bareiss $\det \widetilde{R}(T,23)$ | negative ($94$ digits) | Python exact `ZZ` |
| Bareiss $\det \widetilde{R}(T,24)$ | positive ($95$ digits) | Python exact `ZZ` |
| Raw SVD at $\gamma$ | $\sigma_1 = 2.3623753 \times 10^8$, $\sigma_{29} = 9.4786482 \times 10^{-3}$, $\sigma_{30} = 7.3109334 \times 10^{-60}$ | `mpmath` 65 digits |
| Row-normalized SVD at $\gamma$ | $\sigma_{29} = 3.5784479 \times 10^{-10}$, $\sigma_{30} = 2.131829 \times 10^{-67}$ | `mpmath` 65 digits |
| Lean 4 kernel certificate | $21$ theorems, $0$ sorrys, $0$ custom axioms, $0$ warnings | `verify/audit_lean.py` |

### Scope of Lean 4 Formalization

- **Formally kernel-checked in Lean 4 (`lean/CrespoSantosCounterexample.lean`, zero Mathlib):** defines the 30-edge graph `edges` on `{0, ..., 9}`, exact degree-$`\le 4`$ integer polynomial arithmetic modulo $Q(G)$ (`P5`, `pmulMod`, scaled by $12^4 = 20736$), and the 30-entry integer self-stress `stress`, and proves by `decide`/`omega`: `edges` has 30 distinct valid edges (`edges_length`, `edges_eraseDups_length`, `edges_valid`), contains all 10 boundary edges and all 10 length-2 diagonals (`contains_all_boundary_edges`, `contains_all_length_two_diagonals`), is 3-crossing-free (`no_three_crossing`) and maximal (`maximal_three_crossing_free`); `stress` has 30 nonzero degree-$`\le 4`$ entries with primitive coefficient gcd $1$ (`stress_length`, `stress_entries_nontrivial`, `stress_primitive`) and satisfies $\omega_R(G)^T R(T, p(G)) \equiv 0 \pmod{Q(G)}$ on all 40 columns (`self_stress_orthogonal`, `stress_rank_drop_certificate`, plus the planted-error control `planted_error_detected`); the quintic sign evaluations and Descartes sign pattern (`Q_at_1`, `Q_at_23_neg`, `Q_at_24_pos`, `Q_at_50_pos`, `Q_sign_pattern`); and strict monotonicity / alternating gaps of $t_0(g) < \cdots < t_9(g)$ for every integer $g > 0$ (`t_strictMono`, `t_gaps`).
- **Proved in prose / verified computationally outside Lean 4:** Lean 4 does **not** construct the real root $\gamma \in (23, 24)$ of $Q(G)$ over $\mathbb{R}$ via the Intermediate Value Theorem, prove irreducibility of $Q$ over $\mathbb{Q}$ (guaranteeing that nonzero degree-$`\le 4`$ stress entries do not vanish at $\gamma$) or the soundness bridge from `pmulMod` to real evaluation of the rigidity matrix $R(T, p(\gamma))$, prove the exact rank $29$ (as opposed to $\le 29$) and circuit property across all three matrices $R, P_4, C_4$, or verify the $30 \times 30$ pinned Bareiss determinants $\det \widetilde{R}(T, 23) < 0 < \det \widetilde{R}(T, 24)$ and pinning determinant $\det B_{\mathrm{pin}}(G) > 0$. Those steps are proved in [`PROOF.md`](PROOF.md) and verified via exact SymPy elimination, Sturm root counting, exact Bareiss determinants, 65-digit `mpmath` SVD, and 7/7 Red-Beam controls in [`verify/verify_crespo.py`](verify/verify_crespo.py).

Exact Bareiss bracket values:

```math
\begin{aligned}
\det \widetilde{R}(T,23) &= -2491508837993061846724995459909225514046788419430851059740287651656691785662464000000000000000,\\
\det \widetilde{R}(T,24) &= 12348477460548070504433588038008235604133427734375000000000000000000000000000000000000000000000.
\end{aligned}
```

Red-Beam controls ($7/7$ passed): (1) $G=1$ standard positions rank $30$; (2) invalid edge swap $(0,3)\to(0,4)$ creates $6$ $3$-crossings; (3) valid flip $(0,3)\to(2,9)$ is a valid $2$-triangulation with rank $30$ at $\gamma$; (4) corrupted self-stress $\omega_R[0] + 1$ fails exact divisibility (rejected in Python and Lean); (5) perturbed quintic ($-244 \to -243$) gives full rank $30$; (6) greedy/fan $2$-triangulation is valid with rank $30$ at $\gamma$; (7) deleting an edge fails $2$-triangulation, and integer bracket points $G=23,24$ each give full rank $30$.

---

## Quick replay

```bash
bash verify/replay.sh
```

This runs:

1. `python3 verify/verify_crespo.py` — exact Python verifier (about $3.4$ s): $2$-triangulation axioms, quintic and Sturm counts, exact ranks and primitive self-stresses on all three matrices $R, P_4, C_4$, pinning determinant, exact Bareiss IVT determinants, $65$-digit SVD, $7/7$ Red-Beam controls, and entry-by-entry consistency with the Lean stress table.
2. `lean lean/CrespoSantosCounterexample.lean` and `python3 verify/audit_lean.py lean/CrespoSantosCounterexample.lean --strict-warnings --require-autoimplicit-false` — standalone zero-Mathlib Lean 4.37.1 kernel certificate (compiles in about $4$ s) verifying the $2$-triangulation, the quintic sign pattern and bracket, strict monotonicity of $t_0,\ldots,t_9$ for all integer $g > 0$, and the exact $\mathbb{Z}[G]^{30}$ self-stress orthogonality modulo $Q(G)$ on all $40$ columns, plus a planted-error control.

### Repository layout

- `PROOF.md` — full self-contained proof (both independent proofs, scope statement, exact witness tables, Red-Beam controls, Appendix A with the complete $30$-entry primitive self-stress).
- `README.md` — this overview.
- `lean/CrespoSantosCounterexample.lean` — standalone Lean 4 kernel certificate for the $2$-triangulation, quintic bracket, and self-stress.
- `verify/verify_crespo.py` — exact standalone SymPy/mpmath verifier.
- `verify/audit_lean.py` — mechanical Lean axiom/warning/anti-vacuity auditor.
- `verify/replay.sh` — one-command replay.
- `verify/verify_output.log` — captured output of the exact verifier.
- `DECISION_CARD.md` — primary-source convention choices (sign convention, moment curve, pinning).
- `LICENSE` — MIT License, Copyright (c) 2026 Pranav Bijwe.

### Transparent AI disclosure

Sole human author: **Pranav Bijwe**. The mathematical and computational work was produced with AI collaborators: **Gemini 4 Neon** (orchestration, sign-flip/step-variable counterexample strategy, isolated 5-Gate Blind Skeptical Referee verification, independent zero-field IVT and 65-digit SVD cross-check) and **DeepSeek** (discovery of the $n=10$ $2$-triangulation circuit counterexample and quintic $Q(G)$, exact $\mathbb{Q}(\gamma)$ self-stress verification, standalone Lean 4 kernel certificate, and release packaging).
