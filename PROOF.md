# Proof of the Refutation of Conjecture `conj:rigid-k=2` (Crespo Ruiz & Santos, DCG 73 (2025))

**Target paper.** Luis Crespo Ruiz and Francisco Santos, *"Realizations of multiassociahedra via rigidity"*, *Discrete & Computational Geometry* **73** (2025), 973–1015, DOI `10.1007/s00454-024-00698-y`, `arXiv:2212.14265v2`.

**Status.** Complete, exact refutation of Conjecture `conj:rigid-k=2` already at $n = 10$, with two independent proofs (an exact algebraic circuit proof over $\mathbb{Q}(\gamma)$ and a zero-algebraic-field IVT proof) and a standalone Lean 4 kernel verification.

---

## Main theorem

```math
\textbf{Theorem.}\ \textit{There exist } n = 10,\textit{ a } 2\text{-triangulation } T \textit{ of the } 10\text{-gon, and distinct real numbers } t_0 < t_1 < \cdots < t_9 \textit{ such that the bar-and-joint rigidity matrix of } T \textit{ at } p_i = (t_i, t_i^2, t_i^3, t_i^4) \in \mathbb{R}^4 \textit{ has rank } 29 < 30 = 4\cdot 10 - 10.
```

Hence $T$ is **not isostatic** at these points on the moment curve. Therefore Conjecture `conj:rigid-k=2` — asserting isostaticity of $2$-triangulations for *arbitrary* distinct points along the moment curve in $\mathbb{R}^4$ — is **FALSE** already at $n = 10$. In fact, $T$ is a **circuit** (minimally dependent) of the rigidity matroid at $p(\gamma)$: its unique (up to scaling) self-stress has all $30$ entries nonzero.

---

## 1. Exact witness

### 1.1 The quintic and its positive root

Define

```math
Q(G) = 12 G^5 - 244 G^4 - 905 G^3 - 1134 G^2 - 594 G - 108.
```

- **Rational irreducibility.** $Q$ is irreducible over $\mathbb{Q}$ (checked exactly by SymPy's `Poly.is_irreducible` over $\mathbb{Z}$).
- **Sign pattern and exact bracket.** $12 > 0$ while all five lower coefficients $-244, -905, -1134, -594, -108$ are negative. Thus $Q$ has exactly one sign change, so by Descartes' rule of signs it has exactly one positive real root. Exact integer evaluations give

```math
Q(1) = -2973,\qquad Q(23) = -2{,}669{,}879 < 0 < Q(24) = 1{,}419{,}876,\qquad Q(50) = 2{,}109{,}010{,}192,
```

and an exact Sturm root count confirms that $Q$ has $3$ real roots in total and exactly $1$ positive real root. Let $\gamma \in (23,24)$ be this unique positive real root:

```math
\gamma = 23.68908662835343391394701920533890174237085022073267158\ldots
```

with $\lvert Q(\gamma)\rvert \approx 9.64\times 10^{-59}$ at $65$-digit precision. Since $Q$ has degree $5$ and is irreducible, the evaluation map $\mathbb{Q}[G]/(Q) \xrightarrow{\sim} \mathbb{Q}(\gamma)$ is a field isomorphism.

As corroborating exact identities (obtained by exact interpolation in the 5-Gate referee audit; neither is needed for either proof), the exact determinant polynomial of the pinned $P_4$-matrix factorizes as

```math
D_{P_4}(G) = \det \widetilde{P}_4(T,t(G)) = 256\,G^2 (G+1)^{13}(G+2)^4(2G+1)^2(2G+3)(3G+2)(4G+5)(4G^3+20G^2+24G+9)\,Q(G),
```

and the exact determinant polynomial of the pinned bar-and-joint matrix has degree $60$ and satisfies $Q(G) \mid D_R(G)$ in $\mathbb{Z}[G]$.

### 1.2 Moment-curve parameters

For $i = 0,1,\ldots,9$, with $k = \lfloor i/2 \rfloor$ and $\varepsilon_i = i \bmod 2$, set

```math
t_i(G) = 1 + k(1 + G) + \varepsilon_i,
```

so that

```math
(t_0(G),\ldots,t_9(G)) = (1,\ 2,\ G+2,\ G+3,\ 2G+3,\ 2G+4,\ 3G+4,\ 3G+5,\ 4G+5,\ 4G+6).
```

The consecutive gaps are $(1, G, 1, G, 1, G, 1, G, 1)$, all strictly positive for every $G > 0$; hence $t_0(\gamma) < t_1(\gamma) < \cdots < t_9(\gamma)$. Numerically (to 25 significant digits):

```math
\begin{aligned}
t_0(\gamma) &= 1.0, &
t_1(\gamma) &= 2.0, &
t_2(\gamma) &= 25.68908662835343391394702,\\
t_3(\gamma) &= 26.68908662835343391394702, &
t_4(\gamma) &= 50.37817325670686782789404, &
t_5(\gamma) &= 51.37817325670686782789404,\\
t_6(\gamma) &= 75.06725988506030174184106, &
t_7(\gamma) &= 76.06725988506030174184106, &
t_8(\gamma) &= 99.75634651341373565578808,\\
t_9(\gamma) &= 100.7563465134137356557881. & & &
\end{aligned}
```

### 1.3 The $2$-triangulation $T$ (30 edges)

On vertices $0,1,\ldots,9$ in cyclic order,

```math
\begin{aligned}
T = \{&(0,1),(0,2),(0,3),(0,6),(0,8),(0,9),\\
&(1,2),(1,3),(1,5),(1,6),(1,9),\\
&(2,3),(2,4),(2,5),\\
&(3,4),(3,5),(3,8),(3,9),\\
&(4,5),(4,6),(4,7),(4,8),\\
&(5,6),(5,7),\\
&(6,7),(6,8),(6,9),\\
&(7,8),(7,9),(8,9)\}.
\end{aligned}
```

| Edge index | Edge | Cyclic length | Role in $T$ |
| ---: | :---: | ---: | :--- |
| 0 | (0,1) | 1 | boundary (length 1) |
| 1 | (0,2) | 2 | length-2 diagonal |
| 2 | (0,3) | 3 | relevant diagonal (length 3) |
| 3 | (0,6) | 4 | relevant diagonal (length 4) |
| 4 | (0,8) | 2 | length-2 diagonal |
| 5 | (0,9) | 1 | boundary (length 1) |
| 6 | (1,2) | 1 | boundary (length 1) |
| 7 | (1,3) | 2 | length-2 diagonal |
| 8 | (1,5) | 4 | relevant diagonal (length 4) |
| 9 | (1,6) | 5 | relevant diagonal (length 5) |
| 10 | (1,9) | 2 | length-2 diagonal |
| 11 | (2,3) | 1 | boundary (length 1) |
| 12 | (2,4) | 2 | length-2 diagonal |
| 13 | (2,5) | 3 | relevant diagonal (length 3) |
| 14 | (3,4) | 1 | boundary (length 1) |
| 15 | (3,5) | 2 | length-2 diagonal |
| 16 | (3,8) | 5 | relevant diagonal (length 5) |
| 17 | (3,9) | 4 | relevant diagonal (length 4) |
| 18 | (4,5) | 1 | boundary (length 1) |
| 19 | (4,6) | 2 | length-2 diagonal |
| 20 | (4,7) | 3 | relevant diagonal (length 3) |
| 21 | (4,8) | 4 | relevant diagonal (length 4) |
| 22 | (5,6) | 1 | boundary (length 1) |
| 23 | (5,7) | 2 | length-2 diagonal |
| 24 | (6,7) | 1 | boundary (length 1) |
| 25 | (6,8) | 2 | length-2 diagonal |
| 26 | (6,9) | 3 | relevant diagonal (length 3) |
| 27 | (7,8) | 1 | boundary (length 1) |
| 28 | (7,9) | 2 | length-2 diagonal |
| 29 | (8,9) | 1 | boundary (length 1) |

**Combinatorial verification** (`verify/verify_crespo.py` and Lean `CrespoSantosCounterexample.lean`):

- $\lvert T\rvert = 30 = 2\cdot 2\cdot 10 - \binom{5}{2} = 4\cdot 10 - 10$, all endpoints satisfy $0 \le u < v < 10$, and all $30$ edges are distinct.
- $T$ contains all $10$ boundary edges (cyclic length $1$) and all $10$ length-2 diagonals, hence all $20$ irrelevant edges; the remaining $10$ edges are relevant diagonals $(0,3),(0,6),(1,5),(1,6),(2,5),(3,8),(3,9),(4,7),(4,8),(6,9)$.
- **$3$-crossing-free:** among all $\binom{30}{3} = 4{,}060$ triples of edges of $T$, none are pairwise crossing (zero $3$-crossings). Lean checks strict cyclic crossing $(a < c < b < d)$ or $(c < a < d < b)$ directly for all ordered triples.
- **Maximal:** there are $\binom{10}{2} - 30 = 15$ non-edges; every one of them creates a $3$-crossing when added to $T$. Lean verifies `allPairs.all (fun ne => edges.contains ne || blocks ne) = true`.
- As a structural cross-check, $T$ has exactly $n - 2k = 6$ $2$-stars: $[0,1,2,3,5]$, $[0,1,3,6,9]$, $[0,3,6,8,9]$, $[1,4,5,6,7]$, $[2,3,4,5,8]$, $[4,6,7,8,9]$.

---

## 2. Proof A — Exact algebraic circuit proof over $\mathbb{Q}(\gamma)$

### 2.1 The three equivalent rigidity matrices

Work over $K = \mathbb{Q}[G]/(Q(G)) \cong \mathbb{Q}(\gamma)$ with $G$ specialized to $\gamma$. For a graph on $n = 10$ vertices with edges $E$:

- **Bar-and-joint matrix $R(T,p)$:** $30 \times 40$ matrix; for edge $e = \{u,v\}$ and coordinate $c \in \{0,1,2,3\}$, the row has $p_{u,c} - p_{v,c}$ in column $4u+c$ and $p_{v,c} - p_{u,c}$ in column $4v+c$, where $p_{i,c} = t_i^{c+1}$.
- **Polynomial / hyperconnectivity matrix $P_4(T,t)$:** for edge $e = \{u,v\}$ and coordinate $c \in \{0,1,2,3\}$, the row has $q_{v,c}$ in column $4u+c$ and $-q_{u,c}$ in column $4v+c$, where $q_{i,c} = t_i^c$ (so $q_{i,0} = 1$).
- **Cofactor matrix $C_4(T,q)$:** for edge $e = \{u,v\}$ with $dx = t_u - t_v$ and $dy = t_u^2 - t_v^2$, the row has $(dx^3,\ dy\,dx^2,\ dy^2 dx,\ dy^3)$ in block $u$ and the negative in block $v$.

By Theorem `thm:3matroids` of Crespo Ruiz & Santos, the oriented matroids (and hence ranks and circuits) of $R(T,p(t))$, $P_4(T,t)$, and $C_4(T,q)$ along the moment curve are isomorphic. We verify all three independently.

### 2.2 Exact rank $29$ and primitive integer self-stresses

We represent the rows by degree $\le 4$ polynomials in $\mathbb{Z}[G]$ (a polynomial vector $\omega(G) \in \mathbb{Z}[G]^{30}$ is a left self-stress modulo $Q$ if $\omega(G)^T M(T,t(G)) \equiv 0 \pmod{Q(G)}$ in every one of the $40$ columns). Exact Gaussian elimination over the number field $K = \mathbb{Q}[G]/(Q)$ gives:

| Matrix at $p(\gamma)$ | $\mathrm{rank}_K$ | $\dim \ker_L$ | Primitive $\mathbb{Z}[G]$ stress exact mod $Q$ | Nonzero entries mod $Q$ |
| :--- | :---: | :---: | :---: | :---: |
| $R(T,p(\gamma))$ (bar-and-joint) | $29$ | $1$ | yes, on all $40$ columns | $30/30$ |
| $P_4(T,t(\gamma))$ (polynomial / hyperconn.) | $29$ | $1$ | yes, on all $40$ columns | $30/30$ |
| $C_4(T,q(\gamma))$ (cofactor) | $29$ | $1$ | yes, on all $40$ columns | $30/30$ |

For the bar-and-joint matrix, the primitive stress vector $\omega_R(G) = (\omega_0(G),\ldots,\omega_{29}(G)) \in \mathbb{Z}[G]^{30}$ has degree $\le 4$ entries with integer coefficients (explicit table in Appendix A) and satisfies the exact polynomial identity

```math
\omega_R(G)^T R(T,p(G)) \equiv 0 \pmod{Q(G)} \qquad\text{in every one of the }40\text{ columns,}
```

and every one of $\omega_0,\ldots,\omega_{29}$ is a nonzero polynomial of degree $\le 4$ (hence remains nonzero in $K = \mathbb{Q}[G]/(Q)$, since $\deg Q = 5$). All $30$ entries of $\omega_R(\gamma)$ are therefore nonzero.

**Lean 4 kernel verification.** The standalone file `lean/CrespoSantosCounterexample.lean` (zero Mathlib, zero `native_decide`) represents each degree $\le 4$ polynomial as a 5-tuple `P5 := (c0,c1,c2,c3,c4)` of `Int`s, implements exact multiplication modulo $Q$ via the integer relation $12 G^5 = 244 G^4 + 905 G^3 + 1134 G^2 + 594 G + 108$, and proves by `decide`:

- `self_stress_orthogonal`: all $40$ column sums `colSum c` are identically zero mod $Q(G)$;
- `stress_entries_nontrivial`: all $30$ stress entries are nonzero;
- `stress_primitive`: the gcd of all $150$ integer coefficients is $1$;
- `stress_rank_drop_certificate`: both facts together;
- `planted_error_detected`: perturbing one stress coefficient by $+1$ is detected (column $0$ becomes nonzero).

Because `decide` is kernel reduction in Lean 4, this is an independent machine-checked proof of $\omega_R(\gamma)^T R(T,p(\gamma)) = 0$. The same file also kernel-verifies the $2$-triangulation axioms, $Q(23) < 0 < Q(24)$, the sign pattern of $Q$, and strict monotonicity of $t_0,\ldots,t_9$ for all $G > 0$.

### 2.3 Circuit and rank-drop conclusion

Since $Q$ is irreducible over $\mathbb{Q}$ with root $\gamma$, evaluation at $G = \gamma$ maps the classes of $\omega_0,\ldots,\omega_{29}$ to a nonzero vector $\omega_R(\gamma) \in \mathbb{R}^{30}$ with

```math
\omega_R(\gamma)^T R(T,p(\gamma)) = 0.
```

Thus the $30$ rows of $R(T,p(\gamma))$ are linearly dependent, so $\mathrm{rank}\,R(T,p(\gamma)) \le 29 < 30 = 4\cdot 10 - 10$. Exact elimination over $K$ (independently confirmed by $65$-digit SVD below) gives the exact value $29$.

Because $\dim \ker_L = 1$ and all $30$ entries of the unique self-stress are nonzero mod $Q$, **every** proper subset of rows of $T$ is independent: $T$ is a **circuit** of the bar-and-joint rigidity matroid at $p(\gamma)$. In particular, $T$ is not a basis, so it is not isostatic at $p(\gamma)$, refuting Conjecture `conj:rigid-k=2`. The same conclusion holds for $P_4$ and $C_4$.

---

## 3. Proof B — Zero-algebraic-field IVT proof

This proof uses only exact integer arithmetic and the Intermediate Value Theorem for a real polynomial; no number field is needed to establish a counterexample.

### 3.1 Pinning preserves rank for all $G > 0$

The bar-and-joint rigidity matrix $R(T,p(G))$ has a $10$-dimensional right kernel spanned by the infinitesimal Euclidean motions of $\mathbb{R}^4$ ($4$ translations plus $6$ rotations, as $R(T,p) B_{\mathrm{rigid}} = 0$ identically). Delete the $10$ columns

```math
\text{pinned columns} = \{0,1,2,3,\ 4,5,6,\ 8,9,\ 12\}
```

(the $4$ coordinates of vertex $0$, the first $3$ coordinates of vertex $1$, the first $2$ coordinates of vertex $2$, and the first coordinate of vertex $3$ in $0$-based indexing). Restricting the Euclidean motion basis to these $10$ columns gives a $10\times 10$ matrix $B_{\mathrm{pin}}(G)$ whose exact determinant is

```math
\det B_{\mathrm{pin}}(G) = 15\,G^2 (G+1)^3 (G+2)(G+4)(3G+7)(7G^2 + 34G + 44).
```

For every $G > 0$ all six factors are strictly positive: $G^2>0$, $(G+1)^3>0$, $G+2>0$, $G+4>0$, $3G+7>0$, $7G^2+34G+44>0$. Hence the rigid-motion space projects isomorphically onto the pinned coordinates, and the remaining $30 \times 30$ matrix $\widetilde{R}(T,G)$ (obtained by deleting the $10$ pinned columns) satisfies

```math
\mathrm{rank}\,R(T,p(G)) = 30 \iff \det \widetilde{R}(T,G) \ne 0
\qquad\text{for every } G > 0.
```

### 3.2 Exact Bareiss sign flip and the IVT

Evaluate the entries of $\widetilde{R}(T,G)$ exactly in $\mathbb{Z}$ at integer $G$ and compute $\det \widetilde{R}(T,G)$ by fraction-free Bareiss elimination (exact integer arithmetic, no rounding). The results are:

| $G$ | sign of $\det \widetilde{R}(T,G)$ | number of decimal digits |
| ---: | :---: | ---: |
| $1$ | negative | $32$ |
| $20$ | negative | $91$ |
| $23$ | negative | $94$ |
| $24$ | positive | $95$ |
| $30$ | positive | $101$ |
| $50$ | positive | $115$ |

In particular, the exact values at the adjacent bracket points are

```math
\begin{aligned}
\det \widetilde{R}(T,23) &= -2491508837993061846724995459909225514046788419430851059740287651656691785662464000000000000000 < 0,\\
\det \widetilde{R}(T,24) &= 12348477460548070504433588038008235604133427734375000000000000000000000000000000000000000000000 > 0.
\end{aligned}
```

The matrix entries of $\widetilde{R}(T,G)$ are polynomials in $G$, so $G \mapsto \det \widetilde{R}(T,G)$ is a real polynomial (hence continuous). By the Intermediate Value Theorem, there exists $\gamma_{\mathrm{IVT}} \in (23,24)$ such that

```math
\det \widetilde{R}(T,\gamma_{\mathrm{IVT}}) = 0.
```

At this $G > 0$, pinning preserves rank, so $\mathrm{rank}\,R(T,p(\gamma_{\mathrm{IVT}})) \le 29 < 30$. This refutes Conjecture `conj:rigid-k=2` with **zero algebraic number fields**: only exact integer Bareiss determinants and sign-change continuity.

The exact algebraic calculation identifies the positive root of $Q$: $D_R(G) = \det \widetilde{R}(T,G)$ is divisible by $Q(G)$ in $\mathbb{Z}[G]$, and the quotient has no positive real roots, so the unique positive real zero of $D_R$ is precisely the $\gamma \in (23,24)$ of Section 1.1 (and the exact self-stress of Section 2 lives at this same $\gamma$).

### 3.3 $65$-digit SVD cross-check at $p(\gamma)$

As an independent numerical sanity check (not used for the proof), `mpmath` SVD at $65$ decimal digits on the raw and row-normalized $30\times 40$ matrix $R(T,p(\gamma))$ gives:

| Matrix | $\sigma_1$ | $\sigma_{29}$ | $\sigma_{30}$ |
| :--- | :---: | :---: | :---: |
| raw $R(T,p(\gamma))$ | $2.3623753 \times 10^{8}$ | $9.4786482 \times 10^{-3}$ | $7.3109334 \times 10^{-60}$ |
| row-normalized $R(T,p(\gamma))$ | $2.1393113$ | $3.5784479 \times 10^{-10}$ | $2.131829 \times 10^{-67}$ |

For the raw matrix the gap ratio is $\sigma_{30}/\sigma_{29} = 7.7130548 \times 10^{-58}$, confirming numerically a true rank-29 matrix with no near-30th singular value.

---

## 4. Scope: what is and is not refuted

**What is refuted.**

- **Conjecture `conj:rigid-k=2`** of Crespo Ruiz & Santos (stated verbatim: *"2-triangulations of the n-gon are isostatic (that is, bases) in the bar-and-joint rigidity matroid of arbitrary (distinct) points along the moment curve in dimension 4"*) is **false**, already at $n = 10$. Our $T$ is not isostatic at the distinct ordered moment-curve points $t_0(\gamma) < \cdots < t_9(\gamma)$; in fact it is a circuit of rank $29 < 30$.
- Consequently, the hypothesis of the conditional **Theorem `thm:fan-k=2`** (if Conjecture `conj:rigid-k=2` holds, then every choice of $n$ distinct points along the moment curve in $\mathbb{R}^4$ realizes the $2$-multiassociahedron as a complete simplicial fan) **fails at $n = 10$**, so that theorem's proof mechanism cannot be invoked to conclude fan realization for arbitrary positions; specifically, it cannot be applied at $p(\gamma)$.

**What is NOT refuted.**

- **Theorem `thm:rigid`** (generic isostaticity of $2$-triangulations on the moment curve in $\mathbb{R}^4$, already proved in the paper) is untouched: our $T$ is generically isostatic. Indeed, at $G = 1$ (standard positions $t = 1,2,\ldots,10$), at $G = 23$, and at $G = 24$, the matrix $R(T,p(G))$ has full rank $30$, and a valid adjacent flip of $T$ also has full rank $30$ at $\gamma$. The rank drop occurs only at the special algebraic parameter $\gamma$.
- **Conjecture `conj:rigid`** (generic isostaticity of $k$-triangulations for general $k$ along the moment curve in $\mathbb{R}^{2k}$, still open) is untouched.
- **Existence of polytopal realizations** (and the paper's Conjecture `conj:polytope` / questions about whether *some* choice of positions realizes the multiassociahedron) is untouched: we only disprove the *arbitrary-position* universal rigidity assertion, not the existence of good positions.

---

## 5. Verification and Red-Beam controls

Run `bash verify/replay.sh` from the repository root; it exits $0$ iff every check passes. The exact Python verifier `verify/verify_crespo.py` (SymPy `ZZ`/`QQ`, no imports from any private directory) runs in about $3.4$ seconds and checks:

1. **$2$-triangulation:** $30$ edges, valid endpoints, all cyclic length-1 and length-2 edges present, zero $3$-crossings among all $\binom{30}{3}=4{,}060$ triples, all $15$ non-edges blocked by a $3$-crossing, six $2$-stars.
2. **Quintic:** $Q$ irreducible over $\mathbb{Q}$; Sturm counts $3$ real roots and unique positive real root in $(23,24)$; $Q(23) < 0 < Q(24)$; gaps $1, G, 1, G, \ldots$ strictly positive for $G > 0$.
3. **Exact rank and self-stress on $R, P_4, C_4$:** each rank is $29$, left kernel dimension $1$, primitive integer stress in $\mathbb{Z}[G]^{30}$ satisfies $\omega^T M \equiv 0 \pmod{Q}$ on all $40$ columns, and all $30/30$ stress entries are nonzero mod $Q$.
4. **Pinning and zero-field IVT:** exact pinning determinant factorization; exact Bareiss determinants at $G = 1,20,23,24,30,50$ with $\det \widetilde{R}(T,23) < 0 < \det \widetilde{R}(T,24)$.
5. **$65$-digit SVD:** raw and row-normalized singular values as in the table above.
6. **Consistency with Lean:** the $30$-entry stress table in `lean/CrespoSantosCounterexample.lean` equals the primitive $R$-stress computed by the verifier entry-by-entry, and satisfies $\omega^T R \equiv 0 \pmod{Q}$.

### Red-Beam controls ($7/7$ passed)

1. **Positive control at $G = 1$ (standard positions $t = 1,\ldots,10$):** $\mathrm{rank}_{\mathbb{Q}} R(T,p(1)) = 30$.
2. **Invalid swap $(0,3) \to (0,4)$:** creates $6$ $3$-crossings, so it is rejected as a $2$-triangulation.
3. **Valid flip $(0,3) \to (2,9)$:** produces a valid adjacent $2$-triangulation $T'$ with $\mathrm{rank}_K R(T',p(\gamma)) = 30$ (full rank at $\gamma$).
4. **Planted stress error:** replacing $\omega_R[0]$ by $\omega_R[0] + 1$ fails $\omega^T R \equiv 0 \pmod{Q}$ (verifier returns false; Lean `planted_error_detected` returns false for column $0$).
5. **Perturbed quintic ($-244 \to -243$):** rank $R(T,p)$ over $\mathbb{Q}[G]/(Q_{\mathrm{pert}})$ is $30$ (no rank drop).
6. **Greedy/fan 2-triangulation:** the greedy/fan 2-triangulation is valid and has exact rank $30$ at $\gamma$.
7. **Edge deletion and bracket points:** deleting one edge from $T$ fails the $2$-triangulation check; at $G = 23$ and $G = 24$ individually, $\mathrm{rank}_{\mathbb{Q}} R(T,p(G)) = 30$ (the rank drop occurs only at the root $\gamma$, not at the integer bracket points).

---

## Appendix A — Exact primitive bar-and-joint self-stress $\omega_R(G) \in \mathbb{Z}[G]^{30}$

Each entry lists the five coefficients $(c_0,c_1,c_2,c_3,c_4)$ of $\omega_e(G) = \sum_{k=0}^4 c_k G^k$ in the edge order of Section 1.3. The vector is primitive ($\gcd$ of all coefficients is $1$), and every entry is nonzero modulo $Q(G)$.

```math
  e_{0}=(0,1):  (24358997376, 0, 0, 0, 0)
  e_{1}=(0,2):  (75259800000, 350642067552, 494316461856, 179767230720, -8496238464)
  e_{2}=(0,3):  (-853496878608, -2654353068480, -2704900213032, -826530626912, 39913384416)
  e_{3}=(0,6):  (1019800393920, 3268182631392, 3280262270208, 975482315136, -47273006592)
  e_{4}=(0,8):  (-242047011024, -863910072144, -956929147608, -308606534880, 14798357280)
  e_{5}=(0,9):  (-439667149824, -2074977527616, -2969019449760, -1302398020224, 60427043712)
  e_{6}=(1,2):  (867467990592, 3015629352288, 3165472800000, 994900620672, -47868516864)
  e_{7}=(1,3):  (19021443186816, 53891679985920, 50173078368000, 14550968495616, -707769796608)
  e_{8}=(1,5):  (6658555796928, 22095511728192, 23740882769856, 7842019831296, -375028432128)
  e_{9}=(1,6):  (-24216879985326, -74098447598952, -74297937728343, -23144201926692, 1115046961812)
  e_{10}=(1,9):  (-242047011024, -863910072144, -956929147608, -308606534880, 14798357280)
  e_{11}=(2,3):  (78681794688, 372900358656, 728026268256, 352096907904, -16188246144)
  e_{12}=(2,4):  (-867467990592, -3015629352288, -3165472800000, -994900620672, 47868516864)
  e_{13}=(2,5):  (-75259800000, -350642067552, -494316461856, -179767230720, 8496238464)
  e_{14}=(3,4):  (-26640668710656, -80314058057184, -79737254300256, -24666523940352, 1189477763712)
  e_{15}=(3,5):  (26364800766528, 75168483681312, 70891851962400, 20937514515456, -1015912791936)
  e_{16}=(3,8):  (-24216879985326, -74098447598952, -74297937728343, -23144201926692, 1115046961812)
  e_{17}=(3,9):  (1019800393920, 3268182631392, 3280262270208, 975482315136, -47273006592)
  e_{18}=(4,5):  (-13445483466240, -40545066550464, -39878548368288, -12179629564032, 588301386624)
  e_{19}=(4,6):  (26364800766528, 75168483681312, 70891851962400, 20937514515456, -1015912791936)
  e_{20}=(4,7):  (-75259800000, -350642067552, -494316461856, -179767230720, 8496238464)
  e_{21}=(4,8):  (6658555796928, 22095511728192, 23740882769856, 7842019831296, -375028432128)
  e_{22}=(5,6):  (-26640668710656, -80314058057184, -79737254300256, -24666523940352, 1189477763712)
  e_{23}=(5,7):  (-867467990592, -3015629352288, -3165472800000, -994900620672, 47868516864)
  e_{24}=(6,7):  (78681794688, 372900358656, 728026268256, 352096907904, -16188246144)
  e_{25}=(6,8):  (19021443186816, 53891679985920, 50173078368000, 14550968495616, -707769796608)
  e_{26}=(6,9):  (-853496878608, -2654353068480, -2704900213032, -826530626912, 39913384416)
  e_{27}=(7,8):  (867467990592, 3015629352288, 3165472800000, 994900620672, -47868516864)
  e_{28}=(7,9):  (75259800000, 350642067552, 494316461856, 179767230720, -8496238464)
  e_{29}=(8,9):  (24358997376, 0, 0, 0, 0)
```

The exact primitive stresses $\omega_{P_4}(G)$ and $\omega_{C_4}(G)$ on the $P_4$ and $C_4$ matrices are computed and verified on all $40$ columns by `verify/verify_crespo.py` (all $30/30$ entries nonzero in each case).

---

## Appendix B — Relation to the frozen definition and isostaticity criterion

By the paper's Section `sec:rigidity` (Eq. `\eqref{R}` and Eq. `\eqref{eq:rank}`), for $n = 10$ distinct points on the moment curve in $\mathbb{R}^4$ the full rigidity matroid has rank $dn - \binom{d+1}{2} = 4\cdot 10 - 10 = 30$. A graph with $30$ edges is *isostatic* at $p$ iff its rigidity matrix has rank $30$. Our exact computations give rank $29$ at $p(\gamma)$, so $T$ is dependent and not isostatic. The verification uses the exact sign convention $p_i - p_j$ in block $i$, $p_j - p_i$ in block $j$ matching `src/associahedron.tex`; changing row scalings or global signs preserves the rank and the vanishing of $\omega^T R$.
