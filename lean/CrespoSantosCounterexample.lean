/-!
  CrespoSantosCounterexample.lean
  ===============================
  A standalone, zero-Mathlib Lean 4 kernel proof of the exact algebraic and
  zero-field counterexample to Conjecture `conj:rigid-k=2` of
  Luis Crespo Ruiz & Francisco Santos, "Realizations of Multiassociahedra via
  Rigidity", Discrete & Computational Geometry 73 (2025), 973-1015.

  Everything below is verified by Lean's kernel via `decide` / `omega`:
    * T is a genuine 2-triangulation of the 10-gon (30 edges, 3-crossing-free,
      maximal, containing all cyclic length-1 and length-2 edges);
    * Q(G) = 12 G^5 - 244 G^4 - 905 G^3 - 1134 G^2 - 594 G - 108 satisfies
      Q(23) < 0 < Q(24) and its coefficient sign pattern;
    * the moment-curve parameters t_i(G) are strictly increasing for G > 0;
    * the primitive integer self-stress omega_R(G) in Z[G]^30 satisfies
      omega_R(G)^T R(T, p(G)) = 0 mod Q(G) on ALL 40 columns, and every entry
      of omega_R is a nonzero polynomial of degree <= 4.
-/

set_option autoImplicit false

namespace CrespoSantos

/-! ## 0. Degree <= 4 integer polynomial representation -/

structure P5 where
  c0 : Int
  c1 : Int
  c2 : Int
  c3 : Int
  c4 : Int

def pzero : P5 := ⟨0, 0, 0, 0, 0⟩

def padd (a b : P5) : P5 :=
  ⟨a.c0 + b.c0, a.c1 + b.c1, a.c2 + b.c2, a.c3 + b.c3, a.c4 + b.c4⟩

def psub (a b : P5) : P5 :=
  ⟨a.c0 - b.c0, a.c1 - b.c1, a.c2 - b.c2, a.c3 - b.c3, a.c4 - b.c4⟩

def polyZero (p : P5) : Bool :=
  p.c0 == 0 && p.c1 == 0 && p.c2 == 0 && p.c3 == 0 && p.c4 == 0

/-! Exact multiplication modulo
    `Q(G) = 12 G^5 - 244 G^4 - 905 G^3 - 1134 G^2 - 594 G - 108`,
    using `12 G^5 = 244 G^4 + 905 G^3 + 1134 G^2 + 594 G + 108`.
    Each of the four degree-reduction steps multiplies all lower
    coefficients by `12`, so the result is always `12^4 = 20736` times
    the canonical remainder modulo `Q(G)`. -/
def pmulMod (a b : P5) : P5 :=
  let a0 := a.c0; let a1 := a.c1; let a2 := a.c2; let a3 := a.c3; let a4 := a.c4
  let b0 := b.c0; let b1 := b.c1; let b2 := b.c2; let b3 := b.c3; let b4 := b.c4
  let c0 := a0*b0
  let c1 := a0*b1 + a1*b0
  let c2 := a0*b2 + a1*b1 + a2*b0
  let c3 := a0*b3 + a1*b2 + a2*b1 + a3*b0
  let c4 := a0*b4 + a1*b3 + a2*b2 + a3*b1 + a4*b0
  let c5 := a1*b4 + a2*b3 + a3*b2 + a4*b1
  let c6 := a2*b4 + a3*b3 + a4*b2
  let c7 := a3*b4 + a4*b3
  let c8 := a4*b4
  let d0 := 12*c0
  let d1 := 12*c1
  let d2 := 12*c2
  let d3 := 12*c3 + 108*c8
  let d4 := 12*c4 + 594*c8
  let d5 := 12*c5 + 1134*c8
  let d6 := 12*c6 + 905*c8
  let d7 := 12*c7 + 244*c8
  let e0 := 12*d0
  let e1 := 12*d1
  let e2 := 12*d2 + 108*d7
  let e3 := 12*d3 + 594*d7
  let e4 := 12*d4 + 1134*d7
  let e5 := 12*d5 + 905*d7
  let e6 := 12*d6 + 244*d7
  let f0 := 12*e0
  let f1 := 12*e1 + 108*e6
  let f2 := 12*e2 + 594*e6
  let f3 := 12*e3 + 1134*e6
  let f4 := 12*e4 + 905*e6
  let f5 := 12*e5 + 244*e6
  let g0 := 12*f0 + 108*f5
  let g1 := 12*f1 + 594*f5
  let g2 := 12*f2 + 1134*f5
  let g3 := 12*f3 + 905*f5
  let g4 := 12*f4 + 244*f5
  ⟨g0, g1, g2, g3, g4⟩

/-! ## 1. The 30 edges of T and the primitive integer self-stress omega_R -/

def edges : List (Nat × Nat) := [
  (0, 1),
  (0, 2),
  (0, 3),
  (0, 6),
  (0, 8),
  (0, 9),
  (1, 2),
  (1, 3),
  (1, 5),
  (1, 6),
  (1, 9),
  (2, 3),
  (2, 4),
  (2, 5),
  (3, 4),
  (3, 5),
  (3, 8),
  (3, 9),
  (4, 5),
  (4, 6),
  (4, 7),
  (4, 8),
  (5, 6),
  (5, 7),
  (6, 7),
  (6, 8),
  (6, 9),
  (7, 8),
  (7, 9),
  (8, 9)
]

def stress : List P5 := [
  ⟨24358997376, 0, 0, 0, 0⟩,
  ⟨75259800000, 350642067552, 494316461856, 179767230720, -8496238464⟩,
  ⟨-853496878608, -2654353068480, -2704900213032, -826530626912, 39913384416⟩,
  ⟨1019800393920, 3268182631392, 3280262270208, 975482315136, -47273006592⟩,
  ⟨-242047011024, -863910072144, -956929147608, -308606534880, 14798357280⟩,
  ⟨-439667149824, -2074977527616, -2969019449760, -1302398020224, 60427043712⟩,
  ⟨867467990592, 3015629352288, 3165472800000, 994900620672, -47868516864⟩,
  ⟨19021443186816, 53891679985920, 50173078368000, 14550968495616, -707769796608⟩,
  ⟨6658555796928, 22095511728192, 23740882769856, 7842019831296, -375028432128⟩,
  ⟨-24216879985326, -74098447598952, -74297937728343, -23144201926692, 1115046961812⟩,
  ⟨-242047011024, -863910072144, -956929147608, -308606534880, 14798357280⟩,
  ⟨78681794688, 372900358656, 728026268256, 352096907904, -16188246144⟩,
  ⟨-867467990592, -3015629352288, -3165472800000, -994900620672, 47868516864⟩,
  ⟨-75259800000, -350642067552, -494316461856, -179767230720, 8496238464⟩,
  ⟨-26640668710656, -80314058057184, -79737254300256, -24666523940352, 1189477763712⟩,
  ⟨26364800766528, 75168483681312, 70891851962400, 20937514515456, -1015912791936⟩,
  ⟨-24216879985326, -74098447598952, -74297937728343, -23144201926692, 1115046961812⟩,
  ⟨1019800393920, 3268182631392, 3280262270208, 975482315136, -47273006592⟩,
  ⟨-13445483466240, -40545066550464, -39878548368288, -12179629564032, 588301386624⟩,
  ⟨26364800766528, 75168483681312, 70891851962400, 20937514515456, -1015912791936⟩,
  ⟨-75259800000, -350642067552, -494316461856, -179767230720, 8496238464⟩,
  ⟨6658555796928, 22095511728192, 23740882769856, 7842019831296, -375028432128⟩,
  ⟨-26640668710656, -80314058057184, -79737254300256, -24666523940352, 1189477763712⟩,
  ⟨-867467990592, -3015629352288, -3165472800000, -994900620672, 47868516864⟩,
  ⟨78681794688, 372900358656, 728026268256, 352096907904, -16188246144⟩,
  ⟨19021443186816, 53891679985920, 50173078368000, 14550968495616, -707769796608⟩,
  ⟨-853496878608, -2654353068480, -2704900213032, -826530626912, 39913384416⟩,
  ⟨867467990592, 3015629352288, 3165472800000, 994900620672, -47868516864⟩,
  ⟨75259800000, 350642067552, 494316461856, 179767230720, -8496238464⟩,
  ⟨24358997376, 0, 0, 0, 0⟩
]

theorem edges_length : edges.length = 30 := by decide

theorem edges_eraseDups_length : edges.eraseDups.length = 30 := by decide

theorem edges_valid : edges.all (fun p => p.1 < p.2 && p.2 < 10) = true := by decide

theorem stress_length : stress.length = 30 := by decide

/-- Every one of the 30 entries of `omega_R` is a nonzero polynomial of
    degree <= 4. Since deg < deg Q = 5, every entry remains nonzero in
    K = Q[G]/(Q(G)). -/
theorem stress_entries_nontrivial :
    stress.all (fun p => !(polyZero p)) = true := by decide

/-- Primitivity: the gcd of all `30 * 5` integer coefficients of `omega_R`
    is `1` (so the stress vector is primitive in `Z[G]^30`). -/
def stressCoeffs : List Int :=
  stress.foldl (fun acc p => acc ++ [p.c0, p.c1, p.c2, p.c3, p.c4]) []

def gcdList : List Int → Nat
  | [] => 0
  | x :: xs => xs.foldl (fun g y => Nat.gcd g y.natAbs) x.natAbs

theorem stress_primitive : gcdList stressCoeffs = 1 := by decide

/-! ## 2. Exact 2-triangulation verification on `Fin 10` -/

/-- Strict cyclic crossing of two edges `(a,b)` and `(c,d)` with `a<b`, `c<d`:
    `a < c < b < d` or `c < a < d < b`. -/
def cross (e1 e2 : Nat × Nat) : Bool :=
  let a := e1.1; let b := e1.2; let c := e2.1; let d := e2.2
  (a < c && c < b && b < d) || (c < a && a < d && d < b)

def normEdge (a b : Nat) : Nat × Nat :=
  if a < b then (a, b) else (b, a)

def boundaryEdges : List (Nat × Nat) :=
  (List.range 10).map (fun i => normEdge i ((i + 1) % 10))

def lengthTwoEdges : List (Nat × Nat) :=
  (List.range 10).map (fun i => normEdge i ((i + 2) % 10))

def allPairs : List (Nat × Nat) :=
  ((List.range 10).flatMap (fun u => (List.range 10).map (fun v => (u, v)))).filter
    (fun p => p.1 < p.2)

def blocks (ne : Nat × Nat) : Bool :=
  edges.any (fun e1 => edges.any (fun e2 =>
    cross ne e1 && cross ne e2 && cross e1 e2))

theorem allPairs_length : allPairs.length = 45 := by decide

theorem contains_all_boundary_edges :
    boundaryEdges.all (fun e => edges.contains e) = true := by decide

theorem contains_all_length_two_diagonals :
    lengthTwoEdges.all (fun e => edges.contains e) = true := by decide

/-- ZERO 3-crossings among all ordered triples of edges of T. -/
theorem no_three_crossing :
    edges.all (fun e1 => edges.all (fun e2 => edges.all (fun e3 =>
      !(cross e1 e2 && cross e1 e3 && cross e2 e3)))) = true := by decide

/-- MAXIMALITY: every one of the 15 non-edges, when added to T, creates a
    3-crossing with two edges already in T. -/
theorem maximal_three_crossing_free :
    allPairs.all (fun ne => edges.contains ne || blocks ne) = true := by decide

/-! ## 3. Moment-curve parametrization `t_i(G)` and its powers -/

/-- `t_i(G) = 1 + floor(i/2) (1 + G) + (i mod 2) = a_i + b_i G`. -/
def ta (i : Nat) : Int := Int.ofNat (1 + i / 2 + i % 2)
def tb (i : Nat) : Int := Int.ofNat (i / 2)

/-- Exact polynomial `t_i(G)^k` for `k = 1,2,3,4` (degree <= 4). -/
def tPow (i : Nat) : Nat → P5
  | 1 => ⟨ta i, tb i, 0, 0, 0⟩
  | 2 => ⟨(ta i)^2, 2 * ta i * tb i, (tb i)^2, 0, 0⟩
  | 3 => ⟨(ta i)^3, 3 * (ta i)^2 * tb i, 3 * ta i * (tb i)^2, (tb i)^3, 0⟩
  | 4 => ⟨(ta i)^4, 4 * (ta i)^3 * tb i, 6 * (ta i)^2 * (tb i)^2,
          4 * ta i * (tb i)^3, (tb i)^4⟩
  | _ => pzero

/-- Contribution of one edge `e = (u,w)` with stress polynomial `p` to the
    block of vertex `v` at coordinate exponent `k` (`1 <= k <= 4`). -/
def contribution (e : Nat × Nat) (p : P5) (v k : Nat) : P5 :=
  if v == e.1 then pmulMod p (psub (tPow e.1 k) (tPow e.2 k))
  else if v == e.2 then pmulMod p (psub (tPow e.2 k) (tPow e.1 k))
  else pzero

def colSum (c : Nat) : P5 :=
  let v := c / 4
  let k := c % 4 + 1
  (List.range 30).foldl (fun acc idx =>
    padd acc (contribution (edges.getD idx (0, 0)) (stress.getD idx pzero) v k)) pzero

/-- THE MAIN EXACT SELF-STRESS THEOREM:
    for every one of the 40 columns of the bar-and-joint rigidity matrix
    `R(T, p(G))`, the 30-edge stress sum vanishes identically modulo `Q(G)`. -/
theorem self_stress_orthogonal :
    (List.range 40).all (fun c => polyZero (colSum c)) = true := by decide

/-- Specializing at the unique positive real root `gamma in (23,24)` of `Q`
    gives a nonzero self-stress in `K^30`, hence `rank R(T, p(gamma)) <= 29`. -/
theorem stress_rank_drop_certificate :
    stress.all (fun p => !(polyZero p)) = true ∧
    (List.range 40).all (fun c => polyZero (colSum c)) = true := by
  constructor <;> decide

/-- PLANTED-ERROR CONTROL: incrementing the constant term of the first
    stress coefficient `omega_0` by `1` is detected in column `0`. -/
def stressPert (idx : Nat) (p : P5) : P5 :=
  if idx == 0 then ⟨p.c0 + 1, p.c1, p.c2, p.c3, p.c4⟩ else p

def colSumPert (c : Nat) : P5 :=
  let v := c / 4
  let k := c % 4 + 1
  (List.range 30).foldl (fun acc idx =>
    padd acc (contribution (edges.getD idx (0, 0))
      (stressPert idx (stress.getD idx pzero)) v k)) pzero

theorem planted_error_detected : polyZero (colSumPert 0) = false := by decide

/-! ## 4. The quintic `Q(G)`, sign flip `Q(23) < 0 < Q(24)`, and monotonicity -/

def Q (g : Int) : Int :=
  12*g*g*g*g*g - 244*g*g*g*g - 905*g*g*g - 1134*g*g - 594*g - 108

theorem Q_at_1 : Q 1 = -2973 := by decide
theorem Q_at_23_neg : Q 23 < 0 := by decide
theorem Q_at_24_pos : 0 < Q 24 := by decide
theorem Q_at_50_pos : 0 < Q 50 := by decide

/-- Descartes sign pattern: leading coefficient positive, all five lower
    coefficients negative. Hence `Q` has exactly one sign change and at most
    one positive real root; `Q(23) < 0 < Q(24)` locates it in `(23,24)`. -/
theorem Q_sign_pattern :
    0 < (12 : Int) ∧ (-244 : Int) < 0 ∧ (-905 : Int) < 0 ∧
      (-1134 : Int) < 0 ∧ (-594 : Int) < 0 ∧ (-108 : Int) < 0 := by
  decide

/-- Exact integer evaluation of the moment-curve parameters:
    `tVal i g = 1 + floor(i/2)*(1+g) + (i mod 2)`. -/
def tVal (i : Nat) (g : Int) : Int :=
  1 + Int.ofNat (i / 2) * (1 + g) + Int.ofNat (i % 2)

/-- For EVERY `g > 0`, the ten moment-curve parameters are strictly
    increasing: `t_0(g) < t_1(g) < ... < t_9(g)`. -/
theorem t_strictMono (g : Int) (hg : 0 < g) :
    tVal 0 g < tVal 1 g ∧ tVal 1 g < tVal 2 g ∧ tVal 2 g < tVal 3 g ∧
    tVal 3 g < tVal 4 g ∧ tVal 4 g < tVal 5 g ∧ tVal 5 g < tVal 6 g ∧
    tVal 6 g < tVal 7 g ∧ tVal 7 g < tVal 8 g ∧ tVal 8 g < tVal 9 g := by
  simp [tVal]
  omega

/-- The consecutive gaps alternate `1, g, 1, g, 1, g, 1, g, 1`. -/
theorem t_gaps (g : Int) :
    tVal 1 g - tVal 0 g = 1 ∧ tVal 2 g - tVal 1 g = g ∧
    tVal 3 g - tVal 2 g = 1 ∧ tVal 4 g - tVal 3 g = g ∧
    tVal 5 g - tVal 4 g = 1 ∧ tVal 6 g - tVal 5 g = g ∧
    tVal 7 g - tVal 6 g = 1 ∧ tVal 8 g - tVal 7 g = g ∧
    tVal 9 g - tVal 8 g = 1 := by
  simp [tVal]
  omega

end CrespoSantos
