# exact_links — exact computation and certification of s̃c(L, k)

Independent implementation of the complete reduced refinement s̃c(L, k) of
Definition A in `~/spc4-lab/paper/sections/prelim.tex` (§2.2–2.3), run on
`inputs_links.txt`, with certificates that a separate checker
(`check_link_cert.py`, standard library only) verifies with exact integer,
mod-2 and mod-2^k arithmetic.  No file under `tools/links`, `independent`,
`runs`, `tools/KnotJob_links`, `tools/linkfix_phase1`, `DIARY.md`, `GUIDE.md`,
`REVIEW_*`, `VERIFY*` was opened, and no values were looked up on the web.

## Quick start

```
PY=~/spc4-lab/venv/bin/python          # needs snappy/spherogram, python-flint (installed into the venv)
$PY run_inputs.py                       # all 28 inputs -> certs/*.json, results.json (~1 min)
$PY check_link_cert.py certs/*.json     # independent checker (stdlib only, ~5 s)
$PY validate_knots.py 6                 # validation 2 (knots vs thm9_small_pairs.csv)
$PY validate_homology.py 8              # validation 1 (homology vs KnotJob) + KnotJob s
$PY validate_diagrams.py 12 4           # validation 3 (random Reidemeister moves, <= 13 crossings)
EXL_MAXN=14 EXL_STEPS=1,6 EXL_OUT=diagram_independence_11x.json \
EXL_ONLY=X01,X02,X04,X05,X14,X15,X16,X20,X21,X24,X25,X27 $PY validate_diagrams.py 12 3   # 11-crossing inputs
$PY validate_robustness.py 12           # basepoints, type Y, Viro flip, mirror conventions, sanity (validation 4)
```

## Results

All 28 certificates: **ACCEPTED** by `check_link_cert.py` (log: `validation/checker_all.log`).
`q*` = largest q satisfying condition (i) (over Z); `s` = KnotJob `-s0` on the same diagram.

| input | s̃c | q* | (ii) at q* | s (KnotJob) | crossings | components | base comp. | checker | time (s) |
|---|---|---|---|---|---|---|---|---|---|
| X01 | -4 | -2 | no | -2 | 11 | 3 | 0 | ACCEPTED | 0.8 |
| X02 | -4 | -2 | no | -2 | 11 | 3 | 2 | ACCEPTED | 1.2 |
| X03 | 0 | 2 | no | 2 | 9 | 3 | 0 | ACCEPTED | 0.2 |
| X04 | -8 | -8 | yes | -8 | 11 | 3 | 2 | ACCEPTED | 0.5 |
| X05 | -8 | -8 | yes | -8 | 11 | 3 | 1 | ACCEPTED | 0.6 |
| X06 | 0 | 0 | yes | 0 | 6 | 3 | 0 | ACCEPTED | 0.0 |
| X07 | -1 | -1 | yes | -1 | 8 | 2 | 0 | ACCEPTED | 0.0 |
| X08 | 0 | 0 | yes | 0 | 8 | 3 | 0 | ACCEPTED | 0.1 |
| X09 | 5 | 5 | yes | 5 | 7 | 2 | 0 | ACCEPTED | 0.0 |
| X10 | -1 | -1 | yes | -1 | 2 | 2 | 0 | ACCEPTED | 0.0 |
| X11 | 0 | 0 | yes | 0 | 6 | 3 | 0 | ACCEPTED | 0.0 |
| X12 | 3 | 3 | yes | 3 | 4 | 2 | 0 | ACCEPTED | 0.0 |
| X13 | -1 | -1 | yes | -1 | 8 | 2 | 0 | ACCEPTED | 0.0 |
| X14 | -3 | -1 | no | -1 | 11 | 2 | 0 | ACCEPTED | 1.3 |
| X15 | -4 | -2 | no | -2 | 11 | 3 | 0 | ACCEPTED | 1.1 |
| X16 | -8 | -8 | yes | -8 | 11 | 3 | 0 | ACCEPTED | 0.5 |
| X17 | -3 | -3 | yes | -3 | 8 | 4 | 0 | ACCEPTED | 0.1 |
| X18 | -2 | -2 | yes | -2 | 9 | 3 | 0 | ACCEPTED | 0.2 |
| X19 | -2 | 0 | no | 0 | 8 | 3 | 0 | ACCEPTED | 0.0 |
| X20 | -4 | -2 | no | -2 | 11 | 3 | 2 | ACCEPTED | 1.1 |
| X21 | -4 | -2 | no | -2 | 11 | 3 | 0 | ACCEPTED | 1.1 |
| X22 | 1 | 1 | yes | 1 | 8 | 4 | 0 | ACCEPTED | 0.1 |
| X23 | -4 | -2 | no | -2 | 11 | 3 | 2 | ACCEPTED | 1.1 |
| X24 | -4 | -2 | no | -2 | 11 | 3 | 1 | ACCEPTED | 1.1 |
| X25 | 1 | 1 | yes | 1 | 11 | 2 | 0 | ACCEPTED | 1.1 |
| X26 | -2 | -2 | yes | -2 | 6 | 3 | 0 | ACCEPTED | 0.0 |
| X27 | -4 | -2 | no | -2 | 11 | 3 | 1 | ACCEPTED | 1.2 |
| X28 | -4 | -2 | no | -2 | 11 | 3 | 1 | ACCEPTED | 1.1 |

Observations (computed, see `validation/robustness.json`):
* For every input, s̃c is the same for the basepoint on any edge of any component.
* In the 12 inputs with (ii) failing at q* (s̃c = q* − 2) the failure is purely
  integral: lead(z0) lies in the span obtained when *all mod-2* odd cocycles are
  allowed, but not when only reductions of *integral* odd cocycles are allowed
  (a 2-torsion/Bockstein obstruction; correspondingly ko = 2 in all those
  certificates).
* The values for the type-Y edge assignment and for the Viro-flipped diagram
  coincide with the type-X values for all 28 inputs (`results.json`).

## Code

| file | content |
|---|---|
| `exlink/diagram.py` | PD parsing, edge orientation (walk from slot 0 = incoming under-edge; checked against COMPONENTS), crossing signs, planarity (face count n+2) and connectivity, circles of a resolution as cyclic sequences of passages |
| `exlink/complexes.py` | even Bar-Natan complex at h=1 / Khovanov complex, ORS odd complex, face types A/C/X/Y, type-X (or Y) edge assignment, canonical class τ |
| `exlink/reduce.py` | Gaussian elimination of unit entries (filtered: only between equal q) with a replayable log giving F, G, H (GF − id = dH + Hd) on vectors and functionals |
| `exlink/intlin.py` | Smith normal form with transforms (small matrices), integer solve / kernel / mod-2^k row solve, F2 helpers |
| `exlink/sc.py` | s̃c algorithm and certificate construction |
| `exlink/verify.py` | self-check of a certificate inside the main program |
| `exlink/certio.py` | certificate writer (format below) |
| `exlink/homology.py` | integral cohomology of graded complexes (validation) |
| `run_inputs.py` | runs everything for `inputs_links.txt`, calls the checker in a subprocess, writes `results.json` |
| `check_link_cert.py` | independent checker (separate code, stdlib only) |
| `validate_*.py` | validations; outputs in `validation/` |

## Conventions (all as in the certificates' `conventions` field)

* **PD**: `X[a,b,c,d]`, a = incoming under-edge, then counterclockwise; slots 0..3.
  Orientation of all edges from slot 0 (incoming) and the through-strand walk;
  the given COMPONENTS lists must be the cyclic edge orders of this orientation
  (checked for all 28 inputs).  Sign: positive iff the over-strand runs slot 3 → slot 1.
* **Smoothings**: 0-resolution joins slots {0,1},{2,3} (A-smoothing), 1-resolution
  {0,3},{1,2}.  Checked: the oriented resolution is the 0-smoothing exactly at the
  positive crossings.
* **Generators** (I, mask): I = bitmask over crossings, circles of D(I) numbered by
  increasing smallest edge label, mask = circles labelled X (even) / circles in the
  wedge, in increasing order (odd).  h = |I| − n₋, q = #circles − 2|mask| + |I| + n₊ − 2n₋ (+1 reduced).
* **Even complex D̃**: X_p D for A = Z[X]/(X² − X): m(1⊗1)=1, m(1⊗X)=m(X⊗1)=m(X⊗X)=X,
  Δ(1)=1⊗X+X⊗1−1⊗1, Δ(X)=X⊗X; edge sign (−1)^{#1's of I before k}; basis = labellings
  with X on the basepoint circle, F_q D̃ = span of generators of reduced degree ≥ q
  (= F_{q−1}D ∩ X_pD).
* **τ**: oriented resolution, circles labelled e₁ = X, e₂ = 1−X alternately across
  every crossing (both arcs at a crossing lie on different circles; the circle graph
  is checked to be bipartite and connected), e₁ on the basepoint circle; expanded in
  the 1/X basis.  Split diagrams (where Rasmussen's nesting rule would be needed) are
  rejected; all inputs are connected.
* **Odd complex**: ORS exterior algebra; merge = induced algebra map; split
  F(w) = (a₁ − a₂) ∧ w̃ with a₁ the circle through the 1-arc {0,3}, a₂ through {1,2}
  (the 0-arc arrow {0,1}→{2,3} rotated clockwise, as in SSS §2).  Reduced complex
  C̃ = C_o·X = span of the wedges containing the basepoint circle (a subcomplex because
  right multiplication by a_p commutes with merges and splits), q shifted by +1.
  Differential Σ_e (−1)^{ε(e)} F_e with ε a type-X assignment: faces A, X even, C, Y odd.
* **Face types**: A/C by comparing the two composites applied to the empty wedge
  (equal ⇒ C, opposite ⇒ A, both zero ⇒ ladybug).  **Ladybug rule** (X/Y): arrow of the
  0-arc at a crossing from {0,1} (tail) to {2,3} (head); let Δ be the disk of S² − Z
  containing arc A, orient Z as ∂Δ (Δ on the left), walk from the tail of A: type X
  if the tail of B is reached first, Y if its head.  Side of an arc: travelling along
  the smoothing arc from slot s to slot s+1 (counterclockwise successor), the crossing
  centre — hence the surgery arc — is on the left.
* **f**: odd (I,mask) ↔ even (I,mask) mod 2 (checked: the odd differential mod 2
  equals the graded even differential mod 2, for every input).

### Derivation of the ladybug rule (what the sources show)
* SSS `oddkh.tex`, display `diagram:type` (≈ l. 786–860): X = circle with inner chord
  from angle 0° (tail) to 180° (head) (`\draw[<-] (-5,0) -- (5,0)`) and outer arc leaving
  at 150° and entering at 210° with the tip at 210° (`->`); Y = same with the outer arc
  reversed.  Walking counterclockwise (= ∂ of the inner disk, which contains the chord)
  from the chord's tail at 0° one meets 150° first: the outer arc's tail in X, its head in Y.
* ORS Figure 2 (`Commutations.eps`, fig2dev output, decoded by reading the coordinates;
  the figure's y-axis points down and is flipped by `1 -1 scale`): X = circle centre
  (5100,31850) r=1200, chord from bottom (tail) to top (head), outer arc from the right
  point (tail) over the top to the left point (head); Y = outer arc reversed.  Walking
  counterclockwise from the chord's tail (270°) one meets 0° first: tail in X, head in Y.
  The same figure has parallel arcs between two circles = A and antiparallel = C,
  matching SSS.
* The rule stated in the preprint (`cobordism.tex`, proof of Lemma 4.3) is the same rule.
* Own consistency checks (computational): evaluating the rule from the other disk gives
  the same type for every ladybug encountered (asserted in the main code; the checker
  evaluates it from the other disk); the cocycle condition (δε = ψ_X on every face)
  holds for every diagram computed (thousands, up to 14 crossings); type X and type Y
  give identical s̃c everywhere tested; odd integral homology matches KnotJob.
* Own argument (not from the sources): the rotation direction for the 1-arc arrow is
  immaterial — reversing it at every crossing negates every split map, i.e. multiplies
  the differential by the vertex signs (−1)^{#splits from 0 to I}, and leaves all face
  types unchanged (both paths of a face contain the same number of splits).

## Algorithm

1. Build D̃ and C̃ in homological degrees −2..2 (only d^{-1}, d^0 enter Definition A;
   the outer degrees only let the elimination shrink degrees −1 and 1).
2. Cancel ±1 entries (for D̃ only between generators of equal q, so that every map is
   filtered), recording each step (b, c, φ, γ, δ).  Replaying the log gives
   F: C → C′, G: C′ → C, H with FG = id, GF − id = dH + Hd, and their transposes.
   Example: a 12-crossing knot, 26 329 generators in degrees −2..2, reduces to 5/6/5
   generators in degrees −1/0/1.
3. Condition (i) at q ⟺ π_{<q}(τ) ∈ π_{<q}(im d^{-1}) over Z; decided on C′ with the
   Smith form for q decreasing from the top; the first success is q*.  The failure at
   q*+2 yields an integral (or mod-N) functional.
4. Condition (ii) at q*: in V′ = gr_{q*} C′⁰ ⊗ F₂ decide whether Φ(lead z₀) lies in the
   span of im d′_gr, lead(B′ ∩ F_q) (Z-basis of an integer kernel on C′) and
   Φ(f(G_o(Z-basis of integral odd cocycles of C̃′))), Φ = gr F mod 2.  This is exact:
   t ∈ W ⟺ Φ(t) ∈ Φ(W) because every gr-cocycle in ker Φ is a graded coboundary
   (Ψ Φ = id + d_gr H + H d_gr).  By Lemma 2.3 (twovalues), s̃c = q* or q* − 2.
5. Certificates are mapped back to the original complexes (vectors via G, H;
   functionals via Fᵀ, Gᵀ, Hᵀ; 2-adic functionals solved on C′ by the Smith form mod 2^k)
   and re-verified there (`exlink/verify.py`) before being written.

## Certificate format (`certs/NAME.json`, format `exact_links_cert_v1`)

Vectors are lists `[I, mask, coefficient]` (`[I, mask]` for mod-2 sets) in the
conventions above.  Fields:

* `pd`, `components`, `base`, `n_plus`, `n_minus`, `conventions` (text), `name`
* `eps`: string of length n·2ⁿ; character `I*n+k` is ε(I → I+e_k) ∈ {0,1}
* `value` v, `qstar`, `tau` (the canonical class, recomputed and compared by the checker)
* `A` (v is completely reduced-full): `q` = v, `z`, `w` (z = τ + d w, z ∈ F_v),
  `a` (integral odd cocycle in C̃^{0,v}), `rho` (mod 2, in gr_v D̃^{-1}) with
  f(a) − lead_v(z) ≡ d_gr(rho) (mod 2).  If v = q*−2 then z ∈ F_{v+2} and a = rho = 0.
* `i_fail` ((i) fails for every q ≥ q1): `q` = q1, `N`, `w` — a functional on D̃⁰
  supported in filtration < q1 with w∘d^{-1} ≡ 0 (mod N; N = 0 means over Z) and
  w(τ) ≢ 0 (mod N).  Proof: if z ∈ F_q (q ≥ q1), z = ±τ + d u, then 0 = w(z) ≡ ±w(τ).
  In all 28 certificates N = 0.
* `B_ii` (present iff q1 = v+4; (ii) fails at q2 = v+2): `q` = q2, `z0`, `y0`
  (z0 = τ + d y0 ∈ F_{q2}), `lam` (mod-2 functional on gr_{q2} D̃⁰ with λ∘d_gr ≡ 0 and
  λ(lead z0) = 1), `kB`, `wB`, `ko`, `wo` with
  - wB ∘ d^{-1} ≡ 0 (mod 2^kB), wB ≡ 2^{kB−1}λ on degree q2 and ≡ 0 above:
    for a coboundary b ∈ F_{q2}: 0 ≡ wB(b) ≡ 2^{kB−1}λ(lead b), so λ(lead b) = 0;
  - wo ∘ d_odd ≡ 2^{ko−1}(λ∘f) (mod 2^ko) on C̃^{0,q2}: for an integral odd cocycle ǎ,
    0 = wo(dǎ) ≡ 2^{ko−1}λ(f(ǎ)), so λ(f(ǎ)) = 0.
  Hence any witness (z, ǎ, ρ) at q2 would give, after applying λ to
  f(ǎ) − lead(z) = d_gr ρ with z = ±z0 + b: 0 − 1 − 0 = 0 (mod 2), a contradiction.

**How the checker decides v**: (A) ⇒ v is full; `i_fail` at v+2 ⇒ nothing ≥ v+2 is
full; or `B_ii` at v+2 plus `i_fail` at v+4 ⇒ v+2 is not full and nothing ≥ v+4 is
(a functional vanishing on F_{q1} vanishes on every F_q, q ≥ q1, which covers part (C)
with a single functional).  It also checks the parity v ≡ |L|+1.

**Deviation from the suggested format (on purpose)**: instead of Z-bases of integer
kernels with saturation certificates, (B)(ii) uses the 2-adic dual functionals wB, wo.
They certify exactly the two statements needed ("λ kills the reductions of all
integral odd cocycles" and "λ kills the leading parts of all coboundaries in
F_{v+2}"), need no rank or saturation argument, and are checked by one sparse
matrix–vector product each.  (Own argument, not needed for soundness: such wB, wo
always exist when the statements are true, because Z[1/2]/Z is an injective Z-module.)

**What the checker rebuilds itself** (nothing is read from the main program except the
certificate): orientation and signs from the COMPONENTS order; circles by union-find;
D̃ in degrees −1..1; all face types of the cube with its own code (ladybugs evaluated
from the other disk) and the check that the stored ε is a type-X assignment; the odd
differential C̃⁰ → C̃¹; τ (compared with the stored one).  The checker shares the
*definitions* (conventions above) with the main program, not its code.  Negative test:
12 tampered certificates (value ±2, a coefficient of z, wB or w, one ε bit, λ, ko,
the odd cocycle, ρ, the basepoint, one crossing mirrored) are all rejected.

## Validation

1. **Homology vs KnotJob** (`-kb0 -ko0`, `validation/homology_vs_knotjob.json`):
   314 diagrams = 259 knots (all 249 knots ≤ 10 crossings + 10 of 11–12 crossings) and
   55 links (the 28 inputs + 27 SnapPy links).  Integral unreduced even cohomology
   identical 314/314; reduced even identical 314/314 for at least one basepoint
   component (KnotJob reduces at a fixed component: for 14 inputs it is not our
   component 0 — component 2 for 12 of them, component 1 for X14 and X25 — and these
   14 are exactly the diagrams whose reduced even groups depend on the component);
   reduced odd identical 314/314 for *every* basepoint component.  Torsion is compared after primary
   decomposition (we print invariant factors such as Z/6, KnotJob prints Z/2 ⊕ Z/3).
2. **s̃c on knots vs `thm9_small_pairs.csv`** (`validation/knots_vs_table.json`):
   146 knots (all 84 with ≤ 9 crossings, and the 63 with ≤ 12 crossings and
   sc_K ≠ s_Q or minus_sc_mK ≠ s_Q; K9n4 is in both lists), s̃c(K) vs sc_K and
   s̃c(mirror K) vs −minus_sc_mK: **292/292 agree**, all 292 certificates self-verified.
   In 63 of the 292 the value is q* − 2; q* (over Z) equals s_Q in all 292.  The type-Y assignment, the Viro-flipped
   diagram and a second mirror convention (crossing change instead of reflection)
   reproduce all 292 values (`validation/robustness.json`).
3. **Diagram independence** (`validation/diagram_independence*.json`): spherogram
   random Reidemeister moves (one move per rebuild, so components and orientations
   are carried along), with and without level simplification, ≤ 13 resp. 14
   crossings, for the 28 inputs and K9n4, K10n13, K11n12, L6a4, L7n1, L8n4:
   131 diagrams (92 combinatorially different from the original — different crossing
   number or face-size multiset), s̃c computed for a basepoint on every component:
   **131/131 identical** to the original; component order/orientation confirmed in
   all 131 by the linking matrix and the reduced Khovanov homology of each component.
   (Inputs sharing a PD — X01/X20/X28, X02/X21/X27, X04/X05/X16, X15/X23/X24 — are
   covered through the all-components computation.)
4. **Sanity** (`validation/robustness.json`): s − 2 ≤ s̃c ≤ s with s = KnotJob `-s0`
   on the same diagram for all 28 inputs and for every component of the 27 SnapPy
   links (93/93); moreover q* = s in all 93 cases.

## Limitations / caveats

* Split diagrams are not supported (τ would need Rasmussen's nesting rule); all
  inputs are non-split diagrams.
* The checker is an independent *implementation* of the same definitions; conventions
  (gradings, τ, odd complex, type X) are validated against KnotJob and by the
  invariance tests above, not by a second derivation.
* Diagram-independence test: for components whose linking numbers with all other
  components vanish (X06, X07, X13), a reversal of that component's orientation by
  spherogram would not be detected by the linking-matrix / component-Kh̃ checks; it
  is guarded against only by rebuilding after every single move (spherogram's
  `same_components_and_orientations=True`).
* Python, exponential in the crossing number; ≤ 14 crossings were used (≈ 25 s per
  diagram and basepoint at 14 crossings, ≈ 1 s at 11).
