# Lean step 1: the proof skeleton

File: `spc4lean/Spc4lean/Skeleton.lean`. It uses core Lean 4 only, not Mathlib. The toolchain is
leanprover/lean4:v4.37.0-rc1.

To run it:

```
cd ~/spc4-lab/lean/spc4lean && lake env lean Spc4lean/Skeleton.lean
```

The run takes about one second.

## What Lean checks

Lean checks that the paper's main results follow from the inputs listed below, with the right signs, directions
and inequalities. The results are:

- Theorem A (Thm 6.2).
- Theorem B(ii) for every n (Thm 6.8). This includes the induction over split unions of torus links and the
  bookkeeping of Euler characteristics.
- Theorem B(i), the one-way rule (Thm 6.7), and its corollary for crossing changes.
- Corollary C (Cor 7.1) for all three knots and every n, including the statement that they are not slice. For each
  knot, the check pins down which entry of the friend's pair the corollary needs, given the sign of r.
- Lemma 7.3, Corollary D (Cor 7.4), its version for every r, and the consequence for Gluck twists.
- Since 29 Nov 2026: the genus version, Theorem 6.9 (`genus_everyn`, `genus_everyn_bar`, `genus_oneway`).

Result (28 Nov 2026): every theorem compiles.

- `#print axioms` lists only Lean's three standard axioms: `propext`, `Classical.choice` and `Quot.sound`.
- No proof uses `sorry`, and the file declares no `axiom`. The inputs are hypotheses: they are the fields of the
  structure `Facts`.
- **A consistency check.** `Toy.consistent` is a model in which all the inputs hold at once. So the inputs do not
  contradict each other, and the theorems are not true merely because their assumptions are impossible.
- **A sensitivity check.** `mutation_test.sh` breaks one input at a time. Each break makes a theorem fail, so the
  check notices these mistakes:
  - the friend's value placed on the mirror (the trap behind S1 in the review);
  - the transfer side flipped;
  - the torus bound weakened by 2;
  - the cobordism inequality reversed.

## The inputs, which Lean does not check

There are 35 inputs: 29 for the original theorems and 6 more for the genus version.

An expert has to check two things about each input: that it is true, and that it is stated here as the paper uses it.

| Group | Input (field of `Facts`) | Source |
|---|---|---|
| Literature | `slice_sc` | [DLS, Prop. 6.1] |
| | `leo_triv` | DLS's triviality criterion for local equivalence |
| | `neggen_ann` | [MMSW, Thm 1.11] |
| | `transfer_plus`, `transfer_minus` | [Nak23, Lemma 3.5, Def. 2.6] |
| | `gluck_std` | [GS, Ex. 5.2.7(b)] |
| | `rbg16`, `rbg17`, `rbg18` | [DG, Table 11] |
| Ours (proved in the paper, not formalized) | `knots_dual` | Prop. 3.2, which uses [DLS, Prop. 3.12, Lemma 4.11] |
| | `sandwich` | Lemma 3.3(3) |
| | `cob_ineq` | Thm 4.1, which uses Lemmas 4.3–4.5, [LS22, Prop. 3.5], [SSS20, §5] and the proof of [DLS, Prop. 3.4] |
| | `torus_bound` | Prop. 5.2, which uses Prop. 5.1 (Ren's recursion and bound (19) from the proof of [Ren24, Thm 2.1]; the elementary inequalities of his sketched Lemma 5.3 checked by `tools/torus/check_ren_lemma53.py` for n ≤ 300) and [Ren24, Thm 1.1] |
| | `split_bound` | Prop. 6.6, which uses Lemma 6.4 ([DLS, Thm 2.10], [Put16, Thm 6.7]) and Lemma 6.5 |
| Geometry (ours, following MMSW, Ren24 and Nak23) | `disk_reduction` | Lemma 6.1 and the proof of Thm 6.8 |
| | `ann_reduction` | the proof of Thm 6.7 |
| | `ball_hslice` | the proof of Cor. 7.4 (Cerf's theorem) |
| Computations | `val16` | certified on the dual of the saved complex of the mirror, which uses our dualization step |
| | `val17`, `val18` | certified; all three values are relative to KnotJob's complexes |
| Genus version (29 Nov) | `surf_reduction`, `cob_reduction` | OURS, geometry: as `disk_reduction` and `ann_reduction`, with χ lowered by 2g |
| | `b4_genus` | [DLS, Lemma 6.10] / our Cor. 4.2: a surface of genus g in B⁴ gives \|s̃c\| ≤ 2g |
| | `surf_mirror`, `surfB4_mirror`, `cob_mirror` | standard (orientation reversal) |
| Conventions | `mirror_mirror`, `slice_mirror`, `hslice_mirror`, `hslice_zero`, `hsliceb_zero`, `ann_mirror`, `rev_chi`, `rev_conn`, `conn_H` | standard |

## Not covered

- The proofs of the "ours" inputs.
- The algebra of Definition B⁺ and Lemmas 3.3 and 3.4. These are candidates for step 2: they are pure linear
  algebra over ℤ and 𝔽₂.
- The truth of any input.
