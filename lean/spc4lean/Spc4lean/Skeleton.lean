/-
  Proof skeleton (Lean step 1) for the paper
  "Refined Rasmussen invariants of H-slice knots, with an application to
   Dunfield and Gong's exotic 4-sphere candidates" (M. Avci, preprint, Nov 2026).

  WHAT IS CHECKED. That the paper's main results follow, with the right signs, directions
  and inequalities, from the statements listed in `Facts`:
    * Theorem A (Thm 6.2) and Theorem B(ii) for every n (Thm 6.8), incl. the induction over
      split unions of torus links and the Euler-characteristic bookkeeping;
    * Theorem B(i), the one-way rule (Thm 6.7), and its crossing-change corollary;
    * Corollary C (Cor 7.1): which entry of each friend's pair is needed, given the sign of r;
    * Lemma 7.3 and Corollary D (Cor 7.4), incl. the Gluck-twist consequence and the
      "every r" version.

  WHAT IS NOT CHECKED. The truth of the inputs. Every field of `Facts` is an input: a result
  from the literature, a geometric construction, a computer calculation, or one of the
  paper's own lemmas whose proof is not formalized here (marked OURS). An expert has to
  check that each input is true and is stated here as the paper uses it.

  No `sorry` and no `axiom`: the inputs are hypotheses (fields of a structure). The
  `#print axioms` lines at the end show that the theorems use only Lean's standard axioms.
  The `Toy` section builds a model in which all inputs hold at once, so the list of inputs
  is not contradictory (the theorems are not vacuously true).
-/

namespace Spc4

/-- The objects of the paper, kept abstract. -/
structure Objects where
  Knot : Type
  Link : Type
  /-- based links: a link with a marked component -/
  BLink : Type
  link : BLink → Link
  /-- a knot as a based link -/
  kb : Knot → BLink
  mirror : Knot → Knot
  /-- the balanced torus link T(2p,2p)_{p,p} (in the orientation of Lemma 6.1, in CP²-bar) -/
  T : Nat → Link
  /-- split union L ⊔ L', marked component kept in L -/
  splitB : BLink → Link → BLink
  /-- compact oriented surfaces Σ ⊂ [0,1] × S³ with ∂Σ = -L₀ ⊔ L₁, between based links -/
  Cob : BLink → BLink → Type
  chi : {b₀ b₁ : BLink} → Cob b₀ b₁ → Int
  /-- (H1): every component of Σ meets L₀ -/
  H1 : {b₀ b₁ : BLink} → Cob b₀ b₁ → Prop
  /-- (H2): the marked components k₀, k₁ lie in the same component of Σ -/
  H2 : {b₀ b₁ : BLink} → Cob b₀ b₁ → Prop
  conn : {b₀ b₁ : BLink} → Cob b₀ b₁ → Prop
  /-- reverse time together with the orientation of the surface -/
  rev : {b₀ b₁ : BLink} → Cob b₀ b₁ → Cob b₁ b₀
  /-- s̃c of a knot (DLS §4.3; Definition A) -/
  sc : Knot → Int
  /-- s̃c⁺ of a based link (Definition B⁺) -/
  scp : BLink → Int
  Slice : Knot → Prop
  /-- H-slice in a punctured #ⁿCP² -/
  HSliceCP : Nat → Knot → Prop
  /-- H-slice in a punctured #ⁿCP²-bar -/
  HSliceCPb : Nat → Knot → Prop
  /-- a null-homologous annulus in (S³×I)#CP², from K₀ to K₁ -/
  AnnCP : Knot → Knot → Prop
  AnnCPb : Knot → Knot → Prop
  /-- K bounds a null-homologous surface of genus g in a punctured #ⁿCP² (`HSurfCP n g K`), or #ⁿCP²-bar -/
  HSurfCP : Nat → Nat → Knot → Prop
  HSurfCPb : Nat → Nat → Knot → Prop
  /-- K bounds a surface of genus g in B⁴ -/
  SurfB4 : Nat → Knot → Prop
  /-- a null-homologous connected cobordism of genus g in (S³×I)#CP² from K₀ to K₁ (`CobCP g K₀ K₁`), or #CP²-bar -/
  CobCP : Nat → Knot → Knot → Prop
  CobCPb : Nat → Knot → Knot → Prop
  /-- `NegGen K K'`: K' is K with a negative generalized crossing added
      (e.g. a positive crossing changed to a negative one) -/
  NegGen : Knot → Knot → Prop
  /-- `RBG K K' r`: a super-special RBG link with R-framing r gives the pair (K, K') -/
  RBG : Knot → Knot → Int → Prop
  /-- smooth homotopy 4-balls -/
  HBall : Type
  SliceIn : HBall → Knot → Prop
  /-- X # rCP² ≅ B⁴ # rCP² -/
  StdCP : Nat → HBall → Prop
  /-- X # rCP²-bar ≅ B⁴ # rCP²-bar -/
  StdCPb : Nat → HBall → Prop
  /-- a punctured Gluck twist of S⁴ -/
  Gluck : HBall → Prop
  /-- the LEO triple of K is locally trivial (DLS) -/
  LocTriv : Knot → Prop
  /-- 16n68278, 17nh_0010647, 18nh_00098198 and their friends, in the chirality of the RBG
      links of [DG, Table 11] -/
  k16 : Knot
  k16f : Knot
  k17 : Knot
  k17f : Knot
  k18 : Knot
  k18f : Knot

/-- The split union `b ⊔ T(q₁) ⊔ … ⊔ T(qₘ)`, marked component kept in `b`. -/
def Objects.chain (O : Objects) (b : O.BLink) : List Nat → O.BLink
  | [] => b
  | q :: qs => O.splitB (O.chain b qs) (O.T q)

/-- Sum of a list of natural numbers. -/
def total : List Nat → Nat
  | [] => 0
  | q :: qs => q + total qs

/-- The inputs. Each is labelled with its source in the paper. -/
structure Facts (O : Objects) : Prop where
  -- Conventions and definitions.
  mirror_mirror : ∀ K, O.mirror (O.mirror K) = K
  slice_mirror : ∀ K, O.Slice K → O.Slice (O.mirror K)
  /-- reversing the orientation of the 4-manifold mirrors the knot -/
  hslice_mirror : ∀ n K, O.HSliceCP n K ↔ O.HSliceCPb n (O.mirror K)
  /-- #⁰CP² = S⁴: H-slice there means slice -/
  hslice_zero : ∀ K, O.HSliceCP 0 K ↔ O.Slice K
  hsliceb_zero : ∀ K, O.HSliceCPb 0 K ↔ O.Slice K
  ann_mirror : ∀ K₀ K₁, O.AnnCP K₀ K₁ → O.AnnCPb (O.mirror K₀) (O.mirror K₁)
  -- Surfaces.
  rev_chi : ∀ {b₀ b₁} (S : O.Cob b₀ b₁), O.chi (O.rev S) = O.chi S
  rev_conn : ∀ {b₀ b₁} (S : O.Cob b₀ b₁), O.conn S → O.conn (O.rev S)
  /-- a connected surface satisfies (H1) and (H2) -/
  conn_H : ∀ {b₀ b₁} (S : O.Cob b₀ b₁), O.conn S → O.H1 S ∧ O.H2 S
  -- Literature.
  /-- [DLS, Prop. 6.1]: slice knots have s̃c = 0 -/
  slice_sc : ∀ K, O.Slice K → O.sc K = 0
  /-- [DLS], triviality criterion for the local equivalence group -/
  leo_triv : ∀ K, O.LocTriv K ↔ (O.sc K = 0 ∧ O.sc (O.mirror K) = 0)
  -- OURS: the paper's own results, proved in the paper but not formalized here.
  /-- OURS, Prop. 3.2 (from [DLS, Prop. 3.12, Lemma 4.11]) -/
  knots_dual : ∀ K, O.scp (O.kb K) = - O.sc (O.mirror K)
  /-- OURS, Lemma 3.3(3), for knots -/
  sandwich : ∀ K, O.sc K ≤ O.scp (O.kb K)
  /-- OURS, Thm 4.1 (upward part), via Lemmas 4.3–4.5; inputs listed in Remark 4.7
      ([LS22, Prop. 3.5], [SSS20, §5], [DLS, proof of Prop. 3.4]) -/
  cob_ineq : ∀ {b₀ b₁} (S : O.Cob b₀ b₁), O.H1 S → O.H2 S → O.scp b₀ + O.chi S ≤ O.scp b₁
  /-- OURS, Prop. 5.2, via Prop. 5.1 ([Ren24, Thm 2.1] and its sketched strictness estimate)
      and [Ren24, Thm 1.1]; for every marked component -/
  torus_bound : ∀ (p : Nat) (b : O.BLink), 1 ≤ p → O.link b = O.T p → O.scp b ≤ 1 - 2 * (p : Int)
  /-- OURS, Prop. 6.6, via Lemma 6.4 ([DLS, Thm 2.10], [Put16, Thm 6.7]) and Lemma 6.5 -/
  split_bound : ∀ (b : O.BLink) (p : Nat), 1 ≤ p →
      O.scp (O.splitB b (O.T p)) ≤ O.scp b - 2 * (p : Int)
  -- Geometry (OURS, following [MMSW], [Ren24, proof of Cor. 1.4], [Nak23, Lemma 2.8]).
  /-- proof of Thm 6.8 with Lemma 6.1: a null-homologous disk in a punctured #ⁿCP²-bar either
      misses the exceptional spheres (slice) or, after removing their neighbourhoods and tubing,
      gives a connected planar surface from T(p) ⊔ T(q₁) ⊔ … ⊔ T(qₘ) to K -/
  disk_reduction : ∀ n K, O.HSliceCPb n K → O.Slice K ∨
      ∃ (p : Nat) (qs : List Nat) (b : O.BLink) (P : O.Cob (O.chain b qs) (O.kb K)),
        1 ≤ p ∧ (∀ q, q ∈ qs → 1 ≤ q) ∧ O.link b = O.T p ∧ O.conn P ∧
        O.chi P = 1 - 2 * (p : Int) - 2 * (total qs : Int)
  /-- proof of Thm 6.7: the annulus misses E, or gives a connected surface from K₀ ⊔ T(p) to K₁ -/
  ann_reduction : ∀ K₀ K₁, O.AnnCPb K₀ K₁ →
      (∃ A : O.Cob (O.kb K₀) (O.kb K₁), O.conn A ∧ O.chi A = 0) ∨
      (∃ (p : Nat) (S : O.Cob (O.splitB (O.kb K₀) (O.T p)) (O.kb K₁)),
        1 ≤ p ∧ O.conn S ∧ O.chi S = -2 * (p : Int))
  /-- [MMSW, Thm 1.11]: adding a negative generalized crossing gives an annulus from the new
      knot to the old one -/
  neggen_ann : ∀ K K', O.NegGen K K' → O.AnnCP K' K
  -- Genus version (29 Nov 2026).
  surf_mirror : ∀ n g K, O.HSurfCP n g K ↔ O.HSurfCPb n g (O.mirror K)
  surfB4_mirror : ∀ g K, O.SurfB4 g K → O.SurfB4 g (O.mirror K)
  cob_mirror : ∀ g K₀ K₁, O.CobCP g K₀ K₁ → O.CobCPb g (O.mirror K₀) (O.mirror K₁)
  /-- [DLS, Lemma 6.10] (Cor. 4.2): a surface of genus g in B⁴ gives |s̃c| ≤ 2g -/
  b4_genus : ∀ g K, O.SurfB4 g K → -2 * (g : Int) ≤ O.sc K
  /-- OURS, geometry: as `disk_reduction`, with χ lowered by 2g (the surface misses the spheres, or
      gives a connected surface from T(p) ⊔ T(q₁) ⊔ … ⊔ T(qₘ) to K) -/
  surf_reduction : ∀ n g K, O.HSurfCPb n g K → O.SurfB4 g K ∨
      ∃ (p : Nat) (qs : List Nat) (b : O.BLink) (P : O.Cob (O.chain b qs) (O.kb K)),
        1 ≤ p ∧ (∀ q, q ∈ qs → 1 ≤ q) ∧ O.link b = O.T p ∧ O.conn P ∧
        O.chi P = 1 - 2 * (g : Int) - 2 * (p : Int) - 2 * (total qs : Int)
  /-- OURS, geometry: as `ann_reduction`, with χ lowered by 2g -/
  cob_reduction : ∀ g K₀ K₁, O.CobCPb g K₀ K₁ →
      (∃ A : O.Cob (O.kb K₀) (O.kb K₁), O.conn A ∧ O.chi A = -2 * (g : Int)) ∨
      (∃ (p : Nat) (S : O.Cob (O.splitB (O.kb K₀) (O.T p)) (O.kb K₁)),
        1 ≤ p ∧ O.conn S ∧ O.chi S = -2 * (g : Int) - 2 * (p : Int))
  -- Nakamura's transfer [Nak23, Lemma 3.5, Def. 2.6] for super-special RBG links, r = ±1.
  transfer_plus : ∀ K K' n, O.RBG K K' 1 → O.HSliceCP n K → O.HSliceCP (n + 1) K'
  transfer_minus : ∀ K K' n, O.RBG K K' (-1) → O.HSliceCPb n K → O.HSliceCPb (n + 1) K'
  -- Data: [DG, Table 11] and our certified computations (computer-assisted).
  rbg16 : O.RBG O.k16 O.k16f 1
  rbg17 : O.RBG O.k17 O.k17f (-1)
  rbg18 : O.RBG O.k18 O.k18f (-1)
  /-- certified from the dual of the saved complex of the mirror (our dualization step) -/
  val16 : O.sc O.k16f = -2
  val17 : O.sc (O.mirror O.k17f) = -2
  val18 : O.sc (O.mirror O.k18f) = -2
  -- Homotopy balls.
  /-- proof of Cor. 7.4: null-homologous disk + Cerf's theorem -/
  ball_hslice : ∀ (r : Nat) X K, O.StdCP r X → O.StdCPb r X → O.SliceIn X K →
      O.HSliceCP r K ∧ O.HSliceCPb r K
  /-- [GS, Ex. 5.2.7(b)] -/
  gluck_std : ∀ X, O.Gluck X → O.StdCP 1 X ∧ O.StdCPb 1 X

section Main

variable {O : Objects} (F : Facts O)
include F

/-- Prop. 6.6 applied m times. -/
theorem chain_bound (b : O.BLink) (qs : List Nat) (h : ∀ q, q ∈ qs → 1 ≤ q) :
    O.scp (O.chain b qs) ≤ O.scp b - 2 * (total qs : Int) := by
  induction qs with
  | nil => simp [Objects.chain, total]
  | cons q qs ih =>
    have hq : 1 ≤ q := h q (List.mem_cons.mpr (Or.inl rfl))
    have ih' := ih (fun x hx => h x (List.mem_cons.mpr (Or.inr hx)))
    have hs := F.split_bound (O.chain b qs) q hq
    simp only [Objects.chain, total]
    omega

/-- Theorem B(ii), first statement (Thm 6.8): H-slice in a punctured #ⁿCP² ⇒ s̃c(K) ≥ 0. -/
theorem everyn (n : Nat) (K : O.Knot) (h : O.HSliceCP n K) : 0 ≤ O.sc K := by
  have hb : O.HSliceCPb n (O.mirror K) := (F.hslice_mirror n K).mp h
  have hd := F.knots_dual (O.mirror K)
  rw [F.mirror_mirror] at hd
  rcases F.disk_reduction n (O.mirror K) hb with hs | ⟨p, qs, b, P, hp, hqs, hb0, hc, hchi⟩
  · have hK : O.Slice K := by
      have := F.slice_mirror _ hs
      rwa [F.mirror_mirror] at this
    have := F.slice_sc K hK
    omega
  · have hH := F.conn_H _ (F.rev_conn P hc)
    have hr := F.cob_ineq (O.rev P) hH.1 hH.2
    rw [F.rev_chi] at hr
    have hch := chain_bound F b qs hqs
    have ht := F.torus_bound p b hp hb0
    omega

/-- Theorem B(ii), second statement: H-slice in a punctured #ⁿCP²-bar ⇒ s̃c(K̄) ≥ 0. -/
theorem everyn_bar (n : Nat) (K : O.Knot) (h : O.HSliceCPb n K) : 0 ≤ O.sc (O.mirror K) := by
  apply everyn F n (O.mirror K)
  rw [F.hslice_mirror, F.mirror_mirror]
  exact h

/-- Theorem A (Thm 6.2). -/
theorem thmA (K : O.Knot) (h : O.HSliceCP 1 K) : 0 ≤ O.sc K := everyn F 1 K h

/-- Theorem B(i), the one-way rule (Thm 6.7). -/
theorem oneway (K₀ K₁ : O.Knot) (h : O.AnnCP K₀ K₁) : O.sc K₀ ≤ O.sc K₁ := by
  have hb := F.ann_mirror K₀ K₁ h
  have d0 := F.knots_dual (O.mirror K₀)
  rw [F.mirror_mirror] at d0
  have d1 := F.knots_dual (O.mirror K₁)
  rw [F.mirror_mirror] at d1
  rcases F.ann_reduction _ _ hb with ⟨A, hc, hchi⟩ | ⟨p, S, hp, hc, hchi⟩
  · have hH := F.conn_H _ (F.rev_conn A hc)
    have hr := F.cob_ineq (O.rev A) hH.1 hH.2
    rw [F.rev_chi] at hr
    omega
  · have hH := F.conn_H _ (F.rev_conn S hc)
    have hr := F.cob_ineq (O.rev S) hH.1 hH.2
    rw [F.rev_chi] at hr
    have hs := F.split_bound (O.kb (O.mirror K₀)) p hp
    omega

/-- Adding a negative generalized crossing never increases s̃c. -/
theorem neggen (K K' : O.Knot) (h : O.NegGen K K') : O.sc K' ≤ O.sc K :=
  oneway F K' K (F.neggen_ann K K' h)

/-- Genus version of Theorem B(ii) (29 Nov 2026): a null-homologous genus-g surface in a punctured #ⁿCP² gives
    s̃c(K) ≥ -2g. -/
theorem genus_everyn (n g : Nat) (K : O.Knot) (h : O.HSurfCP n g K) : -2 * (g : Int) ≤ O.sc K := by
  have hb : O.HSurfCPb n g (O.mirror K) := (F.surf_mirror n g K).mp h
  have hd := F.knots_dual (O.mirror K)
  rw [F.mirror_mirror] at hd
  rcases F.surf_reduction n g (O.mirror K) hb with hs | ⟨p, qs, b, P, hp, hqs, hb0, hc, hchi⟩
  · have hK : O.SurfB4 g K := by
      have := F.surfB4_mirror _ _ hs
      rwa [F.mirror_mirror] at this
    exact F.b4_genus g K hK
  · have hH := F.conn_H _ (F.rev_conn P hc)
    have hr := F.cob_ineq (O.rev P) hH.1 hH.2
    rw [F.rev_chi] at hr
    have hch := chain_bound F b qs hqs
    have ht := F.torus_bound p b hp hb0
    omega

/-- The same for #ⁿCP²-bar: s̃c(mirror K) ≥ -2g. -/
theorem genus_everyn_bar (n g : Nat) (K : O.Knot) (h : O.HSurfCPb n g K) :
    -2 * (g : Int) ≤ O.sc (O.mirror K) := by
  apply genus_everyn F n g (O.mirror K)
  rw [F.surf_mirror, F.mirror_mirror]
  exact h

/-- Genus version of the one-way rule (29 Nov 2026): s̃c(K₁) ≥ s̃c(K₀) - 2g. -/
theorem genus_oneway (g : Nat) (K₀ K₁ : O.Knot) (h : O.CobCP g K₀ K₁) : O.sc K₀ - 2 * (g : Int) ≤ O.sc K₁ := by
  have hb := F.cob_mirror g K₀ K₁ h
  have d0 := F.knots_dual (O.mirror K₀)
  rw [F.mirror_mirror] at d0
  have d1 := F.knots_dual (O.mirror K₁)
  rw [F.mirror_mirror] at d1
  rcases F.cob_reduction _ _ _ hb with ⟨A, hc, hchi⟩ | ⟨p, S, hp, hc, hchi⟩
  · have hH := F.conn_H _ (F.rev_conn A hc)
    have hr := F.cob_ineq (O.rev A) hH.1 hH.2
    rw [F.rev_chi] at hr
    omega
  · have hH := F.conn_H _ (F.rev_conn S hc)
    have hr := F.cob_ineq (O.rev S) hH.1 hH.2
    rw [F.rev_chi] at hr
    have hs := F.split_bound (O.kb (O.mirror K₀)) p hp
    omega

/-- Corollary C for 16n68278 (r = +1): not H-slice in any punctured #ⁿCP², n ≥ 0. -/
theorem corC16 (n : Nat) : ¬ O.HSliceCP n O.k16 := by
  intro h
  have := everyn F (n + 1) O.k16f (F.transfer_plus _ _ n F.rbg16 h)
  have v := F.val16
  omega

/-- Corollary C for 17nh_0010647 (r = −1): not H-slice in any punctured #ⁿCP²-bar. -/
theorem corC17 (n : Nat) : ¬ O.HSliceCPb n O.k17 := by
  intro h
  have := everyn_bar F (n + 1) O.k17f (F.transfer_minus _ _ n F.rbg17 h)
  have v := F.val17
  omega

/-- Corollary C for 18nh_00098198 (r = −1): not H-slice in any punctured #ⁿCP²-bar. -/
theorem corC18 (n : Nat) : ¬ O.HSliceCPb n O.k18 := by
  intro h
  have := everyn_bar F (n + 1) O.k18f (F.transfer_minus _ _ n F.rbg18 h)
  have v := F.val18
  omega

/-- Corollary C: none of the three knots is smoothly slice. -/
theorem corC_notslice : ¬ O.Slice O.k16 ∧ ¬ O.Slice O.k17 ∧ ¬ O.Slice O.k18 :=
  ⟨fun h => corC16 F 0 ((F.hslice_zero _).mpr h),
   fun h => corC17 F 0 ((F.hsliceb_zero _).mpr h),
   fun h => corC18 F 0 ((F.hsliceb_zero _).mpr h)⟩

/-- Lemma 7.3. -/
theorem lem73 (K : O.Knot) (h1 : O.HSliceCP 1 K) (h2 : O.HSliceCPb 1 K) :
    O.sc K = 0 ∧ O.sc (O.mirror K) = 0 ∧ O.LocTriv K := by
  have a := thmA F K h1
  have b := everyn_bar F 1 K h2
  have c := F.sandwich K
  have d := F.knots_dual K
  have e0 : O.sc K = 0 := by omega
  have e1 : O.sc (O.mirror K) = 0 := by omega
  exact ⟨e0, e1, (F.leo_triv K).mpr ⟨e0, e1⟩⟩

/-- Corollary D (Cor. 7.4), and its "every r" version (end of §7). -/
theorem corD (r : Nat) (X : O.HBall) (K : O.Knot) (hX : O.StdCP r X) (hXb : O.StdCPb r X)
    (hK : O.SliceIn X K) : O.sc K = 0 ∧ O.sc (O.mirror K) = 0 ∧ O.LocTriv K := by
  have hh := F.ball_hslice r X K hX hXb hK
  have a := everyn F r K hh.1
  have b := everyn_bar F r K hh.2
  have c := F.sandwich K
  have d := F.knots_dual K
  have e0 : O.sc K = 0 := by omega
  have e1 : O.sc (O.mirror K) = 0 := by omega
  exact ⟨e0, e1, (F.leo_triv K).mpr ⟨e0, e1⟩⟩

/-- No knot slice in a Gluck twist has non-zero s̃c on either side. -/
theorem gluck_nogo (X : O.HBall) (K : O.Knot) (hg : O.Gluck X) (hK : O.SliceIn X K) :
    O.sc K = 0 ∧ O.sc (O.mirror K) = 0 ∧ O.LocTriv K :=
  corD F 1 X K (F.gluck_std X hg).1 (F.gluck_std X hg).2 hK

end Main

/-! ## A model in which all inputs hold (so they are not contradictory) -/
namespace Toy

inductive Base where
  | k16 | k16f | k17 | k17f | k18 | k18f

/-- (mirrored?, knot); s̃c = −2 exactly where the paper's data say so. -/
def sc : Bool × Base → Int
  | (false, .k16f) => -2
  | (true, .k17f) => -2
  | (true, .k18f) => -2
  | _ => 0

def M : Objects where
  Knot := Bool × Base
  Link := Nat
  BLink := (Bool × Base) × Int
  link := fun _ => 0
  kb := fun K => (K, 0)
  mirror := fun K => (!K.1, K.2)
  T := fun p => p
  splitB := fun b L => (b.1, b.2 + 2 * (L : Int))
  Cob := fun _ _ => Empty
  chi := fun e => Empty.elim e
  H1 := fun _ => True
  H2 := fun _ => True
  conn := fun _ => True
  rev := fun e => Empty.elim e
  sc := sc
  scp := fun b => - sc (!b.1.1, b.1.2) - b.2
  Slice := fun _ => False
  HSliceCP := fun _ _ => False
  HSliceCPb := fun _ _ => False
  AnnCP := fun _ _ => False
  AnnCPb := fun _ _ => False
  HSurfCP := fun _ _ _ => False
  HSurfCPb := fun _ _ _ => False
  SurfB4 := fun _ _ => False
  CobCP := fun _ _ _ => False
  CobCPb := fun _ _ _ => False
  NegGen := fun _ _ => False
  RBG := fun _ _ _ => True
  HBall := Unit
  SliceIn := fun _ _ => False
  StdCP := fun _ _ => True
  StdCPb := fun _ _ => True
  Gluck := fun _ => True
  LocTriv := fun K => sc K = 0 ∧ sc (!K.1, K.2) = 0
  k16 := (false, .k16)
  k16f := (false, .k16f)
  k17 := (false, .k17)
  k17f := (false, .k17f)
  k18 := (false, .k18)
  k18f := (false, .k18f)

theorem consistent : Facts M where
  mirror_mirror := fun ⟨a, b⟩ => by cases a <;> rfl
  slice_mirror := fun _ h => h
  hslice_mirror := fun _ _ => Iff.rfl
  hslice_zero := fun _ => Iff.rfl
  hsliceb_zero := fun _ => Iff.rfl
  ann_mirror := fun _ _ h => h
  rev_chi := fun S => Empty.elim S
  rev_conn := fun _ _ => trivial
  conn_H := fun _ _ => ⟨trivial, trivial⟩
  slice_sc := fun _ h => h.elim
  leo_triv := fun _ => Iff.rfl
  knots_dual := fun K => by
    show - sc (!K.1, K.2) - 0 = - sc (!K.1, K.2)
    omega
  sandwich := fun ⟨a, b⟩ => by cases a <;> cases b <;> decide
  cob_ineq := fun S => Empty.elim S
  torus_bound := fun p _ hp h => absurd h (by show (0 : Nat) ≠ p; omega)
  split_bound := fun b p _ => by
    show - sc (!b.1.1, b.1.2) - (b.2 + 2 * (p : Int)) ≤ - sc (!b.1.1, b.1.2) - b.2 - 2 * (p : Int)
    omega
  disk_reduction := fun _ _ h => h.elim
  ann_reduction := fun _ _ h => h.elim
  neggen_ann := fun _ _ h => h.elim
  surf_mirror := fun _ _ _ => Iff.rfl
  surfB4_mirror := fun _ _ h => h
  cob_mirror := fun _ _ _ h => h
  b4_genus := fun _ _ h => h.elim
  surf_reduction := fun _ _ _ h => h.elim
  cob_reduction := fun _ _ _ h => h.elim
  transfer_plus := fun _ _ _ _ h => h.elim
  transfer_minus := fun _ _ _ _ h => h.elim
  rbg16 := trivial
  rbg17 := trivial
  rbg18 := trivial
  val16 := rfl
  val17 := rfl
  val18 := rfl
  ball_hslice := fun _ _ _ _ _ h => h.elim
  gluck_std := fun _ _ => ⟨trivial, trivial⟩

end Toy

end Spc4

#print axioms Spc4.everyn
#print axioms Spc4.everyn_bar
#print axioms Spc4.thmA
#print axioms Spc4.oneway
#print axioms Spc4.neggen
#print axioms Spc4.corC16
#print axioms Spc4.corC17
#print axioms Spc4.corC18
#print axioms Spc4.corC_notslice
#print axioms Spc4.lem73
#print axioms Spc4.corD
#print axioms Spc4.gluck_nogo
#print axioms Spc4.Toy.consistent
#print axioms Spc4.genus_everyn
#print axioms Spc4.genus_everyn_bar
#print axioms Spc4.genus_oneway
