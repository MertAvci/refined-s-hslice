# Version history

Every release is tagged, and older versions stay available under
[Releases](https://github.com/MertAvci/refined-s-hslice/releases). Corrections are recorded here as new versions.

## v1.11 — 8 December 2026

- **Note added** (paper §1.6, README, website): on 4 December 2026 OpenAI posted six manuscripts claiming that the
  smooth 4-dimensional Poincaré conjecture is false, with a Lean formalization. The note records the claim and its
  status (not yet independently verified; we have not checked it) and explains why our results neither depend on it
  nor conflict with it. No mathematical content changed.

## v1.10.1 — 4 December 2026

- README, version history and citation file brought in line with v1.10: a script error left them out of the v1.10
  release, whose README still showed the claims corrected below.

## v1.10 — 4 December 2026

- **Correction.** Versions 1.1 to 1.9 claimed that our refined invariant alone settles the 4-ball genus of L11n269, of
  four 12-crossing links and of 113 orientations with 13 crossings (220 oriented links, counting the 14-crossing
  sample). An AI review of Section 8 pointed out that the classical Arf invariant of proper links (Robertello 1965)
  already gives the same lower bound in 124 of the 220 cases, among them every case with 12 or fewer crossings. With
  Arf included, our invariant is needed for 96 oriented links (85 links) with 13 or 14 crossings, all settled exactly.
- **Paper, Section 8 (after one AI review round):** a lemma for the Arf bound; the proof of the bound in #ⁿCP²-bar
  written out; the tubing remark and the surface lemma tightened; the results stated per oriented link (other
  orientations of the same links are not always determined); second diagrams identified by an isometry test instead of
  linking numbers and the Alexander polynomial; floating-point signatures and the extrapolation to 14 crossings marked
  as such; primary references for the signature bound; a LinkInfo entry that looks wrong (L11n459{1,1,1}); the
  14-crossing sample (every fifth link) added. Abstract updated.
- **Data and code:** the Arf invariant (`tools/links/arf.py`; agrees with LinkInfo for all 1,714 links where it lists
  one); the 4-genus table now has 38,686 exact entries; the 14-crossing sample files (`link_explore2_14_14_s5.csv.gz`,
  `unlink_l14*`, `tools/exact_links_l14/`); `alt_check.py`; in the diagram reader, a fix for components with two edges
  and a check of the crossing signs against SnapPy's, which changed no result.

## v1.9 — 1 December 2026

- **Paper:** a new Section 8, "Surfaces bounded by links": the genus bounds for links as a proposition with proof (in
  the 4-ball, in #ⁿCP² and in #ⁿCP²-bar), the genus of the surfaces built from crossing changes and band moves as a
  lemma with proof, and the computations (83 links with exact genus, the two checks, the 4-genus table). One sentence
  each in the abstract and the introduction. This section has not been reviewed yet.

## v1.8.1 — 1 December 2026

- **License:** everything in the repository is now dedicated to the public domain under CC0 1.0 (free for everyone,
  for any purpose, no conditions), except `tools/fastfinish/src`, which extends KnotJob and contains code copied from
  it, and so stays under KnotJob's license, GPL-3.0. Dunfield and Gong's code and data, which our friend and RBG
  searches port, are themselves CC0. Releases up to v1.8 keep the licenses they were published under.
- `CITATION.cff` now names a single license; Zenodo could not archive v1.8, and two licenses there were the likely cause.
- **Paper:** the appendix states the new license; otherwise unchanged.

## v1.8 — 1 December 2026

- **Citation and archiving:** a `CITATION.cff` file; from this release on, every release is archived on Zenodo with a
  DOI.
- **Certificates:** the four 11-crossing orientations (L11n269 and L11n68) are now certified directly on the diagrams
  the genus table uses (`tools/exact_links_l11/`); L11n269 had been certified on LinkInfo's diagram before.
- `tools/links/link_explore2.py` can run on a sample of the links with a given crossing number (used for a 20% sample
  of the 14-crossing links).
- The paper text is unchanged.

## v1.7 — 30 November 2026 (evening)

- **Links:** L13n2337 is settled at genus 1 on another diagram (orientation-checked, saved), so every one of the 123
  orientations where our bound beats the classical invariants is now settled, covering 83 links.
- **A 4-genus table** (`tools/links/genus_table.csv.gz`, `tools/links/genus_table.py`): for all 75,386 oriented prime
  links with up to 13 crossings, the best lower bound and where it comes from, the best surface, and the exact genus
  where they agree (30,391 orientations; 28,300 with 12 or 13 crossings). No surface goes below any lower bound.
- The paper text is unchanged.

## v1.6 — 30 November 2026 (afternoon)

- **Links:** two of the three open orientations (L13n1987, L13n6141) are settled at genus 1, each on another diagram of
  the same oriented link (checked by the linking numbers and the Alexander polynomial; saved in
  `tools/links/unlink_hard3.json`). Now 122 of the 123 orientations are settled, covering 82 links. L13n2337 stays
  open (lower bound 1, best surface 2).
- **Check of the surface genus count against published data:** on LinkInfo's diagrams of all 4,188 oriented links with
  up to 11 crossings, none of our 4,122 surfaces has genus below LinkInfo's lower bound
  (`tools/links/linkinfo_upper.py`).
- The paper text is unchanged.

## v1.5 — 30 November 2026 (afternoon)

- **Exact 4-ball genus for links:** explicit surfaces from crossing changes and band moves at crossings
  (`tools/links/unlink_upper.py`, `tools/links/unlink_upper2.py`) settle 120 of the 123 orientations where our bound
  beats the classical invariants. 80 links (L11n269, L11n68, L12n1638, L12n1724, L12n1874, L12n2026 and 74 links with
  13 crossings) now have known genus: 1, or 2 in 11 cases. The unlink is proved by a diagram with no crossings; the
  genus count for these surfaces is our own (standard) argument and has not been reviewed.
- **Safety test of the link bounds:** on all 56,156 orientations of links with up to 13 crossings where our bound is
  positive, no surface found beats it; the same search settles 24,973 of them where the classical bounds suffice.
  (A first version applied band-move bounds to every orientation; a band move is oriented only for one orientation,
  and the test on known links caught this before anything was published.)
- **Paper:** s over F₂ for the 50 refined Whitehead doubles (32 have s = 2, 18 have s = 0), which closes the last open
  item of the AI review; one more sentence on crossing signs reworded.

## v1.4 — 30 November 2026

- **Links, 13 crossings:** all 57,822 oriented prime links with 13 crossings computed
  (`tools/links/link_explore2_13_13.csv.gz`). For 113 orientations of 77 links the refined 4-ball genus bound beats
  every classical bound we compared (0 to 1 in 102 cases, 1 to 2 in 11); all 226 values behind them are certified
  (`tools/exact_links_l13/`). 55 more orientations improve the bounds on the #ⁿCP² and #ⁿCP²-bar sides; those rest on
  s̃c⁺, which only our main program computes, and are not certified.
- The paper text is unchanged.

## v1.3 — 29 November 2026 (late night)

- **Paper:** a short "Idea of the proof" subsection in the introduction: the three steps of the proof of Theorem A
  (the cobordism from the balanced torus link, the cobordism inequality for the upward refinement, Ren's torus bound),
  which of them need new arguments, and where the work is. No result changes.

## v1.2 — 29 November 2026 (night)

- **Paper:** the remaining items of the AI referee report are fixed:
  - exact theorem numbers in the citations (Dunfield–Lipshitz–Schütz Thm 6.3 and Cor 6.6; Nakamura Lemma 3.5,
    Def 2.6 and Thm 3.3; Manolescu–Marengon–Sarkar–Willis Cor 1.9 and §6.1; the h = 1 version of Lipshitz–Sarkar
    Prop 2.1; Sarkar–Scaduto–Stoffregen Lemma 5.10 in arXiv v2; DLS §2.2 for the augmentation-kernel subcomplex);
  - the orientation convention for S³ = ∂X° stated explicitly, and the chirality of the fibre link computed directly
    from the Euler number instead of calibrated with the trefoil;
  - an unproved and unneeded sign construction removed from the split-union lemma;
  - indices added to a display in the proof of the cobordism inequality, "negative generalized crossing" defined, and
    the numerical reason the mirror-defined version fails added to its remark;
  - one sentence on the signs of crossing changes in the computations rephrased.
- Still open from the review: s over F₂ for the twisted Whitehead doubles.

## v1.1 — 29 November 2026 (evening)

- **Links, 12 crossings:** exact certificates for the six oriented links (L12n1638, L12n1724, L12n1874, L12n2026) where
  our bound gives 4-ball genus at least 1 and the classical invariants we computed give only 0
  (`tools/exact_links_l12/`).
- **LinkInfo, all links:** comparison on all 4,188 oriented links (`tools/links/linkinfo_compare_all.py`). L11n269
  stays the only link whose genus only our invariant settles. By our computation, classical invariants already give
  genus 1 for six entries that LinkInfo lists as 0 or 1 (L10n74, L11n274 and L11n448, two orientations each), and
  LinkInfo's value 0 for L11n459{1,1,1} contradicts s and the signatures computed from its own diagram.
- **Correction:** `tools/links/linkinfo_compare.py` gave a wrong reason for comparing only links with a connected
  linking graph (a surface can split along components with total linking number zero). No result changes: tubing the
  pieces of a surface together keeps its genus, so the genus bounds hold for all surfaces.
- **README:** a status table for every claim, and this file.
- The paper text is unchanged.

## v1.0 — 29 November 2026

First public release: the preprint draft *Refined Rasmussen invariants of H-slice knots, with an application to
Dunfield and Gong's exotic 4-sphere candidates*, the Lean skeleton, the independent implementations, the computation
scripts and their output tables.
