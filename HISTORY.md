# Version history

Every release is tagged, and older versions stay available under
[Releases](https://github.com/MertAvci/refined-s-hslice/releases). Corrections are recorded here as new versions.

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
