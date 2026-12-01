# Refined Rasmussen invariants of H-slice knots

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24714564.svg)](https://doi.org/10.5281/zenodo.24714564)

*with an application to Dunfield and Gong's exotic 4-sphere candidates*

Mert Avci · preprint draft, 29 November 2026 · **[Paper (PDF)](paper/main.pdf)** · project page: [mertavci.se](https://mertavci.se)

Code, data and proofs from a two-week AI-assisted experiment on refined Rasmussen invariants, H-slice knots and
Dunfield–Gong's exotic 4-sphere candidates.

> **Status.** The proofs and computations were developed with an AI assistant (Claude, by Anthropic). They have been
> checked by AI reviewers, by an independent reimplementation of the invariants and by a Lean skeleton of the proof
> logic, but **not yet by a human expert**. Please read the results as claims. The content may still change in the
> coming weeks; corrections are very welcome as GitHub issues.

## Results

Write $\tilde s_c$ for the complete reduced refinement of Rasmussen's invariant defined by Dunfield, Lipshitz and
Schütz (computed by Schütz's KnotJob).

- **H-slice knots.** If $K$ is H-slice in a punctured $\\#^n\mathbb{CP}^2$, then $\tilde s_c(K)\ge 0$. This is the
  refined analogue of the theorem of Manolescu, Marengon, Sarkar and Willis for Rasmussen's $s$.
- **Genus.** If $K$ bounds a null-homologous surface of genus $g$ there, then $\tilde s_c(K)\ge -2g$.
- **Annuli.** If $K_0$ and $K_1$ cobound a null-homologous annulus in $(S^3\times I)\\#\mathbb{CP}^2$, from $K_0$ to
  $K_1$, then $\tilde s_c(K_1)\ge\tilde s_c(K_0)$.
- **Dunfield–Gong's candidates.** With Nakamura's transfer lemma and computer calculations of $\tilde s_c$ on
  zero-surgery friends, the knots 16n68278, 17nh_0010647 and 18nh_00098198 of Dunfield and Gong's Theorem 1.12 are
  not smoothly slice. Together with Oliveira-Smith's proof that the fourth knot is slice, none of the four routes to
  an exotic 4-sphere in that theorem remains open.
- **A limit.** $\tilde s_c$, and every invariant of the Dunfield–Lipshitz–Schütz local equivalence class, vanishes on
  knots that are slice in a homotopy 4-ball which becomes standard both after adding a $\mathbb{CP}^2$ summand and
  after adding a $\overline{\mathbb{CP}^2}$ summand, so these invariants cannot detect such exotic 4-spheres.
- **Computations.** 147 knots with at most 15 crossings on which our inequality is an obstruction while $\tau$, all
  Levine–Tristram signatures, $s$ over $\mathbb{Q}$, $\mathbb{F}_2$, $\mathbb{F}_3$ and Ren's $Sq^1$-refined $s$
  are not; 284 knots for which the genus version improves the known genus bounds; tests on twisted Whitehead
  doubles; and a search for exotic $\\#^n\mathbb{CP}^2$ among Dunfield and Gong's 78,507 zero-surgery friends,
  which found no candidate.

### Beyond the paper (exploratory)

Extending $\tilde s_c$ and its upward version $\tilde s_c^{+}$ to based links gives lower bounds on the Euler
characteristic of connected surfaces bounded by a link. These link bounds are our own derivation from the paper's
cobordism inequality; since v1.9 they are proved in Section 8 of the paper, but nobody has reviewed them yet. We computed them for
every prime link with up to 12 crossings and compared them with $s$ over $\mathbb{Q}$, $\mathbb{F}_2$,
$\mathbb{F}_3$, the Levine–Tristram signatures and LinkInfo. One outcome: for the orientations {0,0}, {1,0} and
{1,1} of the three-component link L11n269, LinkInfo lists the smooth four-genus as [0,1]; our bound gives at least 1,
so it is 1. The invariant values behind this were confirmed by a third, exact implementation with checkable
certificates (`tools/exact_links/`).

At 12 crossings, for six orientations of the links L12n1638, L12n1724, L12n1874 and L12n2026, our bound shows that every surface they bound in the 4-ball has genus at least 1, while the classical invariants above give only 0. These values are certified as well (`tools/exact_links_l12/`). LinkInfo stops at 11 crossings, so we do not know yet whether the genus of these links is exactly 1. (The bounds are proved for connected surfaces; tubing the pieces of a surface together does not change its genus, so the genus bounds hold for all surfaces.)

At 13 crossings the effect grows: for 113 orientations of 77 links, our bound beats every classical bound we compared,
raising the lower bound on the 4-ball genus by one (from 0 to 1 in 102 cases, from 1 to 2 in 11). All the values behind
it are certified (`tools/exact_links_l13/`; the full table is `tools/links/link_explore2_13_13.csv.gz`). On the
$\\#^n\mathbb{CP}^2$ and $\\#^n\overline{\mathbb{CP}^2}$ sides there are 55 more such orientations, but they rest on
$\tilde s_c^{+}$, which only our main program computes, so they are not certified.

Upper bounds come from explicit surfaces: changing or resolving a few crossings turns the link into the unlink, which is
proved by a diagram with no crossings after simplification, and the number and kind of operations give the genus of
the surface (`tools/links/unlink_upper.py`, `tools/links/unlink_upper2.py`). This settles all 123 orientations
where our bound beats the classical invariants (three of them on another diagram of the link, saved in
`tools/links/unlink_hard3.json`): 83 links (L11n269, L11n68, the four 12-crossing links and the 77 at 13
crossings) now have known smooth 4-ball genus, 1 or (in 11 cases) 2, and in each of them the classical invariants
we computed give one less. As a test of our link bounds, the same search ran on all 56,156 orientations of links with
up to 13 crossings where our bound is positive: no surface beats it, and it settles the genus of 24,973 of them where
the classical bounds already suffice (`tools/links/unlink_upper2_all.csv`). The genus count for these surfaces is our
own (standard) argument and has not been reviewed, but it agrees with published data: on LinkInfo's own diagrams of
all 4,188 oriented links with up to 11 crossings, none of our 4,122 surfaces has genus below LinkInfo's lower bound
(`tools/links/linkinfo_upper.csv`).

**A 4-genus table.** `tools/links/genus_table.csv.gz` lists, for all 75,386 oriented prime links with up to 13
crossings in SnapPy's table, the best lower bound (from s over Q, F2 and F3, from the Levine–Tristram signatures, or
from our refined bound) and which invariant gives it, the best surface we found, and the exact genus where the two
agree: 30,391 orientations, 28,300 of them with 12 or 13 crossings, beyond LinkInfo's range. No surface goes below any
lower bound. Caveats: 267 exact values rely on the signature bound alone, whose form we took from a secondary source;
123 rely on our refined bound, which is unreviewed; the genus count for the surfaces is ours, but agrees with LinkInfo.

## Status of each claim

No result has been checked by a human expert yet. "AI review" means a referee report written by Claude Opus, after
which we fixed the gaps it found. The Lean skeleton (`lean/`) checks that the theorems follow from 35 named inputs; it
does not check the inputs themselves.

| Claim | Kind | Checks so far |
|---|---|---|
| $\tilde s_c(K)\ge 0$ for H-slice knots in $\\#^n\mathbb{CP}^2$ (Theorem A) | Proof | Two AI review rounds; the gaps they found were fixed; Lean skeleton |
| One-way rule along null-homologous annuli (Theorem B) | Proof | Two AI review rounds; the gaps they found were fixed; Lean skeleton |
| Genus version, $\tilde s_c(K)\ge -2g$ (Theorem 6.9) | Proof | One AI review round; Lean skeleton |
| Dunfield and Gong's three knots are not slice (Corollary C) | Proof and computation | Deduction AI-reviewed; the decisive values have exact certificates, checked by a separate program, relative to the chain complexes KnotJob builds (`tools/exact/`); chirality checked independently |
| The limit theorem (Corollary D) | Proof | AI-reviewed; rests on a result of Dunfield, Lipshitz and Schütz. That the Gluck twists fall under it was not reviewed |
| 147 knots where our inequality obstructs and the standard invariants we compared do not | Computation | KnotJob; an independent program agrees with KnotJob on about 13,000 knots |
| 284 knots where the genus version beats the standard bounds we compared | Computation | KnotJob and SnapPy; criteria and numbers rechecked by an AI reviewer |
| No exotic $\\#^n\mathbb{CP}^2$ candidate among 78,507 zero-surgery friends | Computation | A negative result; wider searches are still running |
| Genus bounds for links (Section 8) | Proof | Written up with proof in v1.9; not reviewed yet |
| Genus of the surfaces built from crossing changes and band moves (Section 8) | Proof | Written up with proof in v1.9; not reviewed yet; agrees with LinkInfo's data |
| L11n269 has 4-ball genus 1 | Computation and the link bounds | Values certified by a third, exact implementation (`tools/exact_links/`); the link bounds are unreviewed |
| Four 12-crossing links have 4-ball genus exactly 1 | Computation, the link bounds and explicit surfaces | Lower bounds certified (`tools/exact_links_l12/`); surfaces checked by computer (`tools/links/unlink_upper2.py`); the link bounds and the genus count for the surfaces are unreviewed |
| 77 links with 13 crossings (113 orientations) have better 4-ball genus bounds than the classical invariants give; the exact genus is known for all of them | Computation, the link bounds and explicit surfaces | Lower bounds certified (`tools/exact_links_l13/`); surfaces checked by computer; the link bounds and the genus count for the surfaces are unreviewed |
| 55 more 13-crossing orientations with better bounds in $\\#^n\mathbb{CP}^2$ or $\\#^n\overline{\mathbb{CP}^2}$ | Computation and the link bounds | Rest on $\tilde s_c^{+}$, which only our main program computes; not certified |
| No surface beats our link bounds (56,156 orientations with up to 13 crossings) | Computation | A consistency test of the link bounds, not a proof (`tools/links/unlink_upper2_all.csv`) |
| Our surfaces never go below LinkInfo's published lower bounds (4,122 surfaces, links with up to 11 crossings) | Computation | A check of the genus count for the surfaces against independent data (`tools/links/linkinfo_upper.csv`) |
| A table of the 4-ball genus of links up to 13 crossings: exact for 30,391 of 75,386 oriented links | Computation | Lower bounds from s, the signatures (form from a secondary source; 267 exact values rely on it alone) and our refined bounds; upper bounds from explicit surfaces; no surface goes below any bound (`tools/links/genus_table.csv.gz`) |

Versions: every release is tagged and kept under [Releases](https://github.com/MertAvci/refined-s-hslice/releases);
the changes are listed in [`HISTORY.md`](HISTORY.md).

## Repository map

| Path | Contents |
|---|---|
| `paper/` | LaTeX source (`main.tex`, `sections/`) and the compiled `main.pdf` |
| `lean/` | Lean 4 skeleton of the proof logic: the main theorems derived from 35 named inputs (the facts the paper proves or cites), a toy model showing the inputs are consistent, and a mutation test. `SKELETON.md` is the trust table |
| `independent/clean_room_program/` | Independent reimplementation of $\tilde s_c$ and $\tilde s_c^{+}$ for knots and based links (Java), written without access to the expected values |
| `tools/exact/` | Exact certificates for $\tilde s_c$ from KnotJob dumps, independent certificate checkers, and the dual trick for mirrors |
| `tools/exact_links/` | A third, exact implementation for links, with certificates and a checker |
| `tools/fastfinish/` | FastFinish, a faster last step for large KnotJob computations, and the twist-family runs |
| `tools/scan/` | Scans over knot tables: the 147 knots, the genus comparison (284 knots), Whitehead doubles and more |
| `tools/torus/` | Checks of the torus-link facts taken from Ren's work |
| `tools/rbg/` | RBG links and transfer signs (Nakamura's lemma), validated on Dunfield and Gong's published RBG links |
| `tools/zf/` | The search for exotic $\\#^n\mathbb{CP}^2$ among zero-surgery friends |
| `tools/links/` | The link exploration and the comparison with LinkInfo |

Every script starts with a docstring that says what it computes and where it writes its output. The output tables
are included (the large ones gzipped).

## Reproducing

Requirements: Python 3.11+ with [SnapPy](https://snappy.computop.org) and numpy; Java 21 or newer;
[KnotJob](https://www.maths.dur.ac.uk/users/dirk.schuetz/knotjob.html) by Dirk Schütz (not included); tectonic for
the paper; Lean 4 with lake for `lean/`.

```sh
cd paper && tectonic -X compile main.tex            # the paper
cd lean/spc4lean && lake build                      # the Lean skeleton (then lean/mutation_test.sh)
cd independent/clean_room_program && ./build.sh     # khi.jar, the independent implementation
```

The scripts were run in our working directory `~/spc4-lab` and refer to it by path: KnotJob at
`~/spc4-lab/tools/KnotJob/KnotJob.jar`, and the Java binary and `khi.jar` in constants near the top of the scripts
(for example `tools/links/link_explore.py`). Adjust these to your setup. Dunfield and Gong's data are not
redistributed here; the scripts that read them expect a copy under `data/dg_dataverse/`.

## Credits

- Dirk Schütz's [KnotJob](https://www.maths.dur.ac.uk/users/dirk.schuetz/knotjob.html) (GPL-3.0) did most of the
  Khovanov computations; `tools/fastfinish/` and `tools/exact/` work with its internal complexes.
- [SnapPy and spherogram](https://snappy.computop.org) by Culler, Dunfield, Goerner and Weeks.
- Nathan Dunfield and Sherry Gong: the zero-surgery friend data, their `find_0_friends.py` (ported without Sage in
  `tools/zf/friend_finder.py`) and their super-special RBG links (used for validation in `tools/rbg/`).
- [KnotInfo and LinkInfo](https://knotinfo.org) by Charles Livingston and Allison H. Moore, read through the
  `database_knotinfo` package.
- The mathematics builds on work of Dunfield, Lipshitz and Schütz; Manolescu, Marengon, Sarkar and Willis; Ren;
  Nakamura; Oliveira-Smith; Lipshitz and Sarkar; and others. Full references are in the paper.

## License

Everything in this repository is dedicated to the public domain under **CC0 1.0** (see [`LICENSE`](LICENSE)): anyone may
use, copy, change and share it for any purpose, without asking and without conditions. Credit is welcome (see
[`CITATION.cff`](CITATION.cff)) but not required.

The one exception is `tools/fastfinish/src`, which extends KnotJob and contains code copied from it; it stays under
KnotJob's license, GPL-3.0 (see [`tools/fastfinish/src/LICENSE`](tools/fastfinish/src/LICENSE)). Dunfield and Gong's
code and data, which our friend and RBG searches port, are themselves CC0 (doi:10.7910/DVN/YBDTBT). Releases up to v1.8
keep the licenses they were published under (GPL-3.0 for code, CC BY 4.0 for text and data).

## Citation

```bibtex
@misc{avci2026refined,
  author = {Avci, Mert},
  title  = {Refined {R}asmussen invariants of {H}-slice knots, with an application to
            {D}unfield and {G}ong's exotic 4-sphere candidates},
  year   = {2026},
  doi    = {10.5281/zenodo.24714564},
  note   = {Preprint draft, \url{https://github.com/MertAvci/refined-s-hslice}}
}
```

The DOI always points to the latest version; each release also has its own DOI on
[Zenodo](https://doi.org/10.5281/zenodo.24714564).
