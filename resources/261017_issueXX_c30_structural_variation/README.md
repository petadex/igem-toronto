# Structural variation and catalytic residues across the 30% centroids

Lead: Dennis Zhu
Issue: #XX (to open)
Start: 2026-10-17
Status: pilots done on component 2 (cutinases) and component 12 (trypsin-like); full run pending, meant
for the cluster

## Question

PETadex v1.1 now has a predicted structure for every 30% identity centroid (22,235 of them, see
`s3://petadex-protein-structures/petadex-v1.1-60pid-centroids-structures/30pid/`). Within each
catalytic component, where do these structures vary, and does the catalytic machinery hold?

Three things we want out of it:

1. A multiple structural alignment (MSTA) per component, shown as a heatmap of residues against
   alignment columns with the catalytic residues marked.
2. Variation per residue (sequence entropy, structural deviation, column LDDT) painted onto a reference
   structure, so the variable and conserved regions can be seen around the active site.
3. A structure-based check of every centroid's catalytic residues, compared with the per-ORF HMM call.
   The HMM call gives residue letters but no positions, and some of them are non-canonical (`{G,D,H}`,
   `{S,D,C}`, ...). Structure can tell a real substitution from an HMM misplacement.

## Data

| input | where |
|---|---|
| 30% centroid structures (ESMFold2, or AlphaFold DB for 224) | `30pid/c30_structure_index.tsv`, column `structure_key` |
| 30% centroid sequences | `30pid/c30_centroids.faa` |
| catalytic domain per centroid: HMM, domain coordinates, residue letters | HF `petadex/petadex-corpus-full`, `layers/catalytic_domains.parquet` |
| reference enzymes: structure, catalytic positions | HF `dims/plasticome_reference.parquet`; structures `s3://petadex/petadex.v260701/1_pazy_cleaning/plasticome_structures/PL*.cif` |

Copies of the small tables are in `data/inputs/` (gitignored).

## Method

| step | script | what it does |
|---|---|---|
| 0 | `00_pick_references.py` | picks a reference structure per component, by homology (DIAMOND, catalytic domain vs the 57 plasticome reference sequences), preferring one whose catalytic letters match the component's majority HMM call. Writes `references.tsv` |
| 1 | `01_prepare.py` | fetches each centroid's structure, trims it to the HMM catalytic domain, drops domains with mean pLDDT under 70 |
| 2 | `02_msta.sh` | FoldMason MSTA (100 refinement iterations, fixed seed so reruns are identical) with per-column LDDT and an HTML viewer; Foldseek exhaustive all-vs-all with TM-align scoring; and a pairwise TM-align of the reference against every centroid |
| 3 | `03_analyze.py` | superposes each centroid on the reference using its own pairwise TM-align alignment, then checks each MSTA row against that alignment by residue pairing. Per column: amino acid entropy (also weighted by cluster size), gap fraction, FoldMason column LDDT, CA RMSF. Per centroid: the residue in each catalytic column, the residue nearest in 3D to each reference catalytic residue after a local refit on the active site, and whether a His side chain sits within 4 A of the nucleophile |
| 4 | `04_plots.py` | the figures below, plus a 3D viewer and a ChimeraX script |

Two choices worth knowing about:

- **The reference numbering is not the component numbering.** `plasticome_reference` labels its rows
  C001, C002, ... but those are not the HMM component numbers (component 11 is trypsin-like, C011 is a
  cytochrome c). Step 0 exists because of this.
- **Catalytic residues are transferred two ways.** By MSTA column (what the alignment says) and by
  geometry (what sits at the same place in 3D after superposition). They disagree exactly where the
  alignment is weak, and in the pilot the geometric call is the one to trust (below).
- **The superposition does not come from the MSTA.** The first version fitted each centroid on its
  MSTA-paired residues. For distant members (TM-score about 0.5) that fit failed outright: in
  component 12 it left half the centroids 17 to 25 A off, which made the column RMSF meaningless and
  turned canonical triads into "missing" ones. Fitting on the pairwise TM-align alignment instead, then
  refitting on residues within 12 A of the catalytic centre before the 3D call, fixes it. The MSTA rows
  are then checked against the pairwise alignment: a row that pairs fewer than 80% of its residues the
  same way (within 2 residues) is treated as misregistered and left out of the RMSF (10 of 91 rows in
  component 2, 3 of 68 in component 12).
- **Catalytic roles come from the residue letters.** Script 03 assigns catalytic roles from the residue
  letters, so a triad listed H-D-S (trypsin) or out of sequence order (PL51, S174 S150 K72) is read
  correctly. The HMM call has letters but no positions, so it is compared as a set of letters.

## Pilot: component 2, cutinases, reference PL79

101 centroids in the component, 91 kept (10 under pLDDT 70), catalytic domains 74 to 248 aa.
Reference PL79, a fungal cutinase, catalytic triad S126, D181, H194. Step 0 picks the same reference
independently (49 of the 101 centroids hit it best). MSTA overall LDDT 0.30.

Figures, in `plots/`:

- `c2_msta_heatmap.png`: rows are centroids in guide-tree order, columns are PL79 positions. Top
  tracks: entropy, CA RMSF, column LDDT, with the catalytic columns in black. Upper panel: residue
  identical to PL79 or not. Lower panel: CA deviation from the column mean after superposition. The
  left strip is the structure-based catalytic verdict. The right panel lists each centroid's triad from
  the MSTA column and from 3D, with 3D letters in orange where the two differ.
- `c2_tm_heatmap.png`: pairwise TM-score, average-linkage order, same verdict strip.
- `c2_structure_tracks.png`: the three per-residue metrics along PL79.
- `c2_structure.html`: PL79 in 3D, coloured by RMSF, entropy or column LDDT, catalytic residues as
  sticks. Open it in a browser.
- `c2_chimerax.cxc`: the same colouring for a publication render in ChimeraX.

### What the pilot shows

**The fold core is conserved and the loops around the active site are not.** Over PL79 100 to 155
(the strands and helices that carry the nucleophile elbow) the median CA RMSF is 0.9 A and the column
LDDT 0.76. Over 185 to 205, the loop that carries the catalytic His, the median RMSF is 7.1 A and the
LDDT 0.48. The other variable stretches (about 50 to 90 and 157 to 170) also line the cleft. The
nucleophile and acid columns are nearly invariant in sequence (entropy 0.22 and 0.02); the His column
is not (0.58), but mostly because the alignment slips there, see the next point.

**MSTA columns are not a reliable way to read the His.** By MSTA column alone, 42 of 91 centroids
have the canonical S-D-H, and 32 disagree with their HMM call. By geometry, 64 are canonical, and 65
have a His within 4 A of the nucleophile. Of the 32 disagreements, 21 are canonical in 3D: the His
is there, but in a loop the alignment places one or two columns off. For the full run, the geometric
verdict should be the primary call and the MSTA column the cross-check.

**Some substitutions look real.** Eleven centroids have a non-canonical residue where both the HMM and
the structure agree:

| centroid | ORFs in cluster | triad | note |
|---|---|---|---|
| c30_2022 | 448 | G-D-H | Ser nucleophile replaced by Gly |
| c30_7625 | 101 | A-D-H | Ser replaced by Ala |
| c30_18715 | 64 | F-D-P | nucleophile and base both gone |
| c30_1842 | 44 | G-D-H | |
| c30_19575 | 26 | A-D-H | |
| c30_5037 | 12 | A-D-Y | nucleophile and base both changed |
| c30_21357 | 6 | T-D-H | Thr can still act as a nucleophile |
| c30_11551 | 4 | Q-D-H | |
| c30_15618, c30_7855, c30_7467 | 4, 2, 2 | A-D-H, G-D-H, G-D-H | |

A Gly or Ala at the nucleophile position removes the hydroxyl the mechanism needs, so these clusters are
candidates for catalytically inactive homologs. They are not one clade: on the TM-score heatmap they
sit throughout the tree, which points to repeated loss, or a shared artefact worth ruling out.

**Some centroids have no His at the base position, and they look like one pattern.** 14 have nothing
within 3 A of the reference His. Eight of them read S-D-nothing, with the Ser and Asp superposed under
1 A and the nearest residue to the His site 4.5 to 5.3 A away, which is too regular to be noise: the
His loop sits in a different conformation, or the base comes from another position. The largest is
c30_3932, which heads 3,579 ORFs, the biggest 30% cluster in this component (HMM call S-D-C, no His
within 4 A of the Ser). Next is c30_7185 (343 ORFs, HMM call S-D-H). These are the first structures to
open by hand.

## Pilot: component 12, trypsin-like, reference PL557

69 centroids, 68 kept, reference PL557 with catalytic triad H220, D246, S323. MSTA overall LDDT 0.37.
Same figures in `plots/c12_*`.

**The catalytic triad is invariant.** The three catalytic columns have entropy 0.03, and after the
local refit 65 of 68 centroids are canonical in 3D, with 66 showing a His within 4 A of the Ser.
The triad residues superpose to 0.85 to 1.5 A RMSF across the component.

**Two substitutions, both confirmed by structure and HMM.** c30_4211 (12 ORFs) reads D-D-L: no His
and no Ser, so the triad is gone entirely. c30_17872 (5 ORFs) reads H-G-S, with the acid Asp replaced
by Gly. c30_15211 (32 ORFs) has nothing at any catalytic site, but its TM-score to PL557 is 0.32, so it
is probably not a true member of this fold and belongs in the "check the component assignment" pile
rather than the substitution pile.

**PL557 carries an N-terminal region the catalytic domain does not.** PL557 residues 58 to 188 align to
most centroids, but their CA deviation is off the scale (above 12 A): the region moves as a block
relative to the catalytic domain. That is domain placement, not local variation, and it should be
read separately from the catalytic domain (190 onward), where the variation sits at 1 to 6 A in the
surface loops.

**What component 12 changed in the method.** This is the component that exposed the superposition
problem described under Method. Before the fix it reported 19 canonical triads and 35 "missing"
sites; after it, 65 and 1. Every misleading call came from the fit, not from the structures.

## Discussion points

1. **Which call do we trust?** The pilot argues for geometry over alignment for catalytic residues, and
   for treating the HMM letter calls as unverified until a structure agrees. Is that the rule we want to
   apply to the database annotation, not just this analysis?
2. **Are the Gly/Ala nucleophile clusters inactive?** They are the most direct prediction this analysis
   makes. Ways to test it: check the raw ORFs for the substitution (rule out a frameshift or sequencing
   error in the centroid), look for a compensating Ser or Cys nearby in 3D, and if one is a large
   cluster, it is a cheap expression target as a negative control for activity assays.
3. **Is variation at the active-site loops where specificity lives?** The variable loops line the
   substrate cleft. If PETai activity labels can be joined to these clusters, the per-column metrics
   become features: does variation at specific loop positions separate active from inactive enzymes?
4. **Weighting.** Entropy is computed both unweighted (one vote per 30% cluster) and weighted by ORF
   count. Logan-derived clusters dominate ORF counts, so the two can tell different stories. Which one
   goes on the figure should be decided per question.
5. **How different are the components in how much they hold the triad?** Component 12 keeps its triad
   in 65 of 68 centroids; component 2 in 64 of 91. Trypsin-like proteases sit in a rigid two-barrel
   fold with the triad spread across both barrels, while the cutinase His rides a flexible loop. If
   that difference holds across the full run, "how often is the catalytic machinery intact" becomes a
   per-fold property worth reporting next to cluster counts.
6. **Which centroids belong in the component at all?** c30_15211 (TM-score 0.32 to its reference) is
   the sort of member that should be flagged before any per-residue statistic is computed. The full run
   records `tm_to_ref` for every centroid, so a threshold (say 0.4) can be applied and the outliers
   listed as a check on the HMM component assignment.
7. **Is 30% the right level for an MSTA?** At 30% identity the component MSTA LDDT is 0.30, and
   flexible loops align poorly. The 60% set (1.8M structures) is available, but it is not realistic for
   an MSTA. A middle option is to align the 30% centroids, then place each one's 60% children onto that
   alignment, so variation within a 30% cluster can be read too.

## Caveats

- ESMFold2, single sequence, no MSA. Confident loops are still predictions; a substitution call is a
  hypothesis, not an observation.
- 224 of the 30% structures are AlphaFold DB models, not ESMFold2. They are mixed in as is.
- The pLDDT 70 filter drops low-confidence domains, which can bias against unusual folds.
- References can carry regions the centroids place differently (PL557's N-terminal region). Per-column
  RMSF over such a region measures domain placement, not local structure; read it separately.
- The 3D call takes the residue whose CA is nearest the reference catalytic CA, within 3 A, after a
  local refit. Distances of 2 to 3 A are borderline and are listed in `geo_dist` for every centroid.
- A 30% centroid stands for its cluster, not for every member. A substitution in the centroid does not
  mean every member has it.
- These are the v1.1 30% clusters (2026-05-26), not the 2026-10-15 catalytic-core re-clustering.
- References come from sequence homology. Five components need a reference picked by hand, because
  their chemistry is not a Ser triad or their residues are listed in a different order: c10 (amidase,
  K-S-S), c14 (cupredoxin, copper site), c16 (Lcp), c19 (uricase-like), c34 (2 centroids).

## Full run

Run on the cluster: about 22,000 structure downloads (~3.5 GB), FoldMason on up to ~5,000 structures
in the largest component (c22), and an exhaustive Foldseek all-vs-all per component. Components with
fewer than 10 centroids are skipped. Heatmaps show at most 300 rows (every non-canonical centroid,
then the largest clusters); the metrics use every centroid.

```bash
# on the cluster, from this folder; needs foldmason, foldseek, diamond, python with biopython numpy
# pandas scipy matplotlib; and AWS read access to s3://petadex for the PL reference structures
PY=python BIN=$(dirname $(which foldmason)) bash scripts/run_all.sh
```

Prompt for a Claude Code session on the cluster:

> In `resources/261017_issueXX_c30_structural_variation/`, read `README.md`, then run
> `scripts/run_all.sh` under a batch job (16 cores, 64 GB, 24 h). Copy `data/inputs/` from the laptop
> first or regenerate it as described in the README. Before the full run, rerun component 2 and check
> that its outputs match the pilot numbers in the README. For c22, check FoldMason's memory use and
> split the job if needed. When done, sync `plots/`, `references.tsv` and every
> `data/c*/analysis/` to `s3://petadex/c30-structural-variation/`, and summarise per component: number
> of centroids, MSTA LDDT, and the counts of each catalytic verdict.

## Files

```
README.md                 this file
references.tsv            reference picked per component, with why
scripts/00..04, run_all   the pipeline
data/inputs/              input tables (gitignored)
data/c<K>/                per component: centroids.tsv, structs/, msta/, analysis/ (gitignored)
plots/                    figures, 3D viewer, ChimeraX script
```
