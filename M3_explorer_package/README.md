# mouse_stroke_all — gene association explorer

Spatial gene–gene associations (Stereo-seq, M3 `r15in5` O matrices) for **niche 0
contralateral** and **niche 8 ipsilateral** at every time point, with snRNA-seq gene–gene
z-scores from the matching nuclei time point beside them. Change `--gene` to explore any gene.

Built 2026-11-12 by `pons_rank/build_explorer_package.py` (claude_spatial repo).

## Quick start

```bash
cd M3_explorer_package
python explore_gene.py --find piezo          # search gene names (mouse symbols, e.g. Gfap)
python explore_gene.py --gene Piezo1 --list  # where the gene is, and how many detections
python explore_gene.py --gene Piezo1         # all time points x both niches
python explore_gene.py --gene Gfap --units Niche_8_ipsi --groups C_D1,C_D3 --top 60
```

Needs Python 3 with numpy, pandas, scipy and matplotlib (any recent version). Matrices are
memory-mapped, so a run needs ~1 GB RAM and takes seconds per page. On Jan's Mac:
`/Users/jan/miniforge3/envs/spatial/bin/python`.

Options: `--groups` (default all), `--units` (default both), `--top` partners per page (40),
`--min-det` detections a gene needs in a niche to be tested (200), `--sn-d2 D1` to borrow a
nuclei day for the D2 groups (there are no D2 nuclei), `--out` output folder
(default `results/<gene>/`).

## What is in here

```
data/spatial/<group>/<niche>/O.npy            gene x gene observed association (float32)
                            /permstats.npz    genes, detections per gene, field sums -> the z
                            /meta.npz         genes, per-section counts, build parameters
data/snrna/sn_z_<day>.npy (+ _genes.npy, .json)   nuclei gene x gene z, one per time point
explore_gene.py
```

| group | sections pooled | nuclei day used |
|---|---|---|
| C_D1 | C-D1-1..5 | D1 |
| C_D2 | C-D2_1..4 | none (no D2 nuclei) |
| C_D3 | C-D3-1..5 | D3 |
| C_D7 | C-D7-1..5 | D7 |
| KO_D2 | KO-D2_5..8 (GFAP KO) | none |

Nuclei days available: Naive, D1, D3, D7, D14, D28 (4 samples each). There are no spatial
O matrices for D14/D28 yet, so those nuclei days are included for later use only.

## What the numbers mean

**Spatial O.** `O[g,h]` = sum over every detection q of g and every detection p of h with
5 px < distance < 15 px of the linear taper (15 − d)/15. 1 px = 0.5 µm, so this is a ~15 µm
neighbourhood across (about one cell), with the innermost 5 px (2.5 µm) excluded. All
detections are used (no subsampling); sections are pooled by summing.

**Spatial z** (computed from O + permstats, standardised on one gene's field):
- `z_fwd`  gene → query, standardised on the QUERY's field
- `z_rev`  query → gene, standardised on the GENE's field
- `z_sym`  their mean — the bar, and the ranking

Lines on the plot: dashed z = 2; dotted red = Bonferroni (two-sided 0.05 / genes tested,
z ≈ 4.6 here). **Both are indicative.** The analytic null is narrower than the real one,
increasingly so for very abundant genes, and the share of genes clearing z = 2 is typically
4–9 %, not 2.3 %. Read the top of the ranking and the Bonferroni set, not the size of the
z ≥ 2 list. A gene with few detections (Piezo2: ~130) gives a broad, noisy tail.

**snRNA-seq z** (left bars): M1's estimator per nuclei sample — for conditioning gene i,
compare gene j's mean count in nuclei with i detected vs without, keep it only if it is ≥ 10×
richer, then z-score per column. Per-day matrix = median over that day's samples (genes in
≥ 2 of 4 samples). Two directions: "query nuclei rich in gene" and "gene's nuclei rich in
query". The 10× bar zeroes most pairs, so most values sit near 0; a value ≥ 2 is strong
support. Nuclei report which CELLS co-express; the spatial z reports what lies within
~15 µm — they answer different questions and need not agree.

**Summary heatmap** (`<gene>_summary.png`): every column's top 8 partners, with the z in every
(time point, niche); `[n/N]` = columns where z ≥ 2. Consistency across time points means
more than any single large z.

## Caveats

- KO_D2 is a different genotype (GFAP KO); compare it to C_D2, not to the time course.
- Niche 8 ipsi is the lesion; immune genes dominate many lesion lists simply by being there.
- Gene symbols are mouse (`Gfap`, not `GFAP`). Mitochondrial and ribosomal genes were removed
  before the matrices were built.
