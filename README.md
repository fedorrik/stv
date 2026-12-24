# StV

Merge HOR monomer annotations into HOR units and report HOR structural variant (HOR-StV) statistics.

Requires Python 3.9+.

## Installation

Run `stv.sh` directly from the repository, or install the `stv` command with pip:

```bash
cd /path/to/stv
pip install .
```

## Usage

```bash
# Most frequent active (L) HOR per contig
stv monomers.bed.gz

# active_hor, hor, dhor and mixedAlpha regions defined by CenSat
stv monomers.bed.gz --censat censat.bed
```

Inputs must be sorted BED files; gzip compression is supported.

HOR monomer annotations can be created using HumAS-HMMER. [Here is my fork](https://github.com/fedorrik/HumAS-HMMER_for_AnVIL) of the [original tool](https://github.com/enigene/HumAS-HMMER), created by Lev Uralsky and Ivan Alexandrov.

The [CenSat annotation tool](https://github.com/kmiga/alphaAnnotation/tree/main/cenSatAnnotation), created by Hailey Loucks, aggregates HOR monomers into entire HOR arrays and incorporates RepeatMasker annotations to identify other centromeric repeats. Here it's used to define boundaries of different HOR arrays.

## Outputs

| File | Contents |
| --- | --- |
| `stv.bed` | BED9 variants with colors and numbering per contig |
| `stv_raw.bed` | BED9 variants before coloring and numbering |
| `stv_stats.tsv` | Variant counts and total for each contig |
| `stv_stats.table` | Variant-by-contig count matrix |
| `HOR_coords.bed` | Selected CenSat regions (CenSat mode only) |

In CenSat mode, the four main files include all active_hor, hor, dhor and mixedAlpha regions.
Each directory below contains the same four files (`stv.bed`, `stv_raw.bed`,
`stv_stats.tsv`, and `stv_stats.table`), plus a `HOR_coords.bed` listing its
selected CenSat regions:

| Directory | CenSat regions included |
| --- | --- |
| `active_hor/` | `active_hor(...)` regions |
| `hor/` | `hor(...)` regions, including sister-HOR mixtures |
| `mixedAlpha/` | `mixedAlpha(...)` regions only |
| `dhor/` | `dhor(...)` regions only |

Subsets follow CenSat labels, not the `L` suffix of the selected HOR. They are
filtered from the completed variants, preserving colors and numbering, with
statistics calculated separately for each subset. `HOR_coords.bed` lists all
selected regions, including mixedAlpha. Region reports also include selected
regions that produced no variants.

Use `--no-category-dirs` to write only the top-level reports. Existing category
directories are left untouched when this option is used.

## Method

Without CenSat, select the most frequent `L` HOR on each contig. With CenSat,
process each active_hor, hor, dhor or mixedAlpha region independently using fully contained monomers.
For mixedAlpha and comma-containing HOR labels (such as `S2C16H2-A,B`), select
the most frequent HOR in the span by monomer count, breaking ties by first
appearance. SF-only monomers do not participate in this choice. Regions without
HOR monomers produce no variants.

The selected HOR prefixes each variant name. Its monomers use just their numbers
after the dot; other HOR monomers retain their full HOR name and number. There
are no exclusions for comma-containing labels or `S4C20H7/8`.

Infer the maximum monomer number from the target HOR. Split variants before its
first or after its last monomer (reversed on the minus strand), at gaps exceeding
the threshold, and at strand changes. Retain foreign HOR and SF monomers in
CenSat variant names.

Collapse consecutive monomer numbers into ranges and compress cen1/5/19 dimer
repeats. Count variants per contig, normalize minus-strand notation and repeat
counts for statistics, then assign reproducible colors and numbering.

In CenSat mode, coloring frequencies are calculated within each array name
(the text inside the CenSat label's parentheses), pooling regions with the same
name across contigs. A normalized variant is common when it exceeds 10% of
variants in that group; otherwise it is rare. Mixed-array names remain separate
from their dominant HOR's other arrays. Rare variants receive bright colors by
default; `--highlight-common` reverses this. Category directories inherit these
colors. Without CenSat, coloring frequencies are calculated across the file.

## Author

Fedor Ryabov — [fedorrik1@gmail.com](mailto:fedorrik1@gmail.com)

## Citation

If you use StV, please cite:

Altemose, N. et al. (2022). **Complete genomic and epigenetic maps of human centromeres.** *Science*, 376(6588), eabl4178. [doi:10.1126/science.abl4178](https://doi.org/10.1126/science.abl4178).

Loucks, H et al. (planned for 2027). Once preprint or publication is available.
