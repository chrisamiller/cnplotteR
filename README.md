# cnplot

Copy-number plots in R with ggplot2. It reads segments (five-column or CNVkit
`.cns`) and optional bin-level evidence (CNVkit `.cnr`, or tumor/normal
read-count windows), and draws any of these:

- a genome-wide overview of the segments;
- one page per chromosome, with bins drawn as points;
- one page per region.

![Genome-wide example](docs/example_genome.png)
![Chromosome example: CNVkit segments and bins](docs/example_chr17.png)

## Layout

| Path | Purpose |
|---|---|
| `R/genomes.R` | Built-in chromosome lengths and `.genome` file reading |
| `R/read.R` | Readers for segments, windows/bins and BED files, with format detection |
| `R/transform.R` | Chromosome naming, subsetting, coordinates, thinning and other data work |
| `R/plot.R` | ggplot2 plots: genome view, chromosome/region view, coverage tracks |
| `R/pages.R` | `load_evidence()` and `build_pages()`: everything for one sample, used by the CLI |
| `cnplot.R` | Command-line script |
| `tests/` | testthat suite. `tests/testthat/fixtures/` holds small inputs, including real CNVkit chr17 excerpts |
| `cn_segs.tsv` | Real example segments (log2 ratios, hg38) |
| `archive/` | Earlier base-graphics scripts (`cnplot_GMTfree.R`, `plotSegs.R`, `PlotSegments.R`), kept for reference |

## Requirements

R 4.1 or later, with `ggplot2`, `patchwork`, `data.table` and `optparse`.
`ggrepel` is optional; when it is installed, gene labels don't overlap. The
tests need `testthat` (3rd edition) and `withr`.

## Command line

```sh
## genome-wide view of segments (format and log2-vs-CN are auto-detected)
Rscript cnplot.R -s cn_segs.tsv -o genome.pdf --title "Sample 1"

## CNVkit output: one page per chromosome, with the bins as points
Rscript cnplot.R -s sample.cns -w sample.cnr --view chroms -o chroms.pdf

## genome page followed by every chromosome
Rscript cnplot.R -s sample.cns -w sample.cnr --view both -o all.pdf

## one region (chr:start:end or chr:start-end, commas allowed)
Rscript cnplot.R -s sample.cns -w sample.cnr -r chr8:120,000,000:135,000,000 \
    -a genes.bed -o myc.pdf

## one page per region in a BED file, each padded by 1 Mb
Rscript cnplot.R -s sample.cns -w sample.cnr -R regions.bed --pad 1e6 -o regions.pdf

## tumor/normal read-count windows: coverage tracks plus per-window CN
Rscript cnplot.R -s segs.tsv -w tumor.wind,normal.wind --view chroms \
    -g gaps.bed -o covg.pdf

## mouse, or any genome from a file of chromosome lengths
Rscript cnplot.R -s mouse.cns -G mm10 -o mouse.pdf
Rscript cnplot.R -s segs.tsv -G my_assembly.genome -o out.pdf
```

Run `Rscript cnplot.R --help` to see every option. The most useful ones:

| Option | Default | Meaning |
|---|---|---|
| `--view` | `genome` | `genome` (segments only), `chroms` (one page per chromosome, with bins) or `both` |
| `-r/--region` | | Plot one region instead of a view: `chr1:12345:98775`, `chr1:12345-98775` or `chr1` |
| `-R/--regions-bed` | | Plot each BED region on its own page; the 4th column, if any, is the page title |
| `--pad` | 0 | bp added to each side of plotted regions |
| `-G/--genome` | `hg38` | A built-in build (below), or a `.genome` file of `chr<TAB>length` |
| `--sample-sex` | | `male`/`M` or `female`/`F`, any case: sets each chromosome's expected copy number (see [Sample sex](#sample-sex)) |
| `--male-reference` | off | The CNVkit reference was built with `-y`, so log2 0 on chrX means 1 copy |
| `-w/--windows` | | A CNVkit `.cnr`, one read-count file, or `tumor,normal` read-count files |
| `-H/--highlights` | | BED of regions to shade gold |
| `-a/--annotations` | | BED with a label column; draws labeled lines to the segment beneath |
| `--value-type` | `auto` | Five-column values: `auto`, `cn` or `log2` (`--log2` is shorthand) |
| `--purity` | 1 | Tumor purity; CN is rescaled as 2 + (CN - 2) / purity |
| `--gain` / `--loss` | 2.5 / 1.5 | CN thresholds for coloring gains (red) and losses (blue) |
| `--ymin` / `--ymax` | data range | Y-axis limits; values beyond them are drawn at the edge. Chromosome and region pages always show at least 0–4 and grow upwards to fit the data |
| `--min-width` | 2e6 | Genome view: widen segments narrower than this so focal events stay visible |
| `--widen-above` | 1e5 | Genome view: leave segments shorter than this unwidened (likely noise) |
| `--max-points` | 5000 | Most bin points per page; denser bins are summarized by medians |

### Built-in genomes

The built-in lengths cover autosomes, X and Y only, with no alt contigs,
random/unplaced contigs or chrM. They come from UCSC `chrom.sizes`.

| `-G` value | Assembly | Naming |
|---|---|---|
| `hg18`, `ncbi36` | NCBI36 | `chr1` |
| `hg19`, `grch37` | GRCh37 | `chr1` |
| `b37` | GRCh37 | `1` |
| `hg38`, `grch38`, `b38` | GRCh38 | `chr1` |
| `t2t-chm13`, `t2t`, `chm13`, `hs1` | T2T-CHM13 v2.0 | `chr1` |
| `mm9` | NCBI37 | `chr1` |
| `mm10`, `grcm38` | GRCm38 | `chr1` |
| `mm39`, `grcm39` | GRCm39 | `chr1` |

Chromosome naming is matched automatically. A file using `1` plotted against
`hg38` becomes `chr1`, and a file using `chr1` plotted against `b37` becomes
`1`. Rows on chromosomes the genome lacks, such as chrM, alt contigs or
chrY with `--sample-sex female`, are dropped with a message.

### Sample sex

Without `--sample-sex`, every chromosome is expected to have 2 copies, so a
normal male X is drawn as a loss.

| `--sample-sex` | Expected copies | chrY |
|---|---|---|
| (not given) | 2 everywhere | kept |
| `female` | 2 everywhere, including X | dropped |
| `male` | 1 on X and Y, 2 on autosomes | kept |

The expected copy number does three things:

- **Baseline:** the reference line and the base of each genome-view bar sit
  at the expected copy number, so a male's X and Y are drawn from 1.
- **Gain/loss calls:** `--gain` and `--loss` keep the same margin from the
  expected copy number. With the defaults, a male X is a gain above 1.5 and
  a loss below 0.5.
- **Purity:** `--purity` dilutes towards the expected copy number, so an
  impure haploid X is pulled towards 1, not 2.

Converting log2 ratios to copy number does not depend on `--sample-sex`. It
depends on the reference the ratios were computed against:

| Input | log2 = 0 means |
|---|---|
| CNVkit `.cns`/`.cnr` (default) | 2 copies of autosomes and X, 1 copy of Y |
| CNVkit with `--male-reference` (reference built with `cnvkit.py reference -y`) | 2 copies of autosomes, 1 of X and Y |
| Five-column log2 | 2 copies everywhere |

So with CNVkit's default reference, a normal male (X at log2 -1, Y at 0)
comes out at 1 copy of each and is neutral with `--sample-sex male`. A normal
female is 2 copies of X and is neutral with `--sample-sex female`.

Paired tumor/normal read-count windows assume the normal is a matched
sample of the same sex. A male's X and Y ratios are about 1, so they are
scaled by 1/2.

## Input formats

All files are tab-separated. Leading lines starting with `#` are ignored.

**Segments** (`-s`). The format is detected automatically:

- **CNVkit `.cns`**: a header containing `chromosome start end log2` (and
  `probes`). Values are log2 ratios against CNVkit's reference (see
  [Sample sex](#sample-sex)).
- **Five columns**: `chr start end nbins value`, with an optional header.
  The value is treated as log2 if any value is negative or the median is
  below 1; otherwise it is treated as copy number. Override this with
  `--value-type`.

Log2 ratios are converted with CN = reference copies × 2^log2. That is 2
copies everywhere, except chrY (and chrX with `--male-reference`) in CNVkit
files.

**Windows/bins** (`-w`):

- **CNVkit `.cnr`**: per-bin log2 ratios, drawn as grey points behind the
  segments. It must be the only window file.
- **One read-count file**: a header, then `Chr Start count...`. All count
  columns (e.g. one per library) are summed. It is drawn as a coverage track
  below the segments.
- **Two read-count files** (`tumor,normal`): normal and tumor coverage
  tracks, plus per-window CN = 2 × (tumor / ratio) / normal drawn as points.
  The ratio is the genome-wide tumor/normal read ratio, so both tracks share
  a scale.

Bins appear on chromosome and region pages only. The genome view always
shows segments alone.

**Corrected windows** (`-c`): `Chr Start CN` with a header; extra per-window
copy-number points.

**BED files** (`-R`, `-H`, `-a`, `-g`): `chr start end [label]`. `track` and
`browser` lines are skipped. Gaps are shaded grey, highlights gold.

**Genome file** (`-G file`): `chr<TAB>length`, as used by bedtools. Extra
columns and a header row are ignored. Every listed contig is used, alts
included, so trim the file to the chromosomes you want. Row order sets
plotting order.

## Migrating from the old scripts

From `cnplot_GMTfree.R` (positional
`out.pdf segs corrected tumor.wind normal.wind gaps entrypoints`):

```sh
Rscript cnplot.R -o out.pdf -s segs --view chroms -c corrected \
    -w tumor.wind,normal.wind -g gaps -G entrypoints
```

From `plotSegs.R`: `Rscript cnplot.R -s segs -o out.pdf` gives the same
genome-wide overview. Its `lowResMin`/`lowResMax` settings are now
`--widen-above` and `--min-width`.

From the first version of `cnplot.R`:

| Old | New |
|---|---|
| `-e/--entrypoints file` | `-G file` |
| `-t tumor.wind -n normal.wind` | `-w tumor.wind,normal.wind` |
| `--pages genome/chroms/both` | `--view genome/chroms/both` |
| `--pages chr:start-end` | `-r chr:start-end` |
| `--log2` required for log2 input | auto-detected (`--log2` still works) |
| `--min-width` default 3e6 | 2e6, plus `--widen-above` 1e5 |

Other differences from the original scripts:

- Window files are read with `data.table::fread`, so `sqldf` is no longer
  needed.
- Gains and losses default to thresholds of 2.5 / 1.5. The old coverage mode
  used 2 / 2, which colored every segment; pass `--gain 2 --loss 2` to get
  that back.
- Non-finite values (`Inf`, `NA`) in window files are dropped automatically.

## Using from R

```r
for (f in list.files("R", full.names = TRUE)) source(f)

## the high-level path the CLI uses
ev <- load_evidence("sample.cns", windows = "sample.cnr", genome = "hg38")
pages <- build_pages(ev, view = "both", title = "Sample 1")
write_plots_pdf(pages, "sample.pdf")

## or build individual plots, which are ordinary ggplot objects
segs <- read_segments("cn_segs.tsv", purity = 0.8)
genome <- get_genome("hg38")
p <- plot_genome(segs, genome, title = "Sample 1", ymax = 4)
p + ggplot2::theme(text = ggplot2::element_text(size = 14))

bins <- read_windows("sample.cnr")
plot_chromosome(segs, "chr17", genome, xmin = 0, xmax = 30e6, cn_points = bins)
```

Main functions:

- **Genomes:** `get_genome()`, `list_genomes()`, `read_genome_file()`,
  `load_genome()`, `add_expected_cn()`
- **Input:** `read_segments()`, `read_windows()`, `read_regions()`,
  `parse_region()`
- **Transforms:** `log2_to_cn()`, `cnvkit_reference_cn()`,
  `adjust_for_purity()`,
  `harmonize_chr_names()`, `drop_unknown_chromosomes()`, `classify_cn()`,
  `subset_region()`, `windows_to_cn()`, `thin_points()`,
  `widen_small_features()`
- **Plots:** `plot_genome()`, `plot_chromosome()`,
  `plot_chromosome_with_tracks()` (returns a patchwork when there are tracks),
  `plot_coverage_track()`, `write_plots_pdf()`
- **Pages:** `load_evidence()`, `read_plot_regions()`, `build_pages()`

A roxygen-style comment block above each function describes its arguments.

## Tests

```sh
Rscript tests/testthat.R
```

The suite covers:

- the built-in genome totals and aliases;
- format detection for every input type;
- the transforms;
- every plot type, checked against its layer data;
- each `--view`, region and window combination, through `load_evidence()`
  and `build_pages()`;
- the command-line script end to end, on both the five-column and the CNVkit
  fixtures.

## Notes on the example data

`cn_segs.tsv` holds log2 ratios on hg38. Its chrY segments are around -12
(no coverage), so by default chrY shows as a deep loss. With
`--sample-sex female`, those rows are dropped.

Performance: a whole-genome CNVkit `.cnr` with 1.4M bins renders all 24
chromosome pages in about 9 seconds, giving a 6 MB PDF. Each page holds at
most `--max-points` points.
