# cnplot

Copy-number segment plots in R with ggplot2: a genome-wide overview, a page
per chromosome, or a zoomed region, optionally stacked above tumor/normal
read-depth tracks.

![Genome-wide example](docs/example_genome.png)
![Chromosome example](docs/example_chr17.png)

## Layout

| Path | Purpose |
|---|---|
| `R/cnplot.R` | Function library (reading, transforming, plotting). `source()` it to use from R. |
| `cnplot.R` | Command-line script wrapping the library. |
| `tests/` | testthat suite; `tests/testthat/fixtures/` holds small synthetic inputs. |
| `cn_segs.tsv` | Real example segments (log2 ratios, hg38). |
| `archive/` | Earlier base-graphics versions, kept for reference (including `cnplot_GMTfree.R`). |

## Requirements

R >= 4.1 with `ggplot2`, `patchwork`, `data.table` and `optparse`.
`ggrepel` is optional and is used for non-overlapping gene labels when
installed. Tests need `testthat` (3e) and `withr`.

## Command line

```sh
## genome-wide plot from log2 ratios, using built-in hg38 lengths
Rscript cnplot.R -s cn_segs.tsv --log2 -o genome.pdf --title "Sample 1"

## genome page plus one page per chromosome
Rscript cnplot.R -s cn_segs.tsv --log2 -o all.pdf --pages both

## zoom into a region and label genes
Rscript cnplot.R -s cn_segs.tsv --log2 -o myc.pdf \
    --pages chr8:120,000,000-135,000,000 --annotations genes.bed

## per-chromosome pages with coverage tracks (replaces the old
## positional-argument interface of cnplot_GMTfree.R)
Rscript cnplot.R -s alts.paired.dat -o covg.pdf --pages chroms \
    -c rd.bins.dat -t tumor.wind -n normal.wind \
    -g gaps.bed -e entrypoints.male
```

Run `Rscript cnplot.R --help` for every option. The most useful ones:

| Option | Default | Meaning |
|---|---|---|
| `--log2` | off | Column 5 is a log2 ratio; converted with CN = 2 * 2^log2 |
| `--purity` | 1 | Tumor purity; CN is rescaled as 2 + (CN - 2) / purity |
| `--pages` | `genome` | `genome`, `chroms`, `both`, or a region `chr:start-end` |
| `-e/--entrypoints` | built-in hg38 | Chromosome lengths file; also sets chromosome order |
| `--sex` | `male` | For built-in hg38: `female` drops chrY |
| `--gain` / `--loss` | 2.5 / 1.5 | CN thresholds for coloring gains (red) and losses (blue) |
| `--ymin` / `--ymax` | data range | Y-axis limits; values beyond them are drawn at the edge |
| `--min-width` | 3e6 | Widen genome-view segments narrower than this many bp so focal events stay visible |
| `--hide-neutral` | off | Draw only gains and losses |

### Migrating from `cnplot_GMTfree.R`

The old script took seven positional arguments
(`out.pdf segs corrected tumor.wind normal.wind gaps entrypoints`) and drew one
page per chromosome with coverage tracks. The equivalent is the last example
above. Differences:

- Window files are read with `data.table::fread` instead of `sqldf`, so the
  `sqldf` dependency is gone. Very large window files are read into memory
  once, instead of being queried per chromosome.
- Gains and losses default to thresholds of 2.5 / 1.5. The old coverage mode
  used 2 / 2, which colored every segment; pass `--gain 2 --loss 2` to get
  that back.
- Non-finite corrected-window values (`Inf`, `NA`) are dropped automatically.

## Input formats

All files are tab-separated. Lines starting with `#` are ignored.

**Segments** (`-s`): five columns, with an optional header row whose first
field is `chrom`/`chr`:

```
chr1    10000     140418    61    0.190342
chr     start     end       nbins value (CN, or log2 with --log2)
```

**Entrypoints** (`-e`): `chr  length  ploidy`, no header. Every chromosome in
the segment file must appear here; the script stops with a list of any that
don't (a common cause is `chr1` vs `1` naming).

**Window files** (`-t`, `-n`, `-c`): header row, then `Chr  Start  count...`.
Any number of count columns (e.g. one per library) are summed. For
`--corrected-windows` the third column is a per-window copy-number estimate,
drawn as grey points behind the segments. Tumor depth is divided by the
genome-wide tumor/normal read ratio so both tracks share a scale.

**Region files** (`-g`, `--highlights`, `--annotations`): BED-style
`chr  start  end`, plus a fourth `label` column for annotations. Gaps are
shaded grey, highlights gold, and annotations get a label with a leader line
to the segment beneath them.

## Using from R

```r
source("R/cnplot.R")

segs <- read_segments("cn_segs.tsv", value_type = "log2", purity = 0.8)
entrypoints <- get_hg38_entrypoints("male")

p <- plot_genome(segs, entrypoints, title = "Sample 1", ymax = 4)
p + ggplot2::theme(text = ggplot2::element_text(size = 14))  ## still a ggplot

plot_chromosome(segs, "chr17", entrypoints, xmin = 0, xmax = 30e6)

write_plots_pdf(list(p, plot_chromosome(segs, "chr8", entrypoints)),
                "plots.pdf", width = 12, height = 6)
```

Main functions:

- **Input:** `read_segments()`, `read_entrypoints()`, `get_hg38_entrypoints()`,
  `read_windows()`, `read_regions()`, `parse_region()`
- **Transforms:** `log2_to_cn()`, `adjust_for_purity()`, `classify_cn()`,
  `subset_region()`, `add_genome_coords()`, `widen_small_features()`,
  `compute_tumor_normal_ratio()`
- **Plots:** `plot_genome()`, `plot_chromosome()`,
  `plot_chromosome_with_coverage()` (returns a patchwork),
  `plot_coverage_track()`, `write_plots_pdf()`

Each function has a roxygen-style comment block in `R/cnplot.R` describing its
arguments.

## Tests

```sh
Rscript tests/testthat.R
```

The suite covers the readers and transforms (using small synthetic fixtures),
builds every plot type and checks its layer data, renders the real
`cn_segs.tsv` to PDF, and runs the command-line script end to end, including
the coverage-track path.

## Notes on the example data

`cn_segs.tsv` holds log2 ratios. Its chrY segments are around -12 (no
coverage), so with the default `--sex male` chrY shows as a deep loss.
`--sex female` drops chrY from the built-in lengths, so it only works with
segment files that have no chrY rows. Ploidy in the
entrypoints file isn't yet used to set per-chromosome baselines; every
chromosome is drawn against a baseline of 2.
