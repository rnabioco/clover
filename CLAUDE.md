# clover

R package for analyzing and visualizing nanopore tRNA sequencing data.

## Session Workflow (READ FIRST)

**At session start:**
1. Review `R/` directory to understand existing patterns before adding code

**Before creating new functions:**
1. Check existing files in `R/` for similar functionality
2. Follow established patterns (see Code Style section below)
3. Add to existing files when appropriate rather than creating new ones

**Before committing:**
- [ ] `devtools::document()` - regenerate documentation
- [ ] `devtools::test()` - all tests pass
- [ ] `devtools::check()` - no errors or warnings
- [ ] New exported functions have roxygen2 documentation
- [ ] NAMESPACE updated if exports changed

**At session end:**
1. Commit all changes with descriptive message

**File size limits:**
- No files > 5MB to git
- Small sample data (`.pod5`, `.bam`, etc.) OK in `inst/extdata/` if < 1MB
- Large test data should be hosted externally and downloaded

## Project Overview

**Repository**: https://github.com/rnabioco/clover
**Organization**: RNA Bioscience Initiative, University of Colorado Anschutz
**Status**: Active development (version in `DESCRIPTION`)

### Purpose

clover provides tools for:
- Differential expression analysis of tRNAs
- Base-calling error rate analysis and visualization
- tRNA modification detection and comparison
- Visualization including heatmaps and secondary structure diagrams

### Data Model

`create_clover()` returns a `SummarizedExperiment::SummarizedExperiment` with:
- one assay, `counts`: expression levels per tRNA
- `rowData`: `ref` and `seq_length`
- `colData`: the sample sheet
- `metadata`: `config`, `charging`, `bcerror`, `odds_ratios` and `fasta`, when available

Base-calling error rates are a tibble in `metadata(se)$bcerror`, not an assay. Modification annotations come separately from `modomics_mods()`.

## Development

### Build System

- **Documentation**: roxygen2 with markdown support
- **Testing**: testthat (edition 3)
- **Vignettes**: R Markdown with knitr
- **Website**: pkgdown with rbitemplate
- **Formatting**: Posit AIR

### Key Commands

```r
# Install dependencies
pak::pak("rnabioco/clover")

# Build documentation
devtools::document()

# Run tests
devtools::test()

# Check package
devtools::check()

# Build pkgdown site
pkgdown::build_site()
```

### Branch Strategy

- `devel`: Main development branch (CI target)
- Feature branches for new work

## Code Style

### R Conventions

- Use tidyverse style (dplyr, tidyr, ggplot2)
- roxygen2 for all exported functions
- No S4 classes of our own; use Bioconductor's `SummarizedExperiment`
- Pipe-friendly function design

### Documentation

- All exported functions require roxygen2 documentation
- Include `@param`, `@return`, `@export`, and `@examples` tags
- Use markdown in roxygen comments (`Roxygen: list(markdown = TRUE)`)

### Function Patterns

```r
# Exported function with roxygen2
#' Brief description
#'
#' @param arg description
#' @return description
#' @export
#' @examples
#' example_code()
function_name <- function(arg) {
  # implementation
}
```

### Plots say what they leave out

A plot must never drop data silently. When a plot function cannot place a tRNA, base, modification or pair, it must:

1. List what is missing with `new_left_out()` in `R/left-out.R`, with the reason.
2. Report it with `inform_left_out()`, or `add_plot_note()` for a ggplot, which also adds the text below the plot.
3. Take a `show_left_out = TRUE` argument that turns the line off.
4. Stop with an error when no tRNA name matches, instead of drawing an empty plot.

Look up Sprinzl positions with `place_bases()` rather than a join. Every plot says what data it shows and what it leaves out, in one text under it: build the first line with `source_line()` and add both with `add_plot_note()`. Functions that read or compare data record the source with `record_source()`. Add every new `plot_*()` function to the test "every plot says what it shows and leaves out" in `tests/testthat/test-left-out.R`, which fails until you do.

## Dependencies

`DESCRIPTION` is the list. The package builds on SummarizedExperiment, S4Vectors and Biostrings from Bioconductor, and on the tidyverse.

## Testing

Tests live in `tests/testthat/`. Run with:

```r
devtools::test()
testthat::test_file("tests/testthat/test-specific.R")
```

## File Structure

```
R/                  # Source code
src/                # C++ code (cpp11)
man/                # Generated documentation (do not edit)
tests/testthat/     # Unit tests
vignettes/          # R Markdown vignettes
data-raw/           # Scripts that build bundled data
inst/extdata/       # Example data files
pkgdown/            # Website configuration
```

## CI/CD

GitHub Actions workflows:
- `R-CMD-check.yaml`: Package checks on Ubuntu (R devel + release)
- `pkgdown.yaml`: Documentation site deployment
