# clover

R package for analyzing and visualizing nanopore tRNA sequencing data.

## Session Workflow (READ FIRST)

**At session start:** 1. Review `R/` directory to understand existing
patterns before adding code

**Before creating new functions:** 1. Check existing files in `R/` for
similar functionality 2. Follow established patterns (see Code Style
section below) 3. Add to existing files when appropriate rather than
creating new ones

**Before committing:** - \[ \] `devtools::document()` - regenerate
documentation - \[ \] `devtools::test()` - all tests pass - \[ \]
`devtools::check()` - no errors or warnings - \[ \] New exported
functions have roxygen2 documentation - \[ \] NAMESPACE updated if
exports changed

**At session end:** 1. Commit all changes with descriptive message

**File size limits:** - No files \> 5MB to git - Small sample data
(`.pod5`, `.bam`, etc.) OK in `inst/extdata/` if \< 1MB - Large test
data should be hosted externally and downloaded

## Project Overview

**Repository**: <https://github.com/rnabioco/clover> **Organization**:
RNA Bioscience Initiative, University of Colorado Anschutz **Status**:
Active development (v0.2.0.9000)

### Purpose

clover turns processed tRNA sequencing data into comparisons and
figures. It starts where the [aa-tRNA-seq
pipeline](https://github.com/rnabioco/aa-tRNA-seq-pipeline) ends, and
helps people answer four questions: - Which tRNAs became more or less
abundant? - Which tRNAs changed how much of them carries an amino acid
(charging)? - Where along a tRNA is there evidence that a chemical
modification changed? - Which modifications tend to occur together on
the same molecule?

Its developers are its main users today. Expect that to widen to people
with very different levels of experience, some of whom will run
AI-written code that they cannot check themselves.

**Objective:** anyone can compare any tRNA with any other, position by
position, across organisms, organelles and conditions, and clover says
plainly where a comparison stops making sense. Three goals lead
there: 1. Adding an organism is routine. 2. Every figure works for every
organism. 3. The limits are written down.

Full version: `vignettes/articles/purpose.Rmd`

### Design Principles

Use these to plan new work. They are a guide, not a list of fixes to
make to existing code. The reason for each one is in
`vignettes/articles/design-principles.Rmd`.

1.  Build for the aa-tRNA-seq pipeline first, and leave room for other
    data.
2.  Name and explain every input once, in one place.
3.  Keep loading separate from analysis.
4.  Fail loudly: say when a file, sample or tRNA is missing.
5.  Never let biological or genomic variability vanish silently: say
    when a tRNA or a position is left out.
6.  Say which question each statistic answers.
7.  Say when a comparison is not sound.
8.  Let a plot accept several kinds of input, and make it say which one
    it shows.
9.  Make a saved image explain itself.
10. Make the easiest path the correct one, for every organism.
11. Organize the documentation around the user’s question.
12. Give one starting path.

### Data Model

[`create_clover()`](https://rnabioco.github.io/clover/reference/create_clover.md)
returns a
[`SummarizedExperiment::SummarizedExperiment`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)
with: - `counts`: the only assay, reads per tRNA and sample - `colData`:
the sample table - `metadata`: separate tables for charging,
base-calling error rates and odds ratios, plus the pipeline
configuration and the reference sequences

Modification annotations come separately from
[`modomics_mods()`](https://rnabioco.github.io/clover/reference/modomics_mods.md).

## Development

### Build System

- **Documentation**: roxygen2 with markdown support
- **Testing**: testthat (edition 3)
- **Vignettes**: R Markdown with knitr
- **Website**: pkgdown with rbitemplate
- **Formatting**: Posit AIR

### Key Commands

``` r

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
- No S4 classes of our own; use Bioconductor’s `SummarizedExperiment`
- Pipe-friendly function design

### Documentation

- All exported functions require roxygen2 documentation
- Include `@param`, `@return`, `@export`, and `@examples` tags
- Use markdown in roxygen comments (`Roxygen: list(markdown = TRUE)`)

### Function Patterns

``` r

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

## Dependencies

`DESCRIPTION` is the list. The package builds on SummarizedExperiment,
S4Vectors and Biostrings from Bioconductor, and on the tidyverse.

## Testing

Tests live in `tests/testthat/`. Run with:

``` r

devtools::test()
testthat::test_file("tests/testthat/test-specific.R")
```

## File Structure

    R/                  # Source code
    src/                # C++ code (cpp11)
    man/                # Generated documentation (do not edit)
    tests/testthat/     # Unit tests
    vignettes/          # R Markdown vignettes
    data-raw/           # Scripts that build bundled data
    inst/extdata/       # Example data files
    pkgdown/            # Website configuration

## CI/CD

GitHub Actions workflows: - `R-CMD-check.yaml`: Package checks on Ubuntu
(R devel + release) - `pkgdown.yaml`: Documentation site deployment
