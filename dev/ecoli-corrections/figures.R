# Draw the figures in this folder from one clover checkout.
#
# Run once on devel and once on this branch:
#   Rscript dev/ecoli-corrections/figures.R <clover checkout> <out dir> before
#   Rscript dev/ecoli-corrections/figures.R <clover checkout> <out dir> after

args <- commandArgs(TRUE)
label <- args[3]
suppressMessages({
  pkgload::load_all(args[1], quiet = TRUE)
  library(dplyr)
  library(ggplot2)
})
out <- function(name) file.path(args[2], paste0(name, "-", label, ".png"))
png_out <- function(name, width, height) {
  ragg::agg_png(out(name), width, height, units = "in", res = 200)
}

fasta <- clover_example("ecoli/trna_only.fa.gz")
sprinzl <- read_sprinzl_coords(
  clover_example("sprinzl/ecoliK12_global_coords.tsv.gz")
)
mods <- suppressWarnings(suppressMessages(
  modomics_mods(fasta, "Escherichia coli")
))
results <- suppressMessages(read_pipeline_results(
  clover_example("ecoli/config.yaml"),
  types = c("charging", "bcerror", "odds_ratios")
))
condition <- function(x) ifelse(grepl("ctl", x), "ctl", "inf")

# 1. Error profile from the six per-sample files, with known modifications
errors <- results$bcerror |>
  mutate(condition = condition(sample_id)) |>
  summarise(mean_error = mean(error_rate), .by = c(ref, pos, condition))
one <- "host-tRNA-Ala-GGC-1-1"
png_out("1-error-positions", 7, 2.8)
print(
  plot_bcerror_profile(errors, refs = one, mods = mods) +
    scale_x_continuous(breaks = seq(0, 150, 10))
)
invisible(dev.off())

# 2. Volcano plot
se <- suppressMessages(create_clover(
  clover_example("ecoli/config.yaml"),
  types = "charging",
  sample_info = data.frame(
    sample_id = unique(results$bcerror$sample_id),
    condition = condition(unique(results$bcerror$sample_id))
  )
))
dds <- suppressMessages(run_deseq(
  SummarizedExperiment::assay(se, "counts"),
  as.data.frame(SummarizedExperiment::colData(se)),
  design = ~condition
))
res <- tidy_deseq_results(dds, contrast = c("condition", "inf", "ctl"))
saveRDS(res, file.path(args[2], paste0("volcano-", label, ".rds")))
png_out("2-volcano-axis", 6, 4)
set.seed(1)
print(plot_volcano(res))
invisible(dev.off())

# 3. Chord diagram of one tRNA in one sample
pairs <- filter(results$odds_ratios, sample_id == "wt-15-ctl-02", ref == one)
png_out("3-chord-colors", 6, 6)
plot_chord_or(
  pairs,
  sprinzl_coords = filter(sprinzl, trna_id == "tRNA-Ala-GGC-1-1")
)
invisible(dev.off())

# 4. Error profile of conditions that are not called ctl and inf
summary <- readRDS(clover_example("ecoli/bcerror_summary.rds"))$bcerror_summary
png_out("4-condition-colors", 7, 2.8)
print(plot_bcerror_profile(summary, refs = "host-tRNA-Phe-GAA-1-1"))
invisible(dev.off())

# 5. Initiator tRNA with its known modifications
svg <- plot_tRNA_structure(
  "tRNA-fMet-CAT",
  "Escherichia coli",
  modifications = mods |>
    filter(ref == "host-tRNA-fMet-CAT-1-1") |>
    distinct(pos, mod1)
)
file.copy(svg, file.path(args[2], paste0("5-initiator-", label, ".svg")), TRUE)
