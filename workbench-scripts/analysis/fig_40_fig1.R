# fig_40_fig1.R
# Purpose: Draws Fig. 1 (a, unique P/LP variants by gene; b, P/LP carriers by gene and genetic ancestry)
#          and exports the panel b plotted values.
# Reported in: Fig. 1; Source Data, Fig. 1b
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/fig_40_fig1.R
#
# Panel b draws ONLY the gene-by-ancestry cells that the released Source Data
# ("Fig 1b", outputs/fig1_gene_by_ancestry.csv) gives as exact counts (all >= 20).
# Cells released as "*" / ">=20" (complementary suppression: DSG2, LMNA, TNNT2
# European; PKP2, DSP Admixed American; TTN South Asian) and cells never listed
# (< 20) are NOT drawn; they fall into the white balance inside the per-gene total
# outline (= Fig 1a n_carriers / 413,843).
# Disclosure check: for every gene the unplotted balance (total - drawn cells)
# must be 0 or >= 20, so no bar isolates a cell (or a sum of cells) below 20,
# and every drawn segment is a number already released in the Source Data.
# Plotted metric: segment length = ancestry-specific carriers of the gene / full
# genotyped cohort (N = 413,843) x 100, so segments sum to the gene's overall
# carrier percentage. This is NOT the within-ancestry rate in the Source Data
# column carrier_rate_pct.
.libPaths(c(path.expand("~/R/library"), .libPaths()))
suppressPackageStartupMessages({ library(tidyverse); library(patchwork) })
source("tools/aou_report.R")
OUTDIR <- "outputs/figures"; dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

pg <- read_csv("outputs/fig1_per_gene.csv", show_col_types = FALSE, na = character()) |>
  mutate(across(c(n_variants, pct_of_variants, n_carriers, carrier_pct_cohort), as.numeric))
anc_raw <- read_csv("outputs/fig1_gene_by_ancestry.csv", show_col_types = FALSE,
                    na = character(), col_types = cols(.default = "c"))
DENOM <- 413843

# Released Fig 1a totals (public, Source Data) - the drawn outline must equal them.
PUB_TOT <- c(TTN = 1423, MYBPC3 = 596, PKP2 = 433, MYH7 = 398, SCN5A = 313, DSP = 160,
             FLNC = 96, TNNI3 = 72, `Other genes` = 57, TNNT2 = 52, LMNA = 49, DSG2 = 27, MYL3 = 22)
stopifnot(setequal(pg$gene, names(PUB_TOT)), all(pg$n_carriers == PUB_TOT[pg$gene]))
report("Fig 1a totals equal released Source Data: PASS")

# The Workbench table holds exact counts for every listed cell; the released Source
# Data masks six of them ("*" / ">=20") by complementary suppression. Draw ONLY the
# 21 cells released as exact counts, and assert they equal the released numbers.
PUB_EXACT <- tribble(~gene, ~ancestry, ~pub,
  "DSP","afr",34, "DSP","eur",99, "FLNC","eur",69, "MYBPC3","afr",112, "MYBPC3","amr",98,
  "MYBPC3","eur",364, "MYH7","afr",74, "MYH7","amr",55, "MYH7","eur",239, "MYL3","amr",22,
  "Other genes","eur",25, "PKP2","afr",158, "PKP2","eur",222, "SCN5A","afr",96, "SCN5A","amr",51,
  "SCN5A","eur",142, "TNNI3","eur",43, "TTN","afr",283, "TTN","amr",256, "TTN","eas",35, "TTN","eur",813)
PUB_SUPPRESSED <- tribble(~gene, ~ancestry,
  "DSG2","eur", "DSP","amr", "LMNA","eur", "PKP2","amr", "TNNT2","eur", "TTN","sas")
anc <- anc_raw |>
  mutate(n_num = suppressWarnings(as.numeric(n_carriers))) |>
  left_join(PUB_EXACT, by = c("gene", "ancestry")) |>
  mutate(released_exact = !is.na(pub))
stopifnot(nrow(anc) == nrow(PUB_EXACT) + nrow(PUB_SUPPRESSED),
          nrow(semi_join(anc, PUB_SUPPRESSED, by = c("gene", "ancestry"))) == nrow(PUB_SUPPRESSED),
          all(anc$n_num[anc$released_exact] == anc$pub[anc$released_exact]))
report("drawn cells equal the released Source Data exact counts: PASS")
report("Fig 1b source rows:", nrow(anc), "| exact (drawn):", sum(anc$released_exact),
       "| suppressed (not drawn):", sum(!anc$released_exact))
drawn <- anc |> filter(released_exact) |> transmute(gene, ancestry, n_carriers = n_num)
stopifnot(all(drawn$n_carriers >= MIN_CELL))

bal <- pg |> select(gene, total = n_carriers) |>
  left_join(drawn |> group_by(gene) |> summarise(drawn_sum = sum(n_carriers)), by = "gene") |>
  mutate(drawn_sum = replace_na(drawn_sum, 0), balance = total - drawn_sum)
stopifnot(all(bal$balance >= 0), all(bal$balance == 0 | bal$balance >= MIN_CELL))
report("per-gene unplotted balance is 0 or >= 20 for all", nrow(bal), "genes: PASS")

source("tools/fig_style_local.R")
DARK <- "#155F82"; TAN <- "#ECD6CA"
theme_fig1 <- function() theme_minimal(base_size = 13) +
  theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
        panel.grid.major.x = element_line(colour = "grey88", linewidth = 0.4),
        axis.text.y = element_text(face = "italic", colour = "black"),
        axis.text.x = element_text(colour = "black"),
        axis.title.x = element_text(colour = "black", size = rel(0.92)),
        axis.title.y = element_blank(), axis.ticks = element_blank(),
        plot.title = element_text(hjust = 0.5, size = rel(0.98)), legend.position = "none")

pgA <- pg |> arrange(pct_of_variants) |>
  mutate(lab = sprintf("%s (n=%d)", gene, n_variants), lab = factor(lab, levels = lab))
pA <- ggplot(pgA, aes(pct_of_variants, lab)) + geom_col(fill = DARK, width = 0.72) +
  scale_x_continuous("Variants, %", expand = expansion(mult = c(0, 0.04))) +
  labs(title = "Unique P/LP variants, by gene") + theme_fig1()

pgB <- pg |> arrange(carrier_pct_cohort) |> mutate(gene = factor(gene, levels = gene))
gene_ord <- levels(pgB$gene)
ancC <- drawn |> mutate(rate = n_carriers / DENOM * 100,
                        ancestry = recode(ancestry, !!!LAB_ANCESTRY))
assert_mapped(PAL_ANCESTRY[as.character(ancC$ancestry)], "Panel b ancestry fill")
ancC <- ancC |> mutate(gene = factor(gene, levels = gene_ord),
                       ancestry = factor(ancestry, levels = intersect(ANCESTRY_LEVELS, unique(as.character(ancestry)))))
tot <- pgB |> transmute(gene = factor(as.character(gene), levels = gene_ord), rate = carrier_pct_cohort)
pC <- ggplot(ancC, aes(rate, gene, fill = ancestry)) +
  geom_col(width = 0.72, colour = STROKE_NEUTRAL, linewidth = 0.12) +
  geom_col(data = tot, aes(rate, gene), inherit.aes = FALSE,
           fill = NA, colour = "grey30", linewidth = 0.38, width = 0.72) +
  scale_y_discrete(drop = FALSE) +
  scale_fill_manual(NULL, values = PAL_ANCESTRY, drop = TRUE) +
  scale_x_continuous("Individuals, %", expand = expansion(mult = c(0, 0.04))) +
  labs(title = "P/LP carriers, by genetic ancestry") + theme_fig1() +
  theme(legend.position = "inside", legend.position.inside = c(0.72, 0.20),
        legend.background = element_rect(fill = "white", colour = "grey70", linewidth = 0.3),
        legend.key.size = unit(0.9, "lines"), legend.text = element_text(size = rel(0.85)))

fig1 <- (pA | pC) + plot_annotation(tag_levels = "a", tag_suffix = ".") &
  theme(plot.tag = element_text(face = "bold", size = 15))
ggsave(file.path(OUTDIR, "Fig1_gene_distribution.png"), fig1, width = 11, height = 6.4, dpi = 300, bg = "white")
ggsave(file.path(OUTDIR, "Fig1_gene_distribution.pdf"), fig1, width = 11, height = 6.4, device = cairo_pdf, bg = "white")
report("wrote Fig1 png/pdf")

# Source Data: panel b exactly as drawn.
sd <- bind_rows(
  ancC |> transmute(gene = as.character(gene), element = "ancestry segment",
                    ancestry = as.character(ancestry), n_carriers = as.character(n_carriers),
                    plotted_pct_of_full_cohort = round(rate, 4)),
  tot |> transmute(gene = as.character(gene), element = "gene total (outline)", ancestry = "All",
                   n_carriers = as.character(PUB_TOT[as.character(gene)]),
                   plotted_pct_of_full_cohort = round(rate, 4))) |>
  mutate(denominator = "full genotyped cohort, N = 413,843") |>
  arrange(factor(gene, levels = rev(gene_ord)), desc(element == "gene total (outline)"), ancestry)
stopifnot(all(as.numeric(sd$n_carriers) >= MIN_CELL))
write_csv(sd, file.path(OUTDIR, "SourceData_Fig1b_plotted_values.csv"))
report("SourceData Fig1b:", nrow(sd), "rows; all counts >= 20: PASS")
report("done")
