#!/usr/bin/env Rscript
## generate_readme_figures.R
##
## Regenerates the six README figures from the public data in
## inst/scripts/real_data, using the package functions throughout.
##
## Data
##   Bendall et al. (2023) Nat. Commun. 14:272 -- all_variants_filtered.tsv,
##     AvgCoverage.all, Transmission_pairs.csv
##     (github.com/lauringlab/SARS-CoV-2_VOC_transmission_bottleneck)
##   Farjo et al. (2024) J. Virol. 98:e01618-23 -- farjo_longitudinal/
##     (saliva samples of participant 432870; samples_432870.csv is written
##     by prepare_farjo_metadata.R from
##     github.com/BROOKELAB/SARS-CoV-2-within-host-evolution)
##   NCBI RefSeq NC_045512.2 -- sars2_NC045512.gff3, sars2_NC045512.fasta
##
## Run from the package root of a clone:
##   Rscript inst/scripts/generate_readme_figures.R
##
## Outputs
##   man/figures/fig1..fig6 *.png            README figures (300 dpi)
##   inst/scripts/readme_values/*.pdf        vector versions (cairo_pdf),
##                                           not tracked
##   inst/scripts/readme_values/readme_figure_values.csv
##                                           every number quoted in the captions
##   inst/scripts/readme_values/input_md5.csv, figure_md5.csv, sessionInfo.txt
##                                           checksums of the inputs and
##                                           figures, and the session

suppressPackageStartupMessages({
    library(ggplot2)
    library(patchwork)
    library(S4Vectors)
    library(SummarizedExperiment)
    library(GenomicRanges)
})
stopifnot(packageVersion("ggplot2") >= "3.5.0")
if (!file.exists("DESCRIPTION") ||
    read.dcf("DESCRIPTION", fields = "Package")[1, 1] != "WithinHostExperiment") {
    stop("Run this script from the WithinHostExperiment package root.")
}
pkgload::load_all(".", quiet = TRUE)

DATA <- file.path("inst", "scripts", "real_data")
OUT <- file.path("inst", "scripts", "readme_values")
FIGDIR <- file.path("man", "figures")
dir.create(OUT, showWarnings = FALSE)
dir.create(FIGDIR, showWarnings = FALSE)

inputs <- c(
    variants = file.path(DATA, "all_variants_filtered.tsv"),
    coverage = file.path(DATA, "AvgCoverage.all"),
    pairs = file.path(DATA, "Transmission_pairs.csv"),
    gff = file.path(DATA, "sars2_NC045512.gff3"),
    fasta = file.path(DATA, "sars2_NC045512.fasta"),
    farjo = file.path(DATA, "farjo_longitudinal"),
    farjo_meta = file.path(DATA, "farjo_longitudinal", "samples_432870.csv")
)
missing_inputs <- inputs[!file.exists(inputs)]
if (length(missing_inputs)) {
    stop("Missing input data: ", paste(missing_inputs, collapse = ", "))
}
farjo_files <- sort(list.files(inputs[["farjo"]], pattern = "ivar",
                               full.names = TRUE))
## The checksum of a text file is taken with carriage returns removed, so
## that it is the checksum of the committed file on any platform: a Windows
## checkout with core.autocrlf adds a carriage return to every line.
md5_text <- function(files) {
    vapply(files, function(f) {
        if (!file.exists(f)) return(NA_character_)
        b <- readBin(f, "raw", file.size(f))
        tf <- tempfile()
        on.exit(unlink(tf))
        writeBin(b[b != as.raw(13L)], tf)
        unname(tools::md5sum(tf))
    }, character(1), USE.NAMES = FALSE)
}
md5_files <- c(inputs[setdiff(names(inputs), "farjo")], farjo_files)
write.csv(data.frame(file = md5_files, md5 = md5_text(md5_files)),
          file.path(OUT, "input_md5.csv"), row.names = FALSE)

values <- data.frame(figure = character(), panel = character(),
                     quantity = character(), value = character(),
                     stringsAsFactors = FALSE)
record <- function(figure, panel, quantity, value) {
    values[nrow(values) + 1L, ] <<- list(figure, panel, quantity,
                                         format(value, digits = 15))
    invisible(value)
}

## Okabe-Ito colour-blind-safe palette, applied by position. A category
## keeps its colour in every figure: concordant calls, calls kept by QC and
## values after QC green (3); discordant calls and calls removed by QC
## vermilion (6); naive values orange (1); a single series blue (5).
okabe_ito <- c("#E69F00", "#56B4E9", "#009E73", "#F0E442",
               "#0072B2", "#D55E00", "#CC79A7", "#000000")
ref_grey <- "#999999"
## True minus signs, in tick labels and in numbers written into a panel
minus_labels <- scales::label_number(style_negative = "minus")
num <- function(x, digits = 2) sub("^-", "\u2212", formatC(x, format = "f", digits = digits))

## Every text element at 7 pt or more at the printed width, 180 mm for the
## figures across two columns and 88 mm for Figure 2
theme_pub <- function(bs = 7) {
    theme_minimal(base_size = bs, base_family = "sans") +
        theme(text = element_text(colour = "black"),
              axis.title = element_text(size = bs + 0.5),
              axis.text = element_text(size = bs, colour = "grey15"),
              axis.line = element_line(linewidth = 0.35, colour = "grey30"),
              axis.ticks = element_line(linewidth = 0.3, colour = "grey30"),
              axis.ticks.length = unit(2, "pt"),
              panel.grid.minor = element_blank(),
              panel.grid.major = element_line(linewidth = 0.25, colour = "grey90"),
              legend.title = element_text(size = bs, face = "bold"),
              legend.text = element_text(size = bs),
              legend.key.size = unit(3, "mm"),
              legend.background = element_blank(),
              strip.text = element_text(size = bs, face = "bold"),
              plot.background = element_rect(fill = "white", colour = NA),
              plot.margin = margin(4, 6, 4, 4),
              plot.tag = element_text(size = bs + 2, face = "bold"))
}
inside <- function(x, y, hjust = x, vjust = y) {
    theme(legend.position = "inside",
          legend.position.inside = c(x, y),
          legend.justification.inside = c(hjust, vjust))
}
## A p-value below 0.001 is written as an inequality: three decimals would
## print it as 0.000, which reads as zero.
p_label <- function(p) {
    if (length(p) != 1L || is.na(p)) "not available"
    else if (p < 0.001) "< 0.001"
    else sprintf("= %.3f", p)
}
saved_figures <- character()
## The double-column figures are drawn 5.91 in (150 mm) wide and saved at
## 360 dpi, so each PNG keeps its pixel width while the text stays readable
## at the width a README is shown
save_figure <- function(plot, name, width, height, dpi = 300) {
    png_file <- file.path(FIGDIR, paste0(name, ".png"))
    ## grDevices::png rather than ggsave()'s default, which switches to
    ## ragg whenever ragg is installed and so changes every figure's bytes
    ## with the library rather than with the data
    ggsave(png_file, plot, width = width, height = height, dpi = dpi,
           bg = "white", device = grDevices::png)
    ggsave(file.path(OUT, paste0(name, ".pdf")), plot, width = width,
           height = height, device = grDevices::cairo_pdf)
    saved_figures <<- c(saved_figures, png_file)
    message("saved ", name)
}

GL <- 29903L
## The iVar calls are on MN908947.3, which is the same sequence as NC_045512.2
SEQNAME <- "MN908947.3"

## ---- Bendall et al. (2023) data ----
vars <- read.delim(inputs[["variants"]], stringsAsFactors = FALSE)
cov_lines <- readLines(inputs[["coverage"]])[-1L]
cov_lines <- cov_lines[nchar(trimws(cov_lines)) > 0L]
cov_fields <- strsplit(trimws(cov_lines), "\\s+")
depth_by_sample <- tapply(as.numeric(vapply(cov_fields, `[`, "", 2L)),
                          sub("_[12]$", "", vapply(cov_fields, `[`, "", 1L)),
                          mean)
median_depth <- median(depth_by_sample)
pairs <- read.csv(inputs[["pairs"]], stringsAsFactors = FALSE,
                  fileEncoding = "UTF-8-BOM")

vars$freq_diff <- abs(vars$ALT_FREQ_1 - vars$ALT_FREQ_2)
vars$concordant <- vars$freq_diff <= 0.02
vars$mean_freq <- (vars$ALT_FREQ_1 + vars$ALT_FREQ_2) / 2
concordant <- vars[vars$concordant, ]
samples <- unique(vars$sample)
n_isnv <- nrow(vars)
n_samples <- length(samples)
n_conc <- sum(vars$concordant)
n_disc <- sum(!vars$concordant)
r2 <- cor(vars$ALT_FREQ_1, vars$ALT_FREQ_2)^2
record("data", "", "iSNV calls", n_isnv)
record("data", "", "samples", n_samples)
record("data", "", "transmission pairs in metadata", length(unique(pairs$pair_id)))

sample_depth <- function(s) if (s %in% names(depth_by_sample)) depth_by_sample[[s]] else NULL
pi_sample <- function(freq, s) {
    d <- sample_depth(s)
    piISNV(freq, GL, meanDepth = if (!is.null(d) && d > 1) d else NULL)
}
div <- do.call(rbind, lapply(samples, function(s) {
    data.frame(sample = s,
               pi_naive = pi_sample(vars$ALT_FREQ_1[vars$sample == s], s) * 1e4,
               pi_qc = pi_sample(concordant$ALT_FREQ_1[concordant$sample == s], s) * 1e4,
               stringsAsFactors = FALSE)
}))
## QC keeps a subset of each sample's calls and every call adds a
## non-negative term to pi, so pi cannot rise under QC; a test of that
## direction carries no information. Report how far pi falls instead.
div$pct_drop <- ifelse(div$pi_naive > 0,
                       100 * (div$pi_naive - div$pi_qc) / div$pi_naive,
                       NA_real_)
n_pi_lowered <- sum(div$pi_qc < div$pi_naive)
med_naive <- median(div$pi_naive)
med_qc <- median(div$pi_qc)
## QC removes no call in most samples, so the median fall over all samples is
## zero and says nothing; the median among the samples it did lower is the
## quantity with content, and is reported with the count it is taken over.
med_pct_drop <- median(div$pct_drop[div$pi_qc < div$pi_naive], na.rm = TRUE)
n_qc_emptied <- sum(div$pi_qc == 0 & div$pi_naive > 0)

## ================================================================
## Figure 1: replicate QC
## ================================================================
record("fig1", "a", "concordant calls (|freq diff| <= 0.02)", n_conc)
record("fig1", "a", "discordant calls", n_disc)
record("fig1", "a", "percentage of calls discordant", 100 * n_disc / n_isnv)
record("fig1", "a", "replicate R2", r2)
## R2 over the full 0-100% range is carried by the spread between calls; the
## agreement that matters for QC is the one among the low-frequency calls.
record("fig1", "a", "replicate R2 below 10% mean frequency",
       cor(vars$ALT_FREQ_1[vars$mean_freq < 0.10],
           vars$ALT_FREQ_2[vars$mean_freq < 0.10])^2)
record("fig1", "a", "median absolute replicate difference (percentage points)",
       100 * median(vars$freq_diff))
record("fig1", "b", "median pi naive (x1e-4)", med_naive)
record("fig1", "b", "median pi QC (x1e-4)", med_qc)
record("fig1", "b", "samples in which QC lowered pi", n_pi_lowered)
record("fig1", "b", "median fall in pi among the samples QC lowered (%)", med_pct_drop)
record("fig1", "b", "samples in which QC removed every call", n_qc_emptied)
record("fig1", "b", "samples", n_samples)

rep_df <- data.frame(r1 = vars$ALT_FREQ_1 * 100, r2 = vars$ALT_FREQ_2 * 100,
                     status = factor(ifelse(vars$concordant, "Concordant", "Discordant"),
                                     levels = c("Concordant", "Discordant")))
p1a <- ggplot(rep_df, aes(r1, r2, fill = status)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = ref_grey, linewidth = 0.3) +
    geom_point(shape = 21, size = 1.5, stroke = 0.2, alpha = 0.85, colour = "white") +
    annotate("text", x = 97, y = 5, hjust = 1, vjust = 0,
             label = sprintf("R² = %.3f", r2), size = 7 / .pt) +
    ## the two classes are named in their own colours in the empty corner above
    ## the diagonal, which keeps the key next to the points it describes
    annotate("text", x = 0, y = c(100, 89), hjust = 0, vjust = 1, size = 7 / .pt,
             colour = okabe_ito[c(3, 6)],
             label = c(sprintf("Concordant (n = %d)", n_conc),
                       sprintf("Discordant (n = %d)", n_disc))) +
    scale_fill_manual(values = okabe_ito[c(3, 6)], guide = "none") +
    scale_x_continuous("Replicate 1 frequency (%)", limits = c(0, 100), breaks = seq(0, 100, 25)) +
    scale_y_continuous("Replicate 2 frequency (%)", limits = c(0, 100), breaks = seq(0, 100, 25)) +
    coord_equal() +
    theme_pub()

pi_long <- data.frame(sample = rep(div$sample, each = 2L), x = rep(c(1, 2), times = n_samples),
                      pi = c(rbind(div$pi_naive, div$pi_qc)),
                      condition = rep(c("Naive", "QC"), times = n_samples))
p1b <- ggplot(pi_long, aes(x = x, y = pi)) +
    geom_line(aes(group = sample), colour = "grey60", linewidth = 0.3, alpha = 0.45) +
    geom_point(aes(colour = condition), size = 1.2, alpha = 0.85, shape = 16,
               position = position_jitter(width = 0.06, height = 0, seed = 42)) +
    annotate("point", x = c(1, 2), y = c(med_naive, med_qc), shape = 18, size = 3.5, colour = okabe_ito[8]) +
    annotate("text", x = 2.55, y = max(div$pi_naive) * 1.22, hjust = 1, vjust = 1,
             size = 7 / .pt, lineheight = 1.1,
             label = sprintf("%d of %d samples lower\n(median fall %.0f%%)",
                             n_pi_lowered, n_samples, med_pct_drop)) +
    scale_colour_manual(values = okabe_ito[c(1, 3)], guide = "none") +
    scale_x_continuous(NULL, breaks = c(1, 2), labels = c("Naive", "QC"), limits = c(0.55, 2.55)) +
    scale_y_continuous(expression(pi ~ "(" * 10^{-4} * ")"), expand = expansion(mult = c(0.03, 0.03))) +
    theme_pub() + theme(panel.grid.major.x = element_blank())

thresholds <- seq(0, 0.20, by = 0.01)
median_pi_by_threshold <- vapply(thresholds, function(t) {
    median(vapply(samples, function(s) {
        pi_sample(vars$ALT_FREQ_1[vars$sample == s & vars$freq_diff <= t], s) * 1e4
    }, numeric(1)))
}, numeric(1))
thr_df <- data.frame(t = thresholds * 100, pi = median_pi_by_threshold)
p1c <- ggplot(thr_df, aes(t, pi)) +
    geom_ribbon(aes(ymin = 0, ymax = pi), fill = okabe_ito[5], alpha = 0.18) +
    geom_line(colour = okabe_ito[5], linewidth = 0.6) + geom_point(size = 1.1, colour = okabe_ito[5]) +
    geom_vline(xintercept = c(2, 5), linetype = "dashed", colour = "grey35", linewidth = 0.35) +
    scale_x_continuous("Threshold (percentage points)", breaks = seq(0, 20, 5),
                       expand = expansion(mult = c(0.01, 0.03))) +
    scale_y_continuous(expression("Median" ~ pi ~ "(" * 10^{-4} * ")"), expand = expansion(mult = c(0.02, 0.10))) +
    theme_pub()
fig1_number_map <- c(a = "replicate frequencies", b = "pi before and after QC",
                     c = "pi against the concordance threshold")
save_figure((p1a | p1b | p1c) + plot_annotation(tag_levels = "a"),
            "fig1_replicate_qc", 5.91, 2.05, dpi = 360)

## ================================================================
## Figure 2: frequency spectrum
## ================================================================
n_sites <- length(unique(paste(vars$POS, vars$REF, vars$ALT)))
record("fig2", "", "distinct variants", n_sites)
vars$status <- factor(ifelse(vars$concordant, "Concordant", "Discordant"),
                      levels = c("Concordant", "Discordant"))
record("fig2", "", "discordant calls below 10% mean frequency", sum(!vars$concordant & vars$mean_freq < 0.10))
record("fig2", "", "concordant calls below 10% mean frequency", sum(vars$concordant & vars$mean_freq < 0.10))
record("fig2", "", "percentage of discordant calls below 10%", 100 * mean(vars$mean_freq[!vars$concordant] < 0.10))
record("fig2", "", "percentage of concordant calls below 10%", 100 * mean(vars$mean_freq[vars$concordant] < 0.10))
p2 <- ggplot(vars, aes(x = mean_freq * 100, fill = status)) +
    geom_histogram(binwidth = 2.5, colour = "white", linewidth = 0.2, alpha = 0.90, boundary = 0) +
    geom_vline(xintercept = 3, linetype = "dashed", colour = okabe_ito[8], linewidth = 0.4) +
    annotate("text", x = 4.5, y = Inf, hjust = 0, vjust = 1.6, label = "3%", size = 7 / .pt) +
    scale_fill_manual(name = NULL, values = okabe_ito[c(3, 6)],
                      labels = c(sprintf("Concordant (n = %d)", n_conc), sprintf("Discordant (n = %d)", n_disc))) +
    scale_x_continuous("Alternative allele frequency (%)", breaks = seq(0, 100, 20),
                       expand = expansion(mult = c(0.01, 0.02))) +
    scale_y_continuous("iSNVs", expand = expansion(mult = c(0, 0.10))) +
    theme_pub() + inside(0.98, 0.98)
save_figure(p2, "fig2_frequency_spectrum", 3.46, 2.6)

## ================================================================
## Figure 3: depth, annotation, transmission
## ================================================================
record("fig3", "a", "samples with depth", length(depth_by_sample))
record("fig3", "a", "median mean read depth", median_depth)
p3a <- ggplot(data.frame(d = as.numeric(depth_by_sample)), aes(x = d)) +
    geom_histogram(fill = okabe_ito[5], colour = "white", linewidth = 0.2, binwidth = 300, alpha = 0.90, boundary = 0) +
    geom_vline(xintercept = median_depth, linetype = "dashed", colour = okabe_ito[8], linewidth = 0.4) +
    annotate("text", x = median_depth + 200, y = Inf, hjust = 0, vjust = 1.5, size = 7 / .pt,
             label = sprintf("median %s×", format(round(median_depth), big.mark = ","))) +
    scale_x_continuous("Mean read depth", labels = scales::label_comma(), expand = expansion(mult = c(0.01, 0.05))) +
    scale_y_continuous("Samples", expand = expansion(mult = c(0, 0.30))) + theme_pub()


gr_conc <- GRanges(SEQNAME, IRanges::IRanges(concordant$POS, width = 1))
mcols(gr_conc)$ref <- concordant$REF
mcols(gr_conc)$alt <- concordant$ALT
whe_conc <- WithinHostExperiment(
    assays = list(altFreq = matrix(concordant$ALT_FREQ_1, ncol = 1, dimnames = list(NULL, "pooled"))),
    rowRanges = gr_conc, colData = DataFrame(sample_id = "pooled"))
gff_features <- rtracklayer::import(inputs[["gff"]])
gff_features <- GenomeInfoDb::renameSeqlevels(gff_features,
    c("NC_045512.2" = SEQNAME))
whe_conc <- annotateGenes(whe_conc,
    gff_features[gff_features$type == "gene"], nameCol = "Name")
gene_of_site <- mcols(rowRanges(whe_conc))$GENE
gene_of_site[is.na(gene_of_site)] <- "intergenic"
gene_table <- as.data.frame(table(Gene = gene_of_site), stringsAsFactors = FALSE)
gene_table <- gene_table[order(gene_table$Freq, decreasing = TRUE), ]
gene_table$Gene <- factor(gene_table$Gene, levels = rev(gene_table$Gene))
p3b <- ggplot(gene_table, aes(y = Gene, x = Freq)) +
    geom_col(fill = okabe_ito[5], colour = "white", linewidth = 0.2, alpha = 0.90) +
    geom_text(aes(label = Freq), hjust = -0.25, size = 7 / .pt) +
    scale_x_continuous("Concordant iSNVs", expand = expansion(mult = c(0, 0.22))) +
    labs(y = NULL) + theme_pub() + theme(panel.grid.major.y = element_blank())

pair_df <- merge(pairs[pairs$Transmission_indiv == "A", c("sample", "pair_id")],
                 pairs[pairs$Transmission_indiv == "B", c("sample", "pair_id")],
                 by = "pair_id", suffixes = c("_donor", "_recipient"))
in_recipient <- function(recipient, pos, alt) {
    any(vars$sample == recipient & vars$POS == pos & vars$ALT == alt)
}
## The example pair is chosen by a rule rather than by hand: among the pairs
## whose donor carries at least one concordant iSNV and whose recipient carries
## at least one call of its own, take the one with the most donor iSNVs,
## breaking ties alphabetically. A recipient with no calls at all cannot show
## detection either way, so such a pair illustrates nothing.
pair_donor_n <- vapply(pair_df$sample_donor,
                       function(s) sum(concordant$sample == s), integer(1))
pair_recipient_n <- vapply(pair_df$sample_recipient,
                           function(s) sum(vars$sample == s), integer(1))
eligible <- which(pair_donor_n > 0L & pair_recipient_n > 0L)
example_pair <- pair_df$pair_id[eligible][
    order(-pair_donor_n[eligible], pair_df$pair_id[eligible])][1L]
record("fig3", "c", "iSNV calls in the recipient of the example pair",
       pair_recipient_n[match(example_pair, pair_df$pair_id)])
ep <- pair_df[pair_df$pair_id == example_pair, ]
donor_calls <- concordant[concordant$sample == ep$sample_donor[1], ]
loll <- data.frame(pos = donor_calls$POS,
                   gene = vapply(donor_calls$POS, function(p) {
                       g <- gene_of_site[concordant$POS == p][1]
                       if (is.na(g)) "intergenic" else g
                   }, character(1)),
                   donor_freq = donor_calls$ALT_FREQ_1 * 100,
                   detected = mapply(in_recipient, ep$sample_recipient[1], donor_calls$POS, donor_calls$ALT),
                   stringsAsFactors = FALSE)
loll$label <- factor(sprintf("%s (%s)", loll$pos, loll$gene), levels = rev(sprintf("%s (%s)", loll$pos, loll$gene)))
n_lost <- sum(!loll$detected)
record("fig3", "c", "example pair", example_pair)
record("fig3", "c", "donor iSNVs in the example pair", nrow(loll))
record("fig3", "c", "donor iSNVs not detected in the recipient", n_lost)
## Legend entries only for the outcomes the pair shows; the limits keep each
## colour tied to its outcome whichever of them are present
c3_present <- intersect(c("FALSE", "TRUE"), as.character(loll$detected))
c3_labels <- c("No iSNV in recipient", "iSNV in recipient")[match(c3_present, c("FALSE", "TRUE"))]
p3c <- ggplot(loll, aes(y = label, x = donor_freq,
                        fill = factor(detected, levels = c(FALSE, TRUE)))) +
    geom_col(width = 0.6, alpha = 0.90) +
    geom_text(aes(label = sprintf("%.1f%%", donor_freq)), hjust = -0.15, size = 7 / .pt) +
    scale_fill_manual(name = NULL, values = okabe_ito[c(6, 3)],
                      limits = c("FALSE", "TRUE"), breaks = c3_present,
                      labels = c3_labels) +
    scale_x_continuous("Donor frequency (%)", expand = expansion(mult = c(0, 0.30))) +
    labs(y = NULL) +
    theme_pub() + inside(0.98, 0.02) +
    theme(panel.grid.major.y = element_blank())

## Recipient calls come from the iSNV table (frequencies 2-98%), so a donor
## variant that became fixed in the recipient is also counted as not shared.
## These panels describe detection, not bottleneck size.
sharing <- do.call(rbind, lapply(seq_len(nrow(pair_df)), function(i) {
    dv <- concordant[concordant$sample == pair_df$sample_donor[i], ]
    if (nrow(dv) == 0L) return(NULL)
    shared <- sum(mapply(in_recipient, pair_df$sample_recipient[i], dv$POS, dv$ALT))
    data.frame(pair = pair_df$pair_id[i], donor = nrow(dv), shared = shared, lost = nrow(dv) - shared)
}))
sharing <- sharing[order(sharing$donor, decreasing = TRUE), ]
sharing$rank <- seq_len(nrow(sharing))
n_zero <- sum(sharing$shared == 0)
record("fig3", "d", "pairs with at least one concordant donor iSNV", nrow(sharing))
record("fig3", "d", "pairs sharing no donor iSNV", n_zero)
record("fig3", "d", "percentage sharing none", 100 * n_zero / nrow(sharing))
## Half of the recipients carry no iSNV call at all, so for those pairs the
## panel records an absence of data as an absence of sharing.
record("fig3", "d", "pairs whose recipient has no iSNV call at all",
       sum(vapply(sharing$pair, function(p) {
           r <- pair_df$sample_recipient[match(p, pair_df$pair_id)]
           sum(vars$sample == r) == 0L
       }, logical(1))))
share_long <- rbind(data.frame(rank = sharing$rank, count = sharing$shared, type = "iSNV in recipient"),
                    data.frame(rank = sharing$rank, count = sharing$lost, type = "No iSNV in recipient"))
share_long$type <- factor(share_long$type, levels = c("No iSNV in recipient", "iSNV in recipient"))
p3d <- ggplot(share_long, aes(x = rank, y = count, fill = type)) +
    geom_col(width = 0.7, alpha = 0.90) +
    scale_fill_manual(name = NULL, values = okabe_ito[c(6, 3)], drop = FALSE) +
    annotate("text", x = nrow(sharing) * 0.95, y = Inf, hjust = 1, vjust = 1.5, size = 7 / .pt, lineheight = 1.1,
             label = sprintf("%d/%d (%.0f%%)\nshare none", n_zero, nrow(sharing), 100 * n_zero / nrow(sharing))) +
    scale_x_continuous("Transmission pair", expand = expansion(mult = c(0.01, 0.01))) +
    scale_y_continuous("Donor iSNVs", expand = expansion(mult = c(0, 0.12))) +
    theme_pub() + inside(0.98, 0.70, 1, 1) + theme(panel.grid.major.x = element_blank())
fig3_number_map <- c(a = "read depth", b = "iSNVs by gene", c = "example pair",
                     d = "donor iSNVs shared by pair")
## free() keeps the title of panel a next to its own axis rather than
## aligned with the longer labels of panel c
save_figure((free(p3a, type = "label", side = "l") + p3b) / (p3c + p3d) +
                plot_annotation(tag_levels = "a"),
            "fig3_qc_overview", 5.91, 4.5, dpi = 360)

## ================================================================
## Figure 4: longitudinal sampling (Farjo et al. 2024)
## ================================================================
## The nine files are daily saliva samples. Farjo et al. analysed only the
## samples with mean genome coverage of at least 1000x (six of the nine) and
## called iSNVs at sites with at least 1000 reads; both rules are applied
## here, and samples are placed by day of infection rather than file order.
farjo_all <- read.csv(inputs[["farjo_meta"]], colClasses = c(sample = "character"),
                      stringsAsFactors = FALSE)
farjo_meta <- farjo_all[farjo_all$analysed_by_study, ]
farjo_meta <- farjo_meta[order(farjo_meta$day_of_infection), ]
days <- farjo_meta$day_of_infection
n_tp <- length(days)
whe_f <- readWithinHostTable(
    file.path(inputs[["farjo"]], paste0(farjo_meta$sample, ".ivar.tsv")),
    format = "ivar",
    colData = DataFrame(sample_id = farjo_meta$sample, host_id = "p", timepoint = days))
## iVar tables list insertions and deletions as "+A" or "-TG" alleles, and the
## reader imports them as they stand. Every quantity here is about iSNVs, so
## the indel rows are dropped before QC rather than counted as substitutions.
alt_f <- as.character(mcols(rowRanges(whe_f))$alt)
ref_f <- as.character(mcols(rowRanges(whe_f))$ref)
is_snv <- !grepl("^[+-]", alt_f) & nchar(alt_f) == 1L & nchar(ref_f) == 1L
record("fig4", "", "indel rows dropped before QC", sum(!is_snv))
record("fig4", "", "substitution rows kept", sum(is_snv))
whe_f <- whe_f[is_snv, ]
## iVar tables carry no reference length; per-site indices need it recorded
GenomeInfoDb::seqlengths(whe_f) <- c(NC_045512.2 = GL)
whe_f <- flagISNV(whe_f, ISNVFilter(minDepth = 1000L, minFreq = 0.03, maxFreq = 0.97))
div_f <- as.data.frame(calcDiversity(whe_f, indices = c("pi", "richness")))
div_f$timepoint <- days
div_f$pi_e4 <- as.numeric(div_f$pi) * 1e4
div_f$richness <- as.numeric(div_f$richness)
peak <- div_f$timepoint[which.max(div_f$richness)]
record("fig4", "", "saliva samples in the source data", nrow(farjo_all))
record("fig4", "", "samples analysed (mean coverage >= 1000x)", n_tp)
record("fig4", "", "days of infection analysed", paste(days, collapse = ", "))
record("fig4", "a", "peak QC-passed iSNVs", max(div_f$richness))
record("fig4", "a", "day of peak iSNV count", peak)
record("fig4", "a", "day of maximum pi", div_f$timepoint[which.max(div_f$pi_e4)])
scale_factor <- max(div_f$richness) / max(div_f$pi_e4)
p4a <- ggplot(div_f, aes(x = timepoint)) +
    geom_col(aes(y = richness), fill = okabe_ito[2], alpha = 0.60, width = 0.6) +
    geom_line(aes(y = pi_e4 * scale_factor), colour = okabe_ito[6], linewidth = 0.6) +
    geom_point(aes(y = pi_e4 * scale_factor), colour = okabe_ito[6], size = 1.6) +
    scale_y_continuous("QC-passed iSNVs (bars)",
                       sec.axis = sec_axis(~ . / scale_factor, name = expression(pi ~ "(" * 10^{-4} * ", line)")),
                       expand = expansion(mult = c(0, 0.08))) +
    scale_x_continuous("Day of infection", breaks = days) + theme_pub() +
    theme(panel.grid.major.x = element_blank(),
          axis.title.y.right = element_text(colour = okabe_ito[6]),
          axis.text.y.right = element_text(colour = okabe_ito[6]))

traj <- as.data.frame(trackFrequency(whe_f, hostCol = "host_id", timeCol = "timepoint"))
freq_range <- tapply(traj$frequency, traj$variant_key, function(x) diff(range(x)))
top10 <- names(sort(freq_range, decreasing = TRUE))[seq_len(min(10L, length(freq_range)))]
record("fig4", "b", "variants with trajectories shown", length(top10))
p4b <- ggplot(traj[traj$variant_key %in% top10, ],
              aes(x = timepoint, y = frequency * 100, colour = variant_key, group = variant_key)) +
    geom_line(linewidth = 0.5, alpha = 0.80) + geom_point(size = 1.1, alpha = 0.90) +
    geom_hline(yintercept = 3, linetype = "dotted", colour = ref_grey, linewidth = 0.3) +
    ## yellow, the fourth Okabe-Ito colour, is too faint for a line on white
    scale_colour_manual(values = rep(c(okabe_ito[c(5, 6, 3, 1, 2, 7, 8)], ref_grey), 2L)) +
    scale_x_continuous("Day of infection", breaks = days) +
    scale_y_continuous("Alternative allele frequency (%)", limits = c(0, 100)) +
    labs(colour = NULL) + theme_pub() + theme(legend.position = "none")

key_tp <- unique(c(days[1L], peak, days[n_tp]))
record("fig4", "c", "days shown", paste(key_tp, collapse = ", "))
sfs_tp <- lapply(key_tp, function(d) {
    buildSFS(whe_f, sampleIdx = match(d, days), fold = TRUE, genomeLength = GL, nBins = 8)
})
sfs_df <- do.call(rbind, lapply(seq_along(key_tp), function(k) {
    s <- sfs_tp[[k]]; br <- s@breaks
    data.frame(freq = (br[-length(br)] + br[-1L]) / 2 * 100, prop = s@counts / max(sum(s@counts), 1),
               tp = paste("Day", key_tp[k]), stringsAsFactors = FALSE)
}))
sfs_df$tp <- factor(sfs_df$tp, levels = unique(sfs_df$tp))
p4c <- ggplot(sfs_df, aes(x = freq, y = prop, fill = tp)) +
    geom_col(position = "dodge", alpha = 0.85, colour = "white", linewidth = 0.15) +
    scale_fill_manual(name = NULL, values = okabe_ito[c(2, 6, 3)][seq_along(key_tp)]) +
    scale_x_continuous("Minor allele frequency (%)") +
    scale_y_continuous("Proportion", expand = expansion(mult = c(0, 0.12))) +
    theme_pub() + inside(0.98, 0.98)

whe_ft <- flagTemporalInconsistency(whe_f, minTimepoints = 2L)
temporal_class <- mcols(rowRanges(whe_ft))$temporal_class
n_persistent <- sum(temporal_class == "persistent", na.rm = TRUE)
n_transient <- sum(temporal_class == "transient", na.rm = TRUE)
record("fig4", "d", "persistent sites (>= 2 timepoints)", n_persistent)
record("fig4", "d", "transient sites (1 timepoint)", n_transient)
record("fig4", "d", "variant sites classified", n_persistent + n_transient)
record("fig4", "d", "percentage transient", 100 * n_transient / (n_persistent + n_transient))
tc_df <- data.frame(class = factor(c("Persistent\n(≥ 2 days)", "Transient\n(1 day)"),
                                   levels = c("Persistent\n(≥ 2 days)", "Transient\n(1 day)")),
                    count = c(n_persistent, n_transient))
p4d <- ggplot(tc_df, aes(x = class, y = count, fill = class)) +
    geom_col(width = 0.6, alpha = 0.90) +
    geom_text(aes(label = count), vjust = -0.3, size = 7 / .pt, fontface = "bold") +
    scale_fill_manual(values = okabe_ito[c(3, 6)], guide = "none") +
    scale_y_continuous("Variant sites", expand = expansion(mult = c(0, 0.15))) +
    labs(x = NULL) + theme_pub() + theme(panel.grid.major.x = element_blank())
fig4_number_map <- c(a = "richness and pi by day", b = "frequency trajectories",
                     c = "spectra of three days", d = "persistent and transient sites")
save_figure((p4a + p4b) / (p4c + p4d) + plot_annotation(tag_levels = "a"),
            "fig4_diversity_landscape", 5.91, 4.5, dpi = 360)

## ================================================================
## Figure 5: population genetics
## ================================================================
## Count axes tick at whole numbers only, however few samples a panel holds
whole_breaks <- function(lim) {
    b <- pretty(lim)
    unique(round(b[b == round(b)]))
}
tajima_sample <- function(freq, depth, cap = 100L) {
    S <- length(freq)
    ## tajimaD() gives NA, with a warning, below three segregating sites;
    ## such samples are counted below and left out of the panels
    if (S < 3L) return(NA_real_)
    n <- min(max(as.integer(round(depth)), 2L), cap)
    tajimaD(S, n, piISNV(freq, GL, meanDepth = n), GL)
}
taj <- do.call(rbind, lapply(samples, function(s) {
    d <- sample_depth(s); if (is.null(d)) d <- 100
    data.frame(sample = s,
               D_qc = tajima_sample(concordant$ALT_FREQ_1[concordant$sample == s], d),
               D_naive = tajima_sample(vars$ALT_FREQ_1[vars$sample == s], d),
               S_qc = sum(concordant$sample == s))
}))
taj_qc <- taj[is.finite(taj$D_qc), ]
record("fig5", "a", "samples with >= 1 concordant iSNV", sum(taj$S_qc > 0))
record("fig5", "a", "median Tajima D (QC, n capped at 100)", median(taj_qc$D_qc))
record("fig5", "a", "percentage of samples with D < 0", 100 * mean(taj_qc$D_qc < 0))
## Below three segregating sites D is a function of one or two frequencies, not
## of a spectrum; those samples are counted and left out of the panel.
record("fig5", "a", "samples resting on a single concordant call", sum(taj$S_qc == 1))
record("fig5", "a", "percentage resting on a single concordant call",
       100 * mean(taj$S_qc[taj$S_qc > 0] == 1))
record("fig5", "a", "samples with two concordant calls", sum(taj$S_qc == 2))
record("fig5", "a", "samples with at least three concordant calls", nrow(taj_qc))
p5a <- ggplot(taj_qc, aes(x = D_qc)) +
    geom_histogram(bins = 15, fill = okabe_ito[5], colour = "white", linewidth = 0.2, alpha = 0.90) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = ref_grey, linewidth = 0.4) +
    geom_vline(xintercept = median(taj_qc$D_qc), colour = okabe_ito[6], linewidth = 0.5) +
    annotate("text", x = max(taj_qc$D_qc), y = Inf, vjust = 1.5, hjust = 1, size = 7 / .pt, lineheight = 1.1,
             colour = okabe_ito[6],
             label = sprintf("median = %s\n%.0f%% < 0", num(median(taj_qc$D_qc)), 100 * mean(taj_qc$D_qc < 0))) +
    scale_x_continuous("Tajima's D (n capped at 100)", labels = minus_labels) +
    scale_y_continuous("Samples", breaks = whole_breaks, expand = expansion(mult = c(0, 0.12))) +
    theme_pub() + theme(panel.grid.major.x = element_blank())

## b: Nei-Gojobori pN/pS, pooling the concordant iSNVs of all samples.
## The CDS records are grouped into one transcript per protein by their ID;
## the reference is read as a DNAStringSet and renamed to the GenBank
## accession the calls use. pNpSWithinHost() takes each call's codons from
## predictCoding() and warns that ORF1a/ORF1ab and ORF7a/ORF7b overlap.
cds_records <- gff_features[gff_features$type == "CDS"]
ref_dna <- Biostrings::readDNAStringSet(inputs[["fasta"]])
names(ref_dna) <- SEQNAME
pnps <- as.data.frame(withCallingHandlers(
    pNpSWithinHost(whe_conc, cds_records, ref_dna, usePassedOnly = FALSE),
    warning = function(w) {
        if (grepl("Coding sequences of different transcripts overlap",
                  conditionMessage(w), fixed = TRUE)) {
            message(conditionMessage(w))
            invokeRestart("muffleWarning")
        }
    }))
record("fig5", "b", "pooled synonymous iSNVs", pnps$nS[1])
record("fig5", "b", "pooled nonsynonymous iSNVs", pnps$nN[1])
record("fig5", "b", "pooled pN/pS", pnps$pNpS[1])
## the Nei-Gojobori site totals the ratio divides by, kept as a regression
## value: 3 x 9748 distinct sense codons of NC_045512.2
record("fig5", "b", "synonymous sites (Nei-Gojobori)", pnps$S_sites[1])
record("fig5", "b", "nonsynonymous sites (Nei-Gojobori)", pnps$N_sites[1])
record("fig5", "b", "concordant iSNVs outside CDS or unannotated", nrow(concordant) - pnps$nS[1] - pnps$nN[1])
gene_pnps <- pnps[!is.na(pnps$gene), ]
for (i in seq_len(nrow(gene_pnps))) {
    record("fig5", "b", paste0("pN/pS ", gene_pnps$gene[i], " (", gene_pnps$gene_nN[i], "N/", gene_pnps$gene_nS[i], "S)"),
           gene_pnps$gene_pNpS[i])
}
## A gene with no synonymous call has no ratio at all; drawing it at zero would
## put it where the strongest purifying selection sits, so such genes are left
## out of the panel and counted instead.
n_genes_any <- nrow(gene_pnps)
gene_pnps <- gene_pnps[gene_pnps$gene_nS + gene_pnps$gene_nN >= 2L &
                           !is.na(gene_pnps$gene_pNpS), ]
record("fig5", "b", "genes shown", nrow(gene_pnps))
record("fig5", "b", "genes omitted (one call or no synonymous call)",
       n_genes_any - nrow(gene_pnps))
gene_pnps <- gene_pnps[order(gene_pnps$gene_nS + gene_pnps$gene_nN, decreasing = TRUE), ]
gene_pnps$gene <- factor(gene_pnps$gene, levels = rev(gene_pnps$gene))
p5b <- ggplot(gene_pnps, aes(y = gene, x = gene_pNpS)) +
    geom_col(width = 0.6, alpha = 0.90, fill = okabe_ito[5]) +
    geom_vline(xintercept = 1, linetype = "dashed", colour = ref_grey, linewidth = 0.4) +
    geom_text(aes(label = sprintf("%.2f (%dN/%dS)", gene_pNpS, gene_nN, gene_nS)),
              hjust = -0.05, size = 7 / .pt) +
    scale_x_continuous("pN/pS (Nei-Gojobori, pooled)", expand = expansion(mult = c(0, 0.45))) +
    labs(y = NULL) + theme_pub() + theme(panel.grid.major.y = element_blank())

ranked <- div[order(div$pi_naive, decreasing = TRUE), ]
ranked$rank <- seq_len(nrow(ranked))
ranked_long <- rbind(data.frame(rank = ranked$rank, pi = ranked$pi_naive, type = "Naive"),
                     data.frame(rank = ranked$rank, pi = ranked$pi_qc, type = "QC"))
p5c <- ggplot(ranked_long, aes(rank, pi, colour = type)) +
    geom_segment(data = ranked, aes(x = rank, xend = rank, y = pi_qc, yend = pi_naive),
                 colour = "grey65", linewidth = 0.35, inherit.aes = FALSE) +
    geom_point(size = 1.1, alpha = 0.90, shape = 16) +
    geom_hline(yintercept = c(med_naive, med_qc), linetype = "dotted", colour = okabe_ito[c(1, 3)], linewidth = 0.4) +
    scale_colour_manual(name = NULL, values = okabe_ito[c(1, 3)],
                        guide = guide_legend(override.aes = list(size = 2))) +
    scale_x_continuous("Sample rank", expand = expansion(mult = c(0.01, 0.01))) +
    scale_y_continuous(expression(pi ~ "(" * 10^{-4} * ")"), expand = expansion(mult = c(0, 0.08))) +
    theme_pub() + inside(0.98, 0.98)

pooled_whe <- function(df, id) {
    gr <- GRanges(SEQNAME, IRanges::IRanges(df$POS, width = 1))
    mcols(gr)$ref <- df$REF; mcols(gr)$alt <- df$ALT
    WithinHostExperiment(assays = list(altFreq = matrix(df$ALT_FREQ_1, ncol = 1, dimnames = list(NULL, id)),
                                       totalDepth = matrix(as.integer(df$TOTAL_DP_1), ncol = 1, dimnames = list(NULL, id))),
                         rowRanges = gr, colData = DataFrame(sample_id = id))
}
sfs_naive <- buildSFS(pooled_whe(vars, "naive"), fold = TRUE, genomeLength = GL, nBins = 10)
sfs_qc <- buildSFS(pooled_whe(concordant, "qc"), fold = TRUE, genomeLength = GL, nBins = 10)
sfs_corrected <- correctSFSBias(sfs_qc, method = "binomial")
## At this depth every bin sits far above the detection limit, so the
## correction returns the counts it was given; the panel says so rather than
## showing two series the reader cannot tell apart.
record("fig5", "d", "bins the bias correction changed",
       sum(as.numeric(sfs_qc@counts) != as.numeric(sfs_corrected@counts)))
sfs_frame <- function(s, label) {
    br <- s@breaks
    data.frame(freq = (br[-length(br)] + br[-1L]) / 2 * 100, count = s@counts, label = label)
}
sfs5 <- rbind(sfs_frame(sfs_naive, sprintf("Naive (n = %d)", sfs_naive@nSites)),
              sfs_frame(sfs_qc, sprintf("QC (n = %d)", sfs_qc@nSites)),
              sfs_frame(sfs_corrected, sprintf("QC, bias-corrected (n = %d)", sfs_corrected@nSites)))
sfs5$label <- factor(sfs5$label, levels = unique(sfs5$label))
p5d <- ggplot(sfs5, aes(x = freq, y = count, fill = label)) +
    geom_col(position = "dodge", alpha = 0.85, width = 2.0, colour = "white", linewidth = 0.15) +
    scale_fill_manual(name = NULL, values = okabe_ito[c(1, 3, 5)]) +
    scale_x_continuous("Minor allele frequency (%)") +
    scale_y_continuous("iSNVs", expand = expansion(mult = c(0, 0.12))) +
    theme_pub() + inside(0.98, 0.98) + theme(panel.grid.major.x = element_blank())
fig5_number_map <- c(a = "Tajima's D", b = "pN/pS by gene", c = "pi by sample rank",
                     d = "pooled spectra")
save_figure((p5a + p5b) / (p5c + p5d) + plot_annotation(tag_levels = "a"),
            "fig5_evolutionary_analysis", 5.91, 4.5, dpi = 360)

## ================================================================
## Figure 6: effect of QC on Tajima's D and the SFS
## ================================================================
## Naive and QC values of D come from the same samples, so they are
## compared as pairs. The median paired difference gets a distribution-free
## 95% interval from binomial order statistics, which keeps the many
## samples QC leaves unchanged (difference zero) in the estimate. A
## non-significant difference would not show that QC leaves D unchanged,
## so the interval, not a p-value, is reported.
median_ci <- function(x, level = 0.95) {
    x <- sort(x[is.finite(x)])
    n <- length(x)
    k <- stats::qbinom((1 - level) / 2, n, 0.5)
    if (k < 1L) return(c(NA_real_, NA_real_))
    c(x[k], x[n - k + 1L])
}
taj_pair <- taj[is.finite(taj$D_naive) & is.finite(taj$D_qc), ]
d_diff <- taj_pair$D_qc - taj_pair$D_naive
d_diff_ci <- median_ci(d_diff)
record("fig6", "a", "samples with finite D before and after QC", nrow(taj_pair))
## D has no value after QC where QC left fewer than three calls, so the
## samples it changed most are the ones the paired comparison cannot include.
record("fig6", "a", "samples excluded because QC left fewer than three calls",
       sum(is.finite(taj$D_naive) & !is.finite(taj$D_qc)))
record("fig6", "a", "samples whose D changed under QC", sum(d_diff != 0))
record("fig6", "a", "median Tajima D naive", median(taj_pair$D_naive))
record("fig6", "a", "median Tajima D QC", median(taj_pair$D_qc))
record("fig6", "a", "median paired change in D (QC minus naive)", median(d_diff))
record("fig6", "a", "95% CI lower (order statistics)", d_diff_ci[1])
record("fig6", "a", "95% CI upper (order statistics)", d_diff_ci[2])
## When most samples lose no call, the overall median change is zero by
## construction; the change among samples QC altered is reported as well.
d_changed <- d_diff[d_diff != 0]
d_changed_ci <- median_ci(d_changed)
record("fig6", "a", "median change in D among samples QC altered",
       if (length(d_changed)) median(d_changed) else NA_real_)
record("fig6", "a", "95% CI lower, altered samples", d_changed_ci[1])
record("fig6", "a", "95% CI upper, altered samples", d_changed_ci[2])
d_long <- rbind(data.frame(D = taj_pair$D_naive, condition = "Naive"),
                data.frame(D = taj_pair$D_qc, condition = "QC"))
d_long$condition <- factor(d_long$condition, levels = c("Naive", "QC"))
## QC filled and naive drawn as an outline over it, so that a bin where the
## two agree reads as one bar rather than as a blend of two colours
p6a <- ggplot(d_long, aes(x = D, fill = condition, colour = condition)) +
    geom_histogram(data = d_long[d_long$condition == "QC", ], bins = 14,
                   linewidth = 0.2, alpha = 0.85, position = "identity") +
    geom_histogram(data = d_long[d_long$condition == "Naive", ], bins = 14,
                   linewidth = 0.5, position = "identity") +
    geom_vline(xintercept = 0, linetype = "dashed", colour = ref_grey, linewidth = 0.4) +
    scale_fill_manual(name = NULL, values = c(NA, okabe_ito[3]), drop = FALSE) +
    scale_colour_manual(name = NULL, values = c(okabe_ito[1], "white"), drop = FALSE) +
    annotate("text", x = max(d_long$D), y = Inf, hjust = 1, vjust = 1.5, size = 7 / .pt,
             label = if (length(d_changed) && all(is.finite(d_changed_ci))) {
                 sprintf("%d of %d samples changed\nmedian change %s\n(95%% CI %s to %s)",
                         length(d_changed), nrow(taj_pair), num(median(d_changed)),
                         num(d_changed_ci[1]), num(d_changed_ci[2]))
             } else if (length(d_changed)) {
                 ## order statistics give no 95% interval below six values
                 sprintf("%d of %d samples changed\nmedian change %s\n(too few for a 95%% CI)",
                         length(d_changed), nrow(taj_pair), num(median(d_changed)))
             } else {
                 sprintf("no sample of %d changed", nrow(taj_pair))
             }) +
    scale_x_continuous("Tajima's D", labels = minus_labels) +
    scale_y_continuous("Samples", breaks = whole_breaks, expand = expansion(mult = c(0, 0.15))) +
    theme_pub() + inside(0.98, 0.62, 1, 1) + theme(panel.grid.major.x = element_blank())

## The QC spectrum is built from a subset of the naive calls, so the two are
## not independent samples and a homogeneity test between them is invalid.
## Compare instead the calls QC kept with the calls it removed, which are
## disjoint. Pooled calls are still not independent draws within a host, so
## the test is descriptive. With few removed calls some expected counts fall
## below 5, so a Monte Carlo p-value is reported alongside the asymptotic one.
sfs_removed <- buildSFS(pooled_whe(vars[!vars$concordant, ], "removed"),
                        fold = TRUE, genomeLength = GL, nBins = 10)
comparison <- compareSFS(sfs_qc, sfs_removed)
kept_bins <- (sfs_qc@counts + sfs_removed@counts) > 0
set.seed(20260915)
mc_test <- chisq.test(rbind(sfs_qc@counts[kept_bins], sfs_removed@counts[kept_bins]),
                      simulate.p.value = TRUE, B = 1e5)
record("fig6", "b", "calls kept by QC in the spectrum", sum(sfs_qc@counts))
record("fig6", "b", "calls removed by QC in the spectrum", sum(sfs_removed@counts))
record("fig6", "b", "compareSFS chi-squared (kept vs removed)", comparison$chisq_stat)
record("fig6", "b", "compareSFS df", comparison$df)
record("fig6", "b", "compareSFS asymptotic p", comparison$chisq_p)
record("fig6", "b", "smallest expected count", comparison$min_expected)
record("fig6", "b", "Monte Carlo p (1e5 tables)", mc_test$p.value)
bin_mid <- (sfs_qc@breaks[-length(sfs_qc@breaks)] + sfs_qc@breaks[-1L]) / 2 * 100
prop_df <- rbind(data.frame(freq = bin_mid, prop = comparison$proportions1, label = "Kept by QC"),
                 data.frame(freq = bin_mid, prop = comparison$proportions2, label = "Removed by QC"))
prop_df$label <- factor(prop_df$label, levels = c("Kept by QC", "Removed by QC"))
p6b <- ggplot(prop_df, aes(x = freq, y = prop, fill = label)) +
    geom_col(position = "dodge", alpha = 0.80, colour = "white", linewidth = 0.15) +
    scale_fill_manual(name = NULL, values = okabe_ito[c(3, 6)]) +
    annotate("label", x = 33, y = max(prop_df$prop) * 0.52, size = 7 / .pt, lineheight = 1.2,
             fill = alpha("white", 0.90), label.padding = unit(3, "pt"),
             label = sprintf("χ² = %.1f, df = %d\nMonte Carlo p %s",
                             comparison$chisq_stat, as.integer(comparison$df),
                             p_label(mc_test$p.value))) +
    scale_x_continuous("Minor allele frequency (%)") +
    scale_y_continuous("Proportion", expand = expansion(mult = c(0, 0.12))) +
    theme_pub() + inside(0.98, 0.98, 1, 1) + theme(panel.grid.major.x = element_blank())
fig6_number_map <- c(a = "Tajima's D before and after QC", b = "spectra of kept and removed calls")
save_figure((p6a | p6b) + plot_layout(widths = c(1.25, 1)) +
                plot_annotation(tag_levels = "a"),
            "fig6_consensus_validation", 5.91, 2.5, dpi = 360)

## The figure checksums tie README.md to the figures of this run: fill_readme.R
## refuses to write captions for figures it does not recognise, so a values file
## left behind by an earlier or interrupted run cannot be used silently.
write.csv(data.frame(file = saved_figures,
                     md5 = unname(tools::md5sum(saved_figures))),
          file.path(OUT, "figure_md5.csv"), row.names = FALSE)
write.csv(values, file.path(OUT, "readme_figure_values.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
print(values, row.names = FALSE, right = FALSE)
message("All six figures saved. Values: ", file.path(OUT, "readme_figure_values.csv"))
