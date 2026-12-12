
# Transcription factor (TF) binding motif enrichment around differentially methylated island CpGs (reviewer request)
# Unit = CpG-level, consistent with the rest of the pipeline (island CpGs; pCGI = promoter island CpG, oCGI = other island CpG)
# Foreground: DMPs at baseline (exposure effect, no modifier; cell-type adjusted, FDR < 0.05; see 2-island-breast.R)
#   +/- 250 bp window centred on each DMP; overlapping windows of neighbouring DMPs merged so sequence is not counted twice, then trimmed back to 501 bp around the centre (equal lengths)
#   Split by context (pCGI/oCGI, CpG-level promoter flag) and direction (hyper/hypo, sign of estimate)
# Background: windows around tested island CpGs that are not DMPs (same context), excluding any window overlapping a DMP window,
#   matched on GC content and CpG observed/expected ratio, equal window length (quintile strata, up to 3 background windows per foreground window)
#   Tested (assayed, post-preprocessing) CpGs rather than all genomic CGIs: only these could have been called DMPs
# Enrichment: monaLisa (binned, HOMER-like test; additionally reweights background for GC content and k-mer (incl. CpG) composition)
#   PWMs: JASPAR2024 CORE vertebrates
# Note: many TFs share near-identical motifs (e.g. SP/KLF, ETS, E2F families), so hits are best interpreted at the TF family level

#BiocManager::install(c("monaLisa", "JASPAR2024", "TFBSTools", "BSgenome.Mmusculus.UCSC.mm10"))

library(here)
library(tidyverse)
library(GenomicRanges)
library(Biostrings)
library(BSgenome.Mmusculus.UCSC.mm10)
library(monaLisa)
library(TFBSTools)
library(JASPAR2024)
library(SummarizedExperiment)

set.seed(2024)
flank <- 250 # window = DMP +/- 250 bp

results_dir <- here("results")
dirOut <- file.path(results_dir,"analysis2_celltype_adj/14-output")
if(!dir.exists(dirOut)){dir.create(dirOut, recursive = TRUE)}

# Annotation #----
anno <- readRDS(file.path(results_dir,"0-output/anno_12.v1.mm10.Rds"))

# Baseline limma results per island CpG #----
res <- readRDS(file.path(results_dir,"analysis2_celltype_adj/2-output/breast_limma_celltype_adj.Rds")) %>%
  dplyr::filter(keto == "KD-", mifepristone == "MIF-", !is.na(p.value)) %>%
  mutate(Name = gsub("_logit","",outcome)) %>%
  left_join(anno %>% dplyr::select(Name, chr, pos, promoter), by = "Name") %>%
  dplyr::filter(!is.na(pos), !is.na(promoter),
                chr %in% paste0("chr", c(1:19, "X", "Y"))) %>%
  mutate(context = ifelse(promoter, "pCGI", "oCGI"),
         status = case_when(is.na(p.adj_cell) | p.adj_cell >= 0.05 ~ "nonDM",
                            estimate > 0 ~ "hyper",
                            TRUE ~ "hypo"))

table(res$context, res$status)

# hyper  hypo nonDM
# oCGI  2698   329 12654
# pCGI  1294    56 13267

# Windows around CpGs #----
make_windows <- function(df){
  gr <- GRanges(seqnames = df$chr,
                ranges = IRanges(start = as.integer(df$pos) - flank,
                                 end   = as.integer(df$pos) + flank))
  resize(GenomicRanges::reduce(gr), width = 2 * flank + 1, fix = "center") # merge overlapping windows, then fixed 501 bp around centre
}

dm_windows_all <- make_windows(res %>% dplyr::filter(status != "nonDM"))

win_stats <- list()
for (ctx in c("pCGI","oCGI")) {
  for (st in c("hyper","hypo","nonDM")) {
    w <- make_windows(res %>% dplyr::filter(context == ctx, status == st))
    if (st == "nonDM") w <- w[!overlapsAny(w, dm_windows_all)] # background must not share sequence with DMP windows
    win_stats[[paste(ctx, st)]] <- tibble(chr = as.character(seqnames(w)),
                                          start = start(w),
                                          end = end(w),
                                          context = ctx,
                                          status = st)
  }
}
win_stats <- bind_rows(win_stats) %>%
  mutate(idx = row_number(),
         region_id = paste0(chr, ":", start, "-", end))

table(win_stats$context, win_stats$status)

# hyper hypo nonDM
# oCGI  1785  218  6595
# pCGI   941   45  6873

# Sequences and sequence features #----
win_gr <- GRanges(win_stats$chr, IRanges(win_stats$start, win_stats$end))
seqs <- getSeq(BSgenome.Mmusculus.UCSC.mm10, win_gr)
names(seqs) <- win_stats$region_id

nuc <- letterFrequency(seqs, c("C","G"))
n_cg <- vcountPattern("CG", seqs)
len <- width(seqs)

win_stats <- win_stats %>%
  mutate(length = len,
         gc = (nuc[,"C"] + nuc[,"G"]) / len,
         cpg_oe = n_cg * len / (nuc[,"C"] * nuc[,"G"]))

saveRDS(win_stats, file = file.path(dirOut, "window_stats.Rds"))

# Background matching #----
# Stratify foreground + candidate background on quintiles of GC and CpG o/e (length fixed at 501 bp),
# then sample up to `ratio` background windows per foreground window within each stratum
match_background <- function(fg, pool, ratio = 3, n_bins = 5){
  all <- bind_rows(fg %>% mutate(set = "fg"), pool %>% mutate(set = "bg")) %>%
    mutate(stratum = paste(ntile(gc, n_bins), ntile(cpg_oe, n_bins))) # length not used: all windows are 501 bp (ntile on ties would bin by row order)
  n_fg <- all %>% dplyr::filter(set == "fg") %>% dplyr::count(stratum, name = "n_fg")
  all %>%
    dplyr::filter(set == "bg") %>%
    inner_join(n_fg, by = "stratum") %>%
    group_by(stratum) %>%
    group_modify(~ slice_sample(.x, n = min(nrow(.x), ratio * .x$n_fg[1]))) %>%
    ungroup() %>%
    dplyr::select(-n_fg, -set, -stratum)
}

# Motifs #----

# probability-weight matrix to scan for motif hits
jaspar_con <- RSQLite::dbConnect(RSQLite::SQLite(), db(JASPAR2024()))
pwms <- getMatrixSet(jaspar_con,
                     opts = list(matrixtype = "PWM", tax_group = "vertebrates", collection = "CORE")) 
RSQLite::dbDisconnect(jaspar_con)
length(pwms) #879

# Run enrichment per context x direction #----
sets <- expand_grid(context = c("pCGI","oCGI"), direction = c("hyper","hypo"))

balance <- list()
motif_res <- list()

for (i in seq_len(nrow(sets))) {
  ctx <- sets$context[i]
  dirn <- sets$direction[i]
  id <- paste(ctx, dirn, sep = "_")

  fg   <- win_stats %>% dplyr::filter(status == dirn, context == ctx)
  pool <- win_stats %>% dplyr::filter(status == "nonDM", context == ctx)
  if (nrow(fg) < 20) { message("Skipping ", id, ": only ", nrow(fg), " DMP windows"); next }
  bg <- match_background(fg, pool)

  # Balance check foreground vs matched background (vs all non-DM)
  balance[[id]] <- bind_rows(fg %>% mutate(set = "DMP windows"),
                             bg %>% mutate(set = "matched background"),
                             pool %>% mutate(set = "all non-DM windows")) %>%
    group_by(set) %>%
    summarise(n = n(),
              median_gc = median(gc),
              median_cpg_oe = median(cpg_oe),
              median_length = median(length),
              .groups = "drop") %>%
    mutate(context = ctx, direction = dirn)

  bins <- factor(rep(c("DM","bg"), c(nrow(fg), nrow(bg))), levels = c("bg","DM"))

  se <- monaLisa::calcBinnedMotifEnrR(seqs = seqs[c(fg$idx, bg$idx)],
                            bins = bins,
                            pwmL = pwms,
                            background = "otherBins",
                            verbose = TRUE)

  motif_res[[id]] <- tibble(
    motif_id   = rowData(se)$motif.id,
    tf         = rowData(se)$motif.name,
    log2enr    = assay(se, "log2enr")[, "DM"],
    p.value    = 10^(-assay(se, "negLog10P")[, "DM"]),
    p.adj      = 10^(-assay(se, "negLog10Padj")[, "DM"]),
    frac_fg    = assay(se, "sumForegroundWgtWithHits")[, "DM"] / colData(se)["DM", "totalWgtForeground"],
    frac_bg    = assay(se, "sumBackgroundWgtWithHits")[, "DM"] / colData(se)["DM", "totalWgtBackground"],
    n_fg = nrow(fg),
    n_bg = nrow(bg),
    context = ctx,
    direction = dirn
  )
}

balance <- bind_rows(balance)
motif_res <- bind_rows(motif_res) %>% arrange(context, direction, p.adj)

balance
motif_res %>% dplyr::filter(p.adj < 0.05, log2enr > 0) %>% dplyr::count(context, direction)

saveRDS(balance, file = file.path(dirOut, "motif_background_balance.Rds"))
saveRDS(motif_res, file = file.path(dirOut, "motif_enrichment_dmp.Rds"))
write.csv(motif_res, file = file.path(dirOut, "motif_enrichment_dmp.csv"), row.names = FALSE)

# Plot: top enriched motifs per set #----
pdat <- motif_res %>%
  dplyr::filter(p.adj < 0.05, log2enr > 0) %>%
  group_by(context, direction) %>%
  slice_max(log2enr, n = 15, with_ties = FALSE) %>%
  ungroup() %>%
  mutate(set = paste(context, direction),
         tf_lab = tidytext::reorder_within(tf, log2enr, set))

p <- ggplot(pdat, aes(x = log2enr, y = tf_lab)) +
  geom_point(aes(size = frac_fg, colour = -log10(p.adj))) +
  tidytext::scale_y_reordered() +
  scale_colour_viridis_c() +
  facet_wrap(~ set, scales = "free_y") +
  labs(x = "Log2 enrichment vs matched non-DM windows", y = NULL,
       size = "Fraction DMP windows\nwith motif", colour = "-log10(FDR)") +
  theme_bw()

png(file.path(dirOut,"Sfig_motif_enrichment.png"),
    width = 10, height = 5, units = "in", res = 600)
print(p)
dev.off()
