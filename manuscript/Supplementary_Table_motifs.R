# Supplementary table: significantly enriched TF motifs around differentially methylated island CpGs
# Input: analysis/analysis2_celltype_adj/14-island-breast-motifs.R outputs
# Output: one flat table as Word document (copy-paste into supplementary file)
library(dplyr)
library(flextable)
library(officer)

results_dir <- here("results")
res_dir <- file.path(results_dir,"analysis2_celltype_adj/14-output")
out_file <- file.path(res_dir,"TableSx_motif_enrichment.docx"))

motif_res <- readRDS(file.path(res_dir, "motif_enrichment_dmp.Rds"))

set_order <- c("pCGI hypermethylated", "pCGI hypomethylated",
               "oCGI hypermethylated", "oCGI hypomethylated")

tab <- motif_res %>%
  filter(p.adj < 0.05, log2enr > 0) %>%
  mutate(Set = factor(paste(context, ifelse(direction == "hyper", "hypermethylated", "hypomethylated")),
                      levels = set_order)) %>%
  arrange(Set, p.adj, desc(log2enr)) %>%
  transmute(
    Set = as.character(Set),
    `JASPAR ID` = motif_id,
    Motif = tf,
    `Log2 enrichment` = sprintf("%.2f", log2enr),
    `% DMP windows` = sprintf("%.1f", 100 * frac_fg),
    `% background windows` = sprintf("%.1f", 100 * frac_bg),
    `P value` = formatC(p.value, format = "e", digits = 1),
    FDR = formatC(p.adj, format = "e", digits = 1),
    `N DMP / background windows` = paste(n_fg, "/", n_bg)
  )

ft <- flextable(tab) %>%
  merge_v(j = "Set") %>%
  valign(j = "Set", valign = "top") %>%
  bold(part = "header") %>%
  fontsize(size = 9, part = "all") %>%
  font(fontname = "Times New Roman", part = "all") %>%
  theme_booktabs() %>%
  autofit()

save_as_docx(ft, path = out_file, pr_section = prop_section(page_size = page_size(orient = "landscape")))
