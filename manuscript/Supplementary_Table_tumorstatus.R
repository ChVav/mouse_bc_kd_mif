# Supplementary table: profiled at-risk glands per treatment group, by tumour status of the animal
# Two definitions side by side:
#   - palpation during follow-up (event == 1, as in Figure 1b survival analysis)
#   - any tumour, incl. tumours found only at necropsy (histologically confirmed; tumour_status)
# Output: one flat table as Word document (copy-paste into supplementary file)
library(dplyr)
library(flextable)
library(officer)

out_file <- here("results/TableSx_tumorstatus.docx")

dedup <- function(x) { tab <- table(names(x)); x[, names(tab)[tab == 1], drop = FALSE] }

load("data/pheno.Rdata")
pheno <- dedup(pheno)

# Profiled at-risk glands = same samples as in the main analysis
dat <- droplevels(pheno[pheno$Experiment == 'exp5' & pheno$Tissue.type %in% c('Breast'), ])
stopifnot(!any(duplicated(dat$Mouse.ID)))  # one gland per animal

# Check coding before trusting the columns below
print(table(dat$Treatment, dat$tumour_status, useNA = "ifany"))
print(table(dat$Treatment, dat$event, useNA = "ifany"))

dat <- dat %>%
  mutate(palpable = coalesce(event == 1, FALSE),            # unexposed: no event recorded = no tumour
         any_tumour = tumour_status %in% c("Tumor", "Tumour")) # adjust to tumour_status coding if needed
stopifnot(all(dat$any_tumour[dat$palpable]))                # palpable tumours must be a subset

out <- dat %>%
  mutate(Exposure = ifelse(grepl("MPA/DMBA\\+", Treatment), "+", "−"),
         KD = ifelse(grepl("KD\\+", Treatment), "+", "−"),
         MIF = ifelse(grepl("MIF\\+", Treatment), "+", "−")) %>%
  group_by(Exposure, KD, MIF) %>%
  summarise(`Tumour-free (palpation, as Fig. 1b)` = sum(!palpable),
            `Tumour-free (incl. necropsy findings)` = sum(!any_tumour),
            Total = n(), .groups = "drop") %>%
  arrange(Exposure, MIF, KD)

out <- bind_rows(out, summarise(out, across(where(is.numeric), sum)) %>% mutate(Exposure = "Total", KD = "", MIF = ""))
print(out)

ft <- flextable(out) %>%
  bold(part = "header") %>%
  bold(i = nrow(out)) %>%
  align(j = c("Exposure", "KD", "MIF"), align = "center", part = "all") %>%
  fontsize(size = 9, part = "all") %>%
  font(fontname = "Times New Roman", part = "all") %>%
  theme_booktabs() %>%
  autofit()

save_as_docx(ft, path = out_file)
