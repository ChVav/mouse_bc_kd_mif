# Add enhancer info to mouse anno

library(GenomicRanges)
library(IRanges)
library(rtracklayer)
library(GenomeInfoDb)
library(S4Vectors)
library(tidyverse)

# BiocManager::install(c(
#   "GenomeInfoDb"
# ))

results_dir <- here("results")
dirOut <- file.path(results_dir,"3-output")
if(!dir.exists(dirOut)){dir.create(dirOut, recursive = TRUE)}


# encode data ######################################
#https://hgdownload.soe.ucsc.edu/gbdb/mm10/encode3/ccre/encodeCcreCombined.bb

# ENCODE classification	Description
# PLS	Promoter-like signature
# pELS	Proximal enhancer-like signature
# dELS	Distal enhancer-like signature
# CTCF-only	CTCF-associated regulatory element
# DNase-H3K4me3	DNase-accessible, H3K4me3-associated element


# ccre <- import.bb("~/Dropbox/mouse-kd/data/encodeCcreCombined.bb")
# This did not work

# WSL
# cd ~/Downloads   # anywhere outside Dropbox
# rm bigBedToBed
# curl -L -O https://hgdownload.soe.ucsc.edu/admin/exe/linux.x86_64/bigBedToBed
# chmod +x bigBedToBed
# ./bigBedToBed encodeCcreCombined.bb ccre.bed

ccre <- read.table("~/Downloads/ccre.bed", sep = "\t", header = FALSE, quote = "", comment.char = "")

str(ccre)
# 'data.frame':	343731 obs. of  15 variables:
#   $ V1 : chr  "chr1" "chr1" "chr1" "chr1" ...
# $ V2 : int  3119617 3119914 3120346 3292622 3322453 3399871 3445723 3445885 3451374 3451668 ...
# $ V3 : int  3119911 3120120 3120662 3292971 3322797 3400218 3445877 3446198 3451575 3451973 ...
# $ V4 : chr  "EM10E0431203" "EM10E0431204" "EM10E0431205" "EM10E0431207" ...
# $ V5 : int  303 264 263 249 199 268 358 419 173 225 ...
# $ V6 : chr  "." "." "." "." ...
# $ V7 : int  3119617 3119914 3120346 3292622 3322453 3399871 3445723 3445885 3451374 3451668 ...
# $ V8 : int  3119911 3120120 3120662 3292971 3322797 3400218 3445877 3446198 3451575 3451973 ...
# $ V9 : chr  "255,205,0" "255,205,0" "255,205,0" "255,205,0" ...
# $ V10: chr  "dELS" "dELS" "dELS" "dELS" ...
# $ V11: chr  "dELS" "dELS" "dELS" "dELS" ...
# $ V12: num  3.04 2.64 2.64 2.5 1.99 ...
# $ V13: chr  "enhD" "enhD" "enhD" "enhD" ...
# $ V14: chr  "E0431203" "E0431204" "E0431205" "E0431207" ...
# $ V15: chr  "EM10E0431203 distal enhancer-like signature" "EM10E0431204 distal enhancer-like signature" "EM10E0431205 distal enhancer-like signature" "EM10E0431207 distal enhancer-like signature" ...

# Rename columns
colnames(ccre) <- c(
  "chr",
  "start",
  "end",
  "cCRE_ID",
  "score",
  "strand",
  "thickStart",
  "thickEnd",
  "color",
  "ccre_class",
  "ENCODE_class",
  "DNase_zScore",
  "UCSC_label",
  "short_ID",
  "description"
)

# Create enhancer interval dataframe from the BED file
# BED coordinates are 0-based, whereas GRanges uses 1-based coordinates.
enhancer <- ccre %>%
  transmute(
    chr = as.character(chr),
    # BED: 0-based start, half-open end
    # R / GRanges: 1-based inclusive coordinates
    start = as.integer(start) + 1L,
    end   = as.integer(end),
    
    cCRE_ID,
    ENCODE_class,
    description,
    DNase_zScore,
    UCSC_label
  )

# Check 
table(enhancer$ENCODE_class)
head(enhancer)
unique(enhancer$ENCODE_class)

summary(enhancer$start)
summary(enhancer$end)

sum(enhancer$start > enhancer$end)
sum(is.na(enhancer$start) | is.na(enhancer$end))

enhancer %>%
  mutate(width = end - start + 1L) %>%
  summarise(
    min_width = min(width),
    median_width = median(width),
    max_width = max(width)
  )


# OVerlap with CpGs ######################################
# BED coordinates are 0-based, whereas GRanges uses 1-based coordinates.
cpg_gr <- GRanges(
  seqnames = anno$chr,
  ranges = IRanges(
    start = as.integer(anno$pos),
    end = as.integer(anno$pos)
  )
)

enhancer_gr <- GRanges(
  seqnames = enhancer$chr,
  ranges = IRanges(
    start = enhancer$start,
    end = enhancer$end
  )
)

hits <- findOverlaps(
  cpg_gr,
  enhancer_gr,
  ignore.strand = TRUE
)

cat("Total CpG probes:", nrow(anno), "\n")
cat("CpGs overlapping cCREs:", length(unique(queryHits(hits))), "\n")
cat("cCRE intervals overlapping CpGs:", length(unique(subjectHits(hits))), "\n")

# Save final df ######################################
enhancer <- ccre %>%
  transmute(
    chr = as.character(chr),
    start = as.integer(start) + 1L,
    end = as.integer(end),
    cCRE_ID,
    ENCODE_class,
    description,
    DNase_zScore,
    UCSC_label
  )
saveRDS(enhancer, file = file.path(dirOut, 'enhancer_df.Rds'))
