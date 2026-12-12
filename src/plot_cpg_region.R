
plot_cpg_region <- function(
    cpg,
    beta,
    pheno,
    anno,
    enhancer = NULL,
    flank = 150,
    group_cols = NULL,
    treat_cols = c(
      "Ctrl-"     = "#ae193d",
      "KD"        = "#e69e00",
      "MIF"       = "#0070b0",
      "KD + MIF"  = "#009c73"
    ),
    annotation_cols= c(
      # CpG context
      "Island"      = "#2166ac",
      "N_Shore"     = "#67a9cf",
      "N_Shelf"     = "#d1e5f0",
      "OpenSea"     = "#f1c40f",
      "S_Shelf"     = "#fddbc7",
      "S_Shore"     = "#ef8a62",
      "Unannotated" = "grey80",
      
      # Gene context
      "tss_200" = "#b2182b",
      "tss_1500" = "#ef8a62",
      "tss_body" = "#fddbc7",
      "Other" = "grey80",
      
      # Other tracks
      # ENCODE cCRE classes
      "PLS"              = "#e41a1c",
      "pELS"             = "#ff7f00",
      "dELS"             = "#ffd92f",
      "CTCF-only"        = "#377eb8",
      "DNase-H3K4me3"    = "#984ea3",
      # "Enhancer" = "#f1c40f",
      "Genes" = "#6a4c93"
    ),
    include_PLS = FALSE
) {
  
  library(tidyverse)
  library(ggplot2)
  library(ggnewscale)
  library(ggtext)
  
  
  # 1. Check inputs and retrieve target CpG # ------------------------------------------------------------
  stopifnot(
    !is.null(rownames(beta)),
    !is.null(colnames(beta)),
    !is.null(rownames(pheno)),
    all(c("Name", "chr", "pos") %in% names(anno)),
    "Treatment" %in% names(pheno)
  )
  
  target <- anno %>%
    filter(Name == cpg)
  
  if (nrow(target) != 1)
    stop("CpG not found or duplicated in annotation: ", cpg)
  
  chr <- as.character(target$chr[1])
  pos <- as.numeric(target$pos[1])
  
  # 2. Extract genomic region # ------------------------------------------------------------
  region <- anno %>%
    filter(
      as.character(chr) == !!chr,
      pos >= !!(pos - flank),
      pos <= !!(pos + flank)
    ) %>%
    arrange(pos)
  
  if (nrow(region) == 0)
    stop("No annotated CpGs in the requested region.")
  
  if (!cpg %in% region$Name)
    stop("Target CpG missing from extracted region.")
  
  # 3. Prepare phenotype and treatment groups # ------------------------------------------------------------
  dat <- as.data.frame(pheno) %>%
    mutate(
      exposure = factor(
        ifelse(grepl("\\bMPA/DMBA\\+", Treatment), 1, 0),
        levels = c(0, 1),
        labels = c("P/D-", "P/D+")
      ),
      
      keto = factor(
        ifelse(grepl("\\bKD\\+", Treatment), 1, 0),
        levels = c(0, 1),
        labels = c("KD-", "KD+")
      ),
      
      mifepristone = factor(
        ifelse(grepl("\\bMIF\\+", Treatment), 1, 0),
        levels = c(0, 1),
        labels = c("MIF-", "MIF+")
      ),
      
      diet4 = factor(
        paste0(keto, " ", mifepristone),
        levels = c(
          "KD- MIF-",
          "KD- MIF+",
          "KD+ MIF-",
          "KD+ MIF+"
        )
      ),
      
      treatment = case_when(
        diet4 == "KD- MIF-" ~ "Ctrl-",
        diet4 == "KD- MIF+"~"KD",
        diet4 == "KD+ MIF-"~"MIF",
        diet4 == "KD+ MIF+"~"KD + MIF"
      ),
      
      group = interaction(
        diet4, exposure,
        sep = " / ",
        lex.order = TRUE,
        drop = FALSE
      )
    )
  
  # Match phenotype samples to beta matrix columns
  samples <- intersect(rownames(dat), colnames(beta))
  
  if (length(samples) == 0)
    stop("No matching sample IDs between pheno and beta.")
  
  dat <- dat[samples, , drop = FALSE]
  
  # Ensure beta matrix is numeric
  beta <- as.matrix(beta)
  
  # 4. Calculate mean beta and SD per CpG and treatment group # ------------------------------------------------------------
  beta_region <- beta[
    region$Name,
    samples,
    drop = FALSE
  ]
  
  methylation <- as.data.frame(beta_region) %>%
    rownames_to_column("cpg") %>%
    pivot_longer(
      -cpg,
      names_to = "sample",
      values_to = "beta_value"
    ) %>%
    left_join(
      dat %>%
        rownames_to_column("sample") %>%
        select(sample, exposure, treatment, group),
      by = "sample"
    ) %>%
    group_by(cpg, group, exposure, treatment) %>%
    summarise(
      mean_beta = mean(beta_value, na.rm = TRUE),
      sd_beta = sd(beta_value, na.rm = TRUE),
      n = sum(!is.na(beta_value)),
      .groups = "drop"
    ) %>%
    mutate(
      sd_beta = ifelse(n < 2, NA_real_, sd_beta)
    ) %>%
    left_join(
      region %>% select(Name, pos),
      by = c("cpg" = "Name")
    )

  # 5. Treatment group colours # ------------------------------------------------------------
  group_levels <- levels(dat$group)
  group_levels <- group_levels[group_levels %in%
                                 as.character(unique(methylation$group))]
  
  if (is.null(group_cols)) {
    group_cols <- setNames(
      scales::hue_pal()(length(group_levels)),
      group_levels
    )
  } else {
    if (is.null(names(group_cols)))
      stop("group_cols must be a named colour vector.")
    
    if (!all(group_levels %in% names(group_cols)))
      stop("Please provide a colour for every observed treatment group.")
    
    group_cols <- group_cols[group_levels]
  }
  
  # Small offsets to distinguish the eight groups at each CpG
   genomic_span <- 2 * flank
  # dodge_width <- genomic_span * 0.025
  # 
  # group_offsets <- setNames(
  #   seq(-dodge_width * 1.005, dodge_width * 1.005,
  #       length.out = length(group_levels)),
  #   group_levels
  # )
  
  dot_gap <- genomic_span * 0.002   # ~1.2 bp at flank = 150
  
  n_groups <- length(group_levels)
  
  group_offsets <- setNames(
    (seq_len(n_groups) - (n_groups + 1) / 2) * dot_gap,
    group_levels
  )
  
  methylation <- methylation %>%
    mutate(
      x = pos + group_offsets[as.character(group)]
    )
  
  # 6. CpG context annotation # ------------------------------------------------------------
  cpg_context <- as.character(region$Relation_to_Island)
  cpg_context[is.na(cpg_context)] <- "Unannotated"
  
  context_df <- tibble(
    pos = region$pos,
    context = cpg_context,
    y = -0.12
  )
  
  # 7. Gene context annotation # ------------------------------------------------------------
  gene_context <- as.character(region$primary_feature)
  gene_context[is.na(gene_context)] <- "Unannotated"
  
  gene_context_df <- tibble(
    pos = region$pos,
    feature = gene_context,
    y = -0.22
  )

  # 8. Enhancer annotation (optional) # ------------------------------------------------------------
  
  enhancer_df <- tibble(
    start = numeric(),
    end = numeric(),
    ENCODE_class = character(),
    y = numeric()
  )
  
  if (!is.null(enhancer) && nrow(enhancer) > 0) {
    
    required <- c("chr", "start", "end", "ENCODE_class")
    
    if (!all(required %in% names(enhancer)))
      stop("cCRE data must contain chr, start, end and ENCODE_class columns.")
    
    enhancer_df <- enhancer %>%
      filter(
        as.character(chr) == !!chr,
        start <= pos + flank,
        end >= pos - flank,
        if (include_PLS) TRUE else ENCODE_class != "PLS"
      ) %>%
      mutate(y = -0.32)
    
  }
  
  # 9. Gene spans # ------------------------------------------------------------
  gene_col <- intersect(
    c("gene_primary", "GeneName_NCBI"),
    names(anno)
  )[1]
  
  genes_df <- tibble(
    gene = character(),
    start = numeric(),
    end = numeric(),
    y = numeric()
  )
  
  if (!is.na(gene_col)) {
    
    genes_df <- anno %>%
      filter(as.character(chr) == !!chr) %>%
      transmute(
        pos,
        gene = as.character(.data[[gene_col]])
      ) %>%
      filter(!is.na(gene), gene != "") %>%
      separate_rows(gene, sep = ";") %>%
      mutate(gene = str_trim(gene)) %>%
      filter(gene != "") %>%
      group_by(gene) %>%
      summarise(
        start = min(pos),
        end = max(pos),
        .groups = "drop"
      ) %>%
      filter(
        end >= pos - flank,
        start <= pos + flank
      ) %>%
      mutate(
        start = pmax(start, pos - flank),
        end = pmin(end, pos + flank)
      ) %>%
      arrange(start) %>%
      mutate(
        y = -0.42 - (row_number() - 1) * 0.10
      )
    
  }
  
  # 10. Plot # ------------------------------------------------------------

  p <- ggplot() +
    
    # Mean methylation +/- SD
    geom_linerange(
      data = methylation,
      aes(
        x = x,
        ymin = pmax(0, mean_beta - sd_beta),
        ymax = pmin(1, mean_beta + sd_beta),
        colour = treatment
      ),
      linewidth = 0.65,
      na.rm = TRUE
    ) +
    
    # Methylation means
    geom_point(
      data = methylation,
      aes(
        x = x,
        y = mean_beta,
        fill = treatment,
        shape = exposure
      ),
      size = 2.8,
      colour = "grey20",
      stroke = 0.35
    ) +
    
    # Treatment legend: filled circles in treatment colours
    scale_fill_manual(
      values = treat_cols,
      name   = "Treatment",
      drop   = FALSE,
      guide  = guide_legend(
        order = 1,
        override.aes = list(
          shape  = 21,        # filled circle, uses fill
          size   = 3.5,
          colour = "grey20",  # outline only
          stroke = 0.35
        )
      )
    ) +
    
    scale_colour_manual(
      values = treat_cols,
      guide = "none",
      drop = FALSE
    ) +
    
    # Exposure legend: neutral grey keys
    scale_shape_manual(
      values = c("P/D-" = 21, "P/D+" = 25),
      name = "Exposure",
      drop = FALSE,
      guide = guide_legend(
        order = 2,
        override.aes = list(
          size   = 3.5,
          fill   = "grey70",
          colour = "grey20"
        )
      )
    ) +
    
    # New fill scale for annotation tracks
    ggnewscale::new_scale_fill() +
    
    # Target CpG
    geom_vline(
      xintercept = pos,
      linetype = "dashed",
      colour = "grey35",
      linewidth = 0.5
    ) +
    
    # CpG context
    geom_tile(
      data = context_df,
      aes(x = pos, y = y, fill = context),
      width = 2,
      height = 0.055
    ) +
    
    # Gene context
    geom_tile(
      data = gene_context_df,
      aes(x = pos, y = y, fill = feature),
      width = 2,
      height = 0.055
    ) +
    
    # Enhancers
    # geom_rect(
    #   data = enhancer_df,
    #   aes(
    #     xmin = start,
    #     xmax = end,
    #     ymin = y - 0.025,
    #     ymax = y + 0.025,
    #     fill = "Enhancer"
    #   ),
    #   inherit.aes = FALSE
    # ) +
    # ENCODE cCREs
    geom_rect(
      data = enhancer_df,
      aes(
        xmin = start,
        xmax = end,
        ymin = y - 0.025,
        ymax = y + 0.025,
        fill = ENCODE_class
      ),
      inherit.aes = FALSE
    ) +
    
    # Gene spans
    geom_segment(
      data = genes_df,
      aes(
        x = start,
        xend = end,
        y = y,
        yend = y
      ),
      colour = annotation_cols[["Genes"]],
      linewidth = 1.8,
      lineend = "round"
    ) +
    
    geom_text(
      data = genes_df,
      aes(
        x = (start + end) / 2,
        y = y + 0.035,
        label = gene
      ),
      size = 2.8,
      fontface = "italic",
      colour = "grey20"
    ) +
    
    # Annotation legend: square keys
    scale_fill_manual(
      values = annotation_cols,
      name   = "Annotation",
      drop   = FALSE,
      # guide  = guide_legend(
      #   order = 3,
      #   override.aes = list(
      #     shape  = 22,
      #     size   = 4,
      #     colour = "grey20"
      #   )
      # )
      guide = guide_legend(
        order = 1,
        nrow = 1,
        override.aes = list(shape = 21, size = 3.5, colour = "grey20", stroke = 0.35)
      )
    ) +
    
    scale_x_continuous(
      breaks = scales::pretty_breaks(n = 7),
      labels = scales::label_comma()
    ) +
    
    scale_y_continuous(
      breaks = c(0, 0.25, 0.5, 0.75, 1,
                 -0.12, -0.22, -0.32, -0.42),
      labels = c(
        "0", "0.25", "0.50", "0.75", "1",
        "CpG context", "Gene context", "Enhancer", "Genes"
      ),
      expand = expansion(mult = c(0, 0.02))
    ) +
    
    coord_cartesian(
      xlim = c(pos - flank, pos + flank),
      ylim = c(
        if (nrow(genes_df)) min(genes_df$y) - 0.08 else -0.38,
        1.02
      ),
      clip = "off"
    ) +
    
    labs(
      title = paste0(
        cpg, " — ", chr, ":",
        format(pos, big.mark = ",")
      ),
      subtitle = paste0("±", flank, " bp"),
      x = paste0("Genomic position (", chr, ", mm10)"),
      y = "Mean methylation (beta  ± SD)"
    ) +
    
    theme_bw(base_size = 16) +
    
    # theme(
    #   legend.position = "bottom",
    #   legend.box = "vertical",
    #   legend.box.just = "left",       # left-align the legends within the stacked box
    #   # legend.justification = "left",  # push the whole legend block to the left
    #   legend.location = "plot",       # align to the plot edge instead of the panel (ggplot2 >= 3.5.0)
    #   legend.title = element_text(face = "bold"),
    #   panel.grid.minor = element_blank(),
    #   panel.grid.major.y = element_line(
    #     colour = "grey90",
    #     linewidth = 0.3
    #   ),
    #   axis.text.y = element_text(colour = "grey25"),
    #   plot.margin = margin(8, 12, 8, 8)
    # )
    
    theme(
      legend.position = "bottom",
      legend.box = "horizontal",      # legends side by side instead of stacked
      legend.box.just = "top",        # align the legends by their tops (use "bottom" or "center" if you prefer)
      # legend.justification = "left",
      legend.location = "plot",
      legend.title = element_text(face = "bold"),
      panel.grid.minor = element_blank(),
      panel.grid.major.y = element_line(
        colour = "grey90",
        linewidth = 0.3
      ),
      axis.text.y = element_text(colour = "grey25"),
      plot.margin = margin(8, 12, 8, 8)
    )
  return(p)
}
