# Supplementary Figure SX - validation of the murine EpiDISH/hEpiDISH
# cell-type deconvolution reference panels
#
# Regenerates, as a single publication-ready figure, the in-silico
# reconstruction experiments carried out during panel development
# (J.E. Barrett; see 3-epidish-panel/0-markdown/page2-4*.Rmd).
#
# Panel a  compartment panel  (Epi / Fib / Fat / IC)
# Panel b  mammary epithelial subtypes (basal / luminal progenitor / mature luminal)
# Panel c  immune subtypes (B / NK / CD4T / CD8T / Mono / Neutro / MDSC)
# Panel d  compartment panel applied to the mouse methylation atlas tissues
#          (median inferred fraction per tissue; Fat signal in non-adipose
#          mesenchymal tissues such as muscle and heart -> rationale for
#          combining Fib + Fat into one stromal compartment downstream)
#
# Panels a-c: mixtures of purified reference profiles at known proportions,
# deconvoluted with (h)EpiDISH; inferred vs known proportion, identity line,
# Pearson r and RMSE.

library(EpiDISH)
library(ggplot2)
library(patchwork)

set.seed(111)

## ---- paths -----------------------------------------------------------------
## Panel-development directory
base <- "path/to/mouse-project/1-method-dev/3-epidish-panel"
p <- function(...) file.path(base, ...)

## ---- settings --------------------------------------------------------------
n_mix      <- 200    # random mixtures per panel
n_per_type <- 0.5    # fraction of reference samples drawn per cell type per mixture
alpha_dir  <- 1      # Dirichlet concentration (1 = uniform over the simplex)

## ---- helpers ---------------------------------------------------------------

rdirichlet1 <- function(k, alpha = 1) {
  x <- rgamma(k, shape = alpha, rate = 1)
  x / sum(x)
}

#' Build one in-silico mixture from purified reference profiles.
#' Samples are drawn at random per cell type, so each mixture uses a
#' different subset of the reference data.
make_mixture <- function(beta, type, props) {
  cts <- names(props)
  out <- rep(0, nrow(beta))
  for (ct in cts) {
    idx <- which(type == ct)
    if (length(idx) == 0) next
    k   <- max(1, floor(length(idx) * n_per_type))
    sel <- sample(idx, k, replace = FALSE)
    out <- out + props[[ct]] * rowMeans(beta[, sel, drop = FALSE], na.rm = TRUE)
  }
  out
}

#' n_mix mixtures -> matrix of beta values (CpGs x mixtures) + true proportions
simulate <- function(beta, type, cell_types, n = n_mix) {
  truth <- matrix(NA_real_, nrow = n, ncol = length(cell_types),
                  dimnames = list(NULL, cell_types))
  mixes <- matrix(NA_real_, nrow = nrow(beta), ncol = n,
                  dimnames = list(rownames(beta), paste0("mix", seq_len(n))))
  for (i in seq_len(n)) {
    pr <- rdirichlet1(length(cell_types), alpha_dir)
    names(pr) <- cell_types
    truth[i, ] <- pr
    mixes[, i] <- make_mixture(beta, type, as.list(pr))
  }
  list(beta = mixes, truth = truth)
}

#' Long-format true/inferred table for plotting
tidy_result <- function(truth, inferred, cell_types) {
  inferred <- inferred[, cell_types, drop = FALSE]
  data.frame(
    cell_type = factor(rep(cell_types, each = nrow(truth)), levels = cell_types),
    true      = as.vector(truth[, cell_types]),
    inferred  = as.vector(inferred)
  )
}

#' Scatter panel with identity line and fit statistics
plot_panel <- function(df, title) {
  r    <- cor(df$true, df$inferred, use = "complete.obs")
  rmse <- sqrt(mean((df$true - df$inferred)^2, na.rm = TRUE))
  lab  <- sprintf("r = %.3f\nRMSE = %.3f", r, rmse)

  ggplot(df, aes(x = true, y = inferred, colour = cell_type)) +
    geom_abline(slope = 1, intercept = 0, linetype = 2,
                colour = "grey40", linewidth = 0.4) +
    geom_point(alpha = 0.55, size = 1.2) +
    annotate("text", x = 0.02, y = 0.97, hjust = 0, vjust = 1,
             label = lab, size = 3, colour = "grey20") +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
    coord_equal() +
    labs(title = title, x = "Known proportion",
         y = "Inferred proportion", colour = NULL) +
    theme_bw(base_size = 9) +
    theme(panel.grid.minor = element_blank(),
          legend.key.size  = unit(8, "pt"),
          plot.title       = element_text(face = "bold", size = 9))
}


## Panel a - compartment panel -------------------
load(p("1-output", "beta_subset.Rdata"))          # beta_subset
load(p("1-output", "type.Rdata"))                 # type: Epi / Fib / Fat / IC
load(p("1-output", "MouseEpiFibFatIc.Rdata"))     # MouseEpiFibFatIc

ct_a  <- c("Epi", "Fib", "Fat", "IC")
sim_a <- simulate(beta_subset, type, ct_a)

est_a <- epidish(beta.m = sim_a$beta,
                 ref.m  = MouseEpiFibFatIc,
                 method = "RPC")$estF

pa <- plot_panel(tidy_result(sim_a$truth, est_a, ct_a),
                 "a  Compartment panel (EpiDISH)")

## Panel b - mammary epithelial subtypes (hierarchical) -------------------
beta_epi <- get(load(p("4-output", "beta_subset.Rdata")))
type_epi <- get(load(p("4-output", "type.Rdata")))
load(p("4-output", "MouseEpiSubtypes.Rdata"))     # MouseEpiSubtypes

ct_b  <- c("basal", "luminal_progenitor", "mature_luminal")
sim_b <- simulate(beta_epi, type_epi, ct_b)

est_b <- hepidish(beta.m   = sim_b$beta,
                  ref1.m   = MouseEpiFibFatIc,
                  ref2.m   = MouseEpiSubtypes,
                  h.CT.idx = which(colnames(MouseEpiFibFatIc) == "Epi"),
                  method   = "RPC")
## rescale within the epithelial compartment: hEpiDISH returns subtype
## fractions of the whole sample, the inputs here are purely epithelial
est_b <- est_b[, ct_b, drop = FALSE]
est_b <- est_b / rowSums(est_b)

pb <- plot_panel(tidy_result(sim_b$truth, est_b, ct_b),
                 "b  Mammary epithelial subtypes (hEpiDISH)")

## Panel c - immune subtypes (hierarchical) -------------------
beta_ic <- get(load(p("2-output", "beta_subset.Rdata")))
type_ic <- get(load(p("2-output", "type.Rdata")))
load(p("2-output", "MouseBloodSubtypes.Rdata"))   # MouseBloodSubtypes

ct_c  <- c("B", "NK", "CD4T", "CD8T", "Mono", "Neutro", "MDSC")
sim_c <- simulate(beta_ic, type_ic, ct_c)

est_c <- hepidish(beta.m   = sim_c$beta,
                  ref1.m   = MouseEpiFibFatIc,
                  ref2.m   = MouseBloodSubtypes,
                  h.CT.idx = which(colnames(MouseEpiFibFatIc) == "IC"),
                  method   = "RPC")
est_c <- est_c[, ct_c, drop = FALSE]
est_c <- est_c / rowSums(est_c)

pc <- plot_panel(tidy_result(sim_c$truth, est_c, ct_c),
                 "c  Immune subtypes (hEpiDISH)")

## Panel d - compartment panel applied to mouse methylation atlas tissues -------------------
load(p("1-output", "pdat.Rdata"))                 # pdat: tissue / variable (Epi, Fib, Fat, IC) / value

pdat_d <- aggregate(value ~ tissue + variable, data = pdat, FUN = median)
pdat_d$variable <- factor(pdat_e$variable, levels = rev(ct_a))

pd <- ggplot(pdat_e, aes(x = tissue, y = variable, fill = value)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.2f", value)), size = 2.2) +
  scale_fill_gradient(low = "white", high = "#2a5674", limits = c(0, 1),
                      name = "Median\ninferred\nfraction") +
  labs(title = "d  Compartment panel applied to mouse methylation atlas tissues",
       x = NULL, y = NULL) +
  theme_bw(base_size = 9) +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1),
        legend.key.size = unit(8, "pt"),
        plot.title = element_text(face = "bold", size = 9))

## assemble + export -------------------
fig <- (pa + pb + pc + plot_layout(nrow = 1)) / pd +
  plot_layout(heights = c(1, 0.7))


## ---- per-cell-type accuracy, supplementary table -------------------
acc <- function(df, panel) {
  do.call(rbind, lapply(split(df, df$cell_type), function(x)
    data.frame(panel     = panel,
               cell_type = as.character(x$cell_type[1]),
               r         = cor(x$true, x$inferred, use = "complete.obs"),
               rmse      = sqrt(mean((x$true - x$inferred)^2, na.rm = TRUE)),
               bias      = mean(x$inferred - x$true, na.rm = TRUE))))
}

stats <- rbind(
  acc(tidy_result(sim_a$truth, est_a, ct_a), "compartment"),
  acc(tidy_result(sim_b$truth, est_b, ct_b), "epithelial subtype"),
  acc(tidy_result(sim_c$truth, est_c, ct_c), "immune subtype")
)
write.csv(stats, here("results/SupplementaryTable_deconv_accuracy_stats.csv"), row.names = FALSE)
print(stats, digits = 3)

sessionInfo()
