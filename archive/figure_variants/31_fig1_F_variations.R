# Ten variations on Fig. 1 option F (amber/teal bias + younger/older words, all five metrics), Dec 14.
# Interview answers: vary ring intensity (show a range soft -> bold), ring styles, and bias colours.
# Sources 25 with `fig1_opt`; Fig. 1 itself is unchanged.
# Output: plots_simplified/variants/F_variations/fig1_F{01..10}_*.png
out <- "plots_simplified/variants/F_variations"; dir.create(out, showWarnings = FALSE, recursive = TRUE)
base_c <- c(Worse = "#e5484d", Better = "#2f7fdc"); base_l <- c(Worse = "#f6c4c5", Better = "#c4daf5")
labs <- c(Worse = "Worse in first group", Better = "Better in first group",
          Younger = "Brain age set younger in first group", Older = "Brain age set older in first group")
amber_teal <- list(c = c(Younger = "#d98c1f", Older = "#1f9e93"), l = c(Younger = "#f6dfbd", Older = "#c3e8e4"))
run <- function(id, title, ring_col = "#191919", ring_scale = 1, ring_lt = c("solid", "52", "12", "solid"),
                ring_lw = c(1.3, 0.65, 0.85, 0.4), ring_cols = NULL, bias = amber_teal) {
  fig1_opt <<- list(bias_split = TRUE, words = TRUE, cols = c(base_c, bias$c), lights = c(base_l, bias$l), labs = labs,
                    out = file.path(out, paste0("fig1_", id)), pdf = FALSE, title = paste0(sub("_.*", "", id), " · ", title),
                    ring_col = ring_col, ring_scale = ring_scale, ring_lt = ring_lt, ring_lw = ring_lw, ring_cols = ring_cols)
  source("scripts/figures/13_fig2_all_metrics.R", local = new.env())
}
# Intensity range, soft -> bold (styles as now)
run("F01_faint",   "Faint rings (mid grey, 60% weight)",          ring_col = "#8a8a8a", ring_scale = 0.6)
run("F02_soft",    "Soft rings (dark grey, 80% weight)",          ring_col = "#4d4d4d", ring_scale = 0.8)
run("F03_current", "Current rings (near-black, 100%)")
run("F04_firm",    "Firm rings (black, 125% weight)",             ring_col = "#000000", ring_scale = 1.25)
run("F05_bold",    "Bold rings (black, 150% weight)",             ring_col = "#000000", ring_scale = 1.5)
# Ring styles
run("F06_weights", "All solid; thickness tells the adjustment apart (thick = scanner, thin = unimpaired)",
    ring_lt = rep("solid", 4), ring_lw = c(1.5, 1.0, 0.65, 0.35))
run("F07_patterns", "Four distinct patterns: solid, long dash, dots, dash-dot",
    ring_lt = c("solid", "82", "13", "4212"), ring_lw = c(1.1, 0.8, 1.0, 0.7))
run("F08_greys",   "All solid; shade tells the adjustment apart (black = scanner, light grey = unimpaired)",
    ring_lt = rep("solid", 4), ring_lw = c(1.1, 0.9, 0.8, 0.7), ring_cols = c("#111111", "#4a4a4a", "#808080", "#b3b3b3"))
# Bias colours (medium rings)
run("F09_rust_pine", "Bias colours: rust = younger, pine green = older",
    bias = list(c = c(Younger = "#b5592a", Older = "#2f7a5c"), l = c(Younger = "#efd0bf", Older = "#c6e1d5")))
run("F10_ochre_plum", "Bias colours: ochre = younger, plum = older",
    bias = list(c = c(Younger = "#c99a2e", Older = "#8a4f8f"), l = c(Younger = "#f1e2bb", Older = "#e3cfe4")))
cat("done\n")
