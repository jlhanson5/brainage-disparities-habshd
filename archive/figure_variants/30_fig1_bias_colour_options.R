# Bias-column colour options for Fig. 1 (Dec 14, for choosing). Sources 25 with `fig1_opt`.
# Output: plots_simplified/variants/bias_colour/fig1_bias_{A..F}.png. Fig. 1 itself is unchanged.
dir.create("plots_simplified/variants/bias_colour", showWarnings = FALSE, recursive = TRUE)
base_c <- c(Worse = "#e5484d", Better = "#2f7fdc"); base_l <- c(Worse = "#f6c4c5", Better = "#c4daf5")
base_lab <- c(Worse = "Worse in first group", Better = "Better in first group")
dirlab <- c(Younger = "Brain age set younger in first group", Older = "Brain age set older in first group")
run <- function(id, title, cols, lights, labs, split = TRUE, words = FALSE) {
  fig1_opt <<- list(bias_split = split, words = words, cols = c(base_c, cols), lights = c(base_l, lights),
                    labs = c(base_lab, labs), out = paste0("plots_simplified/variants/bias_colour/fig1_bias_", id),
                    pdf = FALSE, title = paste0(id, " · ", title))
  source("scripts/figures/13_fig2_all_metrics.R", local = new.env())
}
run("A", "Bias by direction: amber = younger, teal = older",
    c(Younger = "#d98c1f", Older = "#1f9e93"), c(Younger = "#f6dfbd", Older = "#c3e8e4"), dirlab)
run("B", "Bias by direction: orange = younger, purple = older",
    c(Younger = "#e07b2c", Older = "#7d5ac6"), c(Younger = "#f8d6bb", Older = "#dcd2f0"), dirlab)
run("C", "Bias by direction: gold = younger, slate = older",
    c(Younger = "#c9a227", Older = "#5b6b7f"), c(Younger = "#f1e4b6", Older = "#d4d9e0"), dirlab)
run("D", "Bias by direction: magenta = younger, green = older",
    c(Younger = "#c2417e", Older = "#4c9a3f"), c(Younger = "#efc6d9", Older = "#cfe6ca"), dirlab)
run("E", "Bias in neutral slate; direction written in the cell",
    c(Level = "#4a5560"), c(Level = "#d5d9de"), c(Level = "Brain-age level differs (direction written in cell)"), split = FALSE, words = TRUE)
run("F", "Amber / teal by direction, plus the direction written in the cell",
    c(Younger = "#d98c1f", Older = "#1f9e93"), c(Younger = "#f6dfbd", Older = "#c3e8e4"), dirlab, words = TRUE)
cat("done\n")

# Ring intensity on option F (Dec 14): softer vs stronger borders
runF <- function(id, title, ring_col, ring_scale) {
  fig1_opt <<- list(bias_split = TRUE, words = TRUE, cols = c(base_c, Younger = "#d98c1f", Older = "#1f9e93"),
                    lights = c(base_l, Younger = "#f6dfbd", Older = "#c3e8e4"), labs = c(base_lab, dirlab),
                    out = paste0("plots_simplified/variants/bias_colour/fig1_bias_", id), pdf = FALSE,
                    title = paste0(id, " · ", title), ring_col = ring_col, ring_scale = ring_scale)
  source("scripts/figures/13_fig2_all_metrics.R", local = new.env())
}
runF("F_softer", "Option F, softer rings (dark grey, 25% thinner)", "#4d4d4d", 0.75)
runF("F_stronger", "Option F, stronger rings (black, 40% thicker)", "#000000", 1.4)
