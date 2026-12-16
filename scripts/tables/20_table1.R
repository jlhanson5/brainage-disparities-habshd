# =============================================================================
# Table 1 (revised, Dec 15): sample characteristics by group, with tests
# of group differences. Analytic sample n = 2,898 (03_primary_analysis.R setup).
# Continuous: mean (SD) with one-way ANOVA; skewed (Euler, CAT12, MMSE): median
# [IQR] with Kruskal-Wallis. Categorical: n (%) with chi-square.
# Outputs: results_simplified/table1.csv and table1.md (pipe table for pandoc).
# =============================================================================
suppressMessages(library(tidyverse))
L <- readLines("scripts/analysis/03_primary_analysis.R"); i <- grep("stopifnot\\(nrow\\(df\\) == 2898\\)", L)[2]   # through the clinical join
eval(parse(text = L[1:i]))   # setup, sample and clinical join from 03 (writes nothing)
df <- df |> left_join(read_csv("data/scanner_baseline_lookup.csv", show_col_types = FALSE) |> select(Med_ID, Scanner), by = "Med_ID") |>
  mutate(Group = factor(c(WhiteAmerican = "Non-Hispanic White", AfricanAmerican = "African American", MexicanAmerican = "Mexican American")[as.character(Race_Ethnicity)],
                        c("Non-Hispanic White", "African American", "Mexican American")),
         CAT12_pts = 100 * CAT12,
         Language = factor(ifelse(Spanish == 1, "Spanish", "English"), c("English", "Spanish")),
         Diagnosis = factor(c(Normal = "Cognitively unimpaired", MCI = "MCI", Dementia = "Dementia")[as.character(CDX_Cog)],
                            c("Cognitively unimpaired", "MCI", "Dementia")),
         Sex = factor(ifelse(Sex == "F", "Women", "Men"), c("Women", "Men")))
df <- df |> mutate(Scanner = factor(ifelse(Scanner == "Vida1", "Vida", "Skyra"), c("Skyra", "Vida")))
stopifnot(nrow(df) == 2898, !anyNA(df$Scanner))
grp <- levels(df$Group)
fp <- function(p) ifelse(p < .001, "< .001", sub("^0", "", sprintf("%.3f", p)))
f1 <- function(x, d = 1) formatC(x, format = "f", digits = d, big.mark = ",")
# pairwise follow-ups, only when the overall test has p < .05: Welch t, Wilcoxon or chi-square (exact when a cell is < 5), Holm-adjusted
ab <- setNames(c("W", "AA", "MA"), grp); prs <- combn(grp, 2, simplify = FALSE)
pw <- function(p_all, f) { if (is.na(p_all) || p_all >= .05) return("\u2013")
  p <- p.adjust(map_dbl(prs, f), "holm"); k <- which(p < .05)
  cat(sprintf("%s-%s p=%.2g", map_chr(prs, ~ab[.x[1]]), map_chr(prs, ~ab[.x[2]]), p), "\n")
  if (length(k) == 3) "All pairs" else if (!length(k)) "None" else paste(map_chr(prs[k], ~paste(ab[.x], collapse = " vs. ")), collapse = "; ") }
row_mean <- function(v, lab, d = 1) {
  s <- map_chr(grp, function(g) { x <- df[[v]][df$Group == g]; paste0(f1(mean(x, na.rm = TRUE), d), " (", f1(sd(x, na.rm = TRUE), d), ")") })
  a <- anova(lm(as.formula(paste(v, "~ Group")), data = df))
  tibble(Characteristic = lab, !!!set_names(as.list(s), grp), Test = sprintf("F(%d, %d) = %s", a$Df[1], a$Df[2], f1(a$`F value`[1], 1)), p = fp(a$`Pr(>F)`[1]),
         Pairwise = {cat(lab, ""); pw(a$`Pr(>F)`[1], function(g) t.test(df[[v]][df$Group == g[1]], df[[v]][df$Group == g[2]])$p.value)},
         Missing = sum(is.na(df[[v]])))
}
row_med <- function(v, lab, d = 1) {
  s <- map_chr(grp, function(g) { x <- df[[v]][df$Group == g]; q <- quantile(x, c(.5, .25, .75), na.rm = TRUE)
    paste0(f1(q[1], d), " [", f1(q[2], d), ", ", f1(q[3], d), "]") })
  k <- kruskal.test(df[[v]] ~ df$Group)
  tibble(Characteristic = lab, !!!set_names(as.list(s), grp), Test = sprintf("H(%d) = %s", k$parameter, f1(k$statistic, 1)), p = fp(k$p.value),
         Pairwise = {cat(lab, ""); pw(k$p.value, function(g) wilcox.test(df[[v]][df$Group == g[1]], df[[v]][df$Group == g[2]], exact = FALSE)$p.value)},
         Missing = sum(is.na(df[[v]])))
}
row_cat <- function(v, lab) {
  tb <- table(df[[v]], df$Group); ch <- suppressWarnings(chisq.test(tb))
  head <- tibble(Characteristic = lab, !!!set_names(as.list(rep("", 3)), grp),
                 Test = sprintf("χ²(%d) = %s", ch$parameter, f1(ch$statistic, 1)), p = fp(ch$p.value),
                 Pairwise = {cat(lab, ""); pw(ch$p.value, function(g) { x <- tb[, g]; x <- x[rowSums(x) > 0, , drop = FALSE]
                   if (nrow(x) < 2) 1 else if (min(x) < 5) fisher.test(x, simulate.p.value = nrow(x) > 2)$p.value else chisq.test(x)$p.value })}, Missing = sum(is.na(df[[v]])))
  lv <- map_dfr(rownames(tb), function(l) tibble(Characteristic = paste0("    ", l),
    !!!set_names(as.list(map_chr(grp, function(g) paste0(f1(tb[l, g], 0), " (", round(100 * tb[l, g] / sum(tb[, g])), "%)"))), grp),
    Test = "", p = "", Pairwise = "", Missing = NA))
  bind_rows(head, lv)
}
n_row <- tibble(Characteristic = "n", !!!set_names(as.list(f1(as.numeric(table(df$Group)), 0)), grp), Test = "", p = "", Pairwise = "", Missing = NA)
t1 <- bind_rows(n_row,
  row_mean("Age_interview", "Age, years"), row_cat("Sex", "Sex"),
  row_mean("ID_Education", "Education, years"), row_cat("Language", "Language of assessment"),
  row_cat("Diagnosis", "Cognitive diagnosis"), row_med("MMSE_Total", "MMSE", 0),
  row_med("Euler", "Euler number", 0), row_mean("CAT12_pts", "CAT12 image quality rating, points", 1),
  row_cat("Scanner", "Baseline scanner (Siemens 3T)"))
write_csv(t1, "results_simplified/table1.csv")
miss <- t1 |> filter(!is.na(Missing), Missing > 0) |> transmute(m = paste0(Characteristic, " ", Missing)) |> pull(m)
md <- t1 |> select(-Missing) |> rename(`Test of group difference` = Test, `Groups that differ` = Pairwise)
hdr <- names(md); hdr[2:4] <- paste0(hdr[2:4], " (n = ", f1(as.numeric(table(df$Group)), 0), ")")
md <- md |> filter(Characteristic != "n")
lines <- c(paste0("| ", paste(hdr, collapse = " | "), " |"), paste0("|", strrep("---|", length(hdr))),
           apply(md, 1, function(r) paste0("| ", paste(gsub("^    ", " ", r), collapse = " | "), " |")))
writeLines(c(lines, "", paste0("Values are mean (SD), median [IQR] or n (%). Tests compare all three groups: one-way ANOVA (F), Kruskal-Wallis (H) or chi-square (χ²). ",
  "Groups that differ: pairwise follow-up tests (Welch t, Wilcoxon or chi-square) with Holm-adjusted p < .05, run only when the overall test had p < .05. W = non-Hispanic White; AA = African American; MA = Mexican American. ",
  "CAT12 rating: 80 points is the boundary between grades B and C (Gaser et al., 2024); ratings differ by scanner, not group (mean 84.6 on the Skyra in both groups scanned there; 86.4-86.5 on the Vida in all three groups). Scanners: Siemens Skyra (March 2017 to December 8, 2020) and Siemens Vida (from December 9, 2020). ",
  if (length(miss)) paste0("Missing: ", paste(miss, collapse = "; "), ".") else "")), "results_simplified/table1.md")
print(t1, n = 40, width = 200)
