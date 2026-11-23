options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(survival)
  library(rms)
  library(timeROC)
  library(ggplot2)
  library(magick)
})
# --- Locate the project root ---
find_project_root <- function(start_dir) {
  current <- normalizePath(start_dir, mustWork = TRUE)
  for (i in seq_len(8)) {
    if (dir.exists(file.path(current, "analysis")) && dir.exists(file.path(current, "data"))) {
      return(current)
    }
    parent <- dirname(current)
    if (identical(parent, current)) break
    current <- parent
  }
  stop("Could not locate project root from: ", start_dir)
}
script_file <- grep("^--file=", commandArgs(FALSE), value = TRUE)
start_dir <- if (length(script_file) == 1) dirname(sub("^--file=", "", script_file)) else getwd()
project_root <- find_project_root(start_dir)
setwd(project_root)

out_dir <- file.path(project_root, "results", "block18_independent_prognostic_nomogram")
data_dir <- file.path(out_dir, "data")
fig_dir <- file.path(out_dir, "figures")
code_dir <- file.path(out_dir, "code")
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(code_dir, recursive = TRUE, showWarnings = FALSE)
unlink(list.files(data_dir, full.names = TRUE, all.files = TRUE, no.. = TRUE), recursive = TRUE, force = TRUE)
unlink(list.files(fig_dir, full.names = TRUE, all.files = TRUE, no.. = TRUE), recursive = TRUE, force = TRUE)

risk_path <- file.path(project_root, "results", "block15_101_machine_learning", "data", "block15_tcga_risk_scores.tsv")
clin_path <- file.path(project_root, "data", "tcga_lihc", "processed", "clinical_merged.tsv")

format_p <- function(p) {
  if (is.na(p)) return("NA")
  if (p < 1e-3) return(formatC(p, format = "e", digits = 2))
  sprintf("%.3f", p)
}

p_to_stars <- function(p) {
  if (is.na(p)) return("ns")
  if (p < 1e-4) return("****")
  if (p < 1e-3) return("***")
  if (p < 1e-2) return("**")
  if (p < 0.05) return("*")
  "ns"
}

collapse_stage <- function(x) {
  x <- trimws(as.character(x))
  if (x == "" || is.na(x)) return(NA_character_)
  if (grepl("^STAGE 0$", toupper(x))) return("I")
  if (grepl("^STAGE IV", toupper(x))) return("III-IV")
  if (grepl("^STAGE III", toupper(x))) return("III-IV")
  if (grepl("^STAGE II", toupper(x))) return("II")
  if (grepl("^STAGE I", toupper(x))) return("I")
  if (x %in% c("I", "II", "III", "IV")) {
    if (x %in% c("III", "IV")) return("III-IV")
    return(x)
  }
  NA_character_
}

collapse_t <- function(x) {
  x <- toupper(trimws(as.character(x)))
  if (x == "" || is.na(x)) return(NA_character_)
  hit <- regmatches(x, regexpr("T[0-4]", x))
  if (length(hit) == 0 || hit == "") return(NA_character_)
  if (hit %in% c("T3", "T4")) return("T3-T4")
  if (hit %in% c("T1", "T2")) return(hit)
  NA_character_
}

km_surv_at <- function(df, time_point) {
  fit <- survfit(Surv(OS_time, OS_event) ~ 1, data = df)
  s <- summary(fit, times = time_point, extend = TRUE)
  data.frame(
    observed = s$surv,
    lower = s$lower,
    upper = s$upper,
    n = nrow(df)
  )
}

abs_surv <- function(fit, newdata, time_point) {
  bh <- basehaz(fit, centered = FALSE)
  h0 <- approx(bh$time, bh$hazard, xout = time_point, method = "constant", rule = 2, f = 0)$y
  lp <- predict(fit, newdata = newdata, type = "lp", reference = "zero")
  exp(-h0 * exp(lp))
}

read_panel <- function(path, label, size = "1800x1300") {
  img <- image_read(path)
  img <- image_border(img, color = "white", geometry = "42x42")
  img <- image_resize(img, size)
  img <- image_extent(img, size, gravity = "center", color = "white")
  image_annotate(img, label, size = 78, weight = 700, gravity = "northwest", location = "+34+28", color = "black")
}

extract_ph_p <- function(zph_obj, key) {
  tab <- zph_obj$table
  rn <- rownames(tab)
  if (key %in% rn) return(tab[key, "p"])
  hit <- grep(paste0("^", key), rn, value = TRUE)
  if (length(hit) > 0) return(tab[hit[1], "p"])
  if ("GLOBAL" %in% rn) return(tab["GLOBAL", "p"])
  NA_real_
}

risk <- read.delim(risk_path, check.names = FALSE)
clin <- read.delim(clin_path, check.names = FALSE)

dat <- merge(risk, clin, by = "sample_id", all.x = TRUE, suffixes = c("", "_clin"))
dat$OS_time <- as.numeric(dat$surv_time)
dat$OS_event <- as.numeric(dat$surv_event)
dat$age_at_diagnosis_years <- as.numeric(dat$age_at_diagnosis_years)
dat$gender <- factor(tolower(dat$gender), levels = c("female", "male"))
dat$stage_collapsed <- factor(vapply(dat$ajcc_pathologic_stage, collapse_stage, character(1)), levels = c("I", "II", "III-IV"))
dat$t_collapsed <- factor(vapply(dat$ajcc_pathologic_t, collapse_t, character(1)), levels = c("T1", "T2", "T3-T4"))
dat$scaled_risk_score <- as.numeric(scale(dat$risk_score))
dat <- subset(dat, !is.na(OS_time) & !is.na(OS_event) & OS_time > 0 & is.finite(scaled_risk_score))

write.table(dat, file.path(data_dir, "block18_tcga_survival_clinical_with_scaled_risk.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

candidate_vars <- c("scaled_risk_score", "age_at_diagnosis_years", "gender", "stage_collapsed", "t_collapsed")
label_map <- c(
  scaled_risk_score = "Scaled risk score",
  age_at_diagnosis_years = "Age at diagnosis (years)",
  gendermale = "Male vs female",
  stage_collapsedII = "Stage II vs I",
  stage_collapsedIII.IV = "Stage III-IV vs I",
  t_collapsedT2 = "T2 vs T1",
  t_collapsedT3.T4 = "T3-T4 vs T1"
)

uni_rows <- list()
uni_var_rows <- list()
for (v in candidate_vars) {
  fit_dat <- dat
  if (v == "age_at_diagnosis_years") fit_dat <- subset(fit_dat, !is.na(age_at_diagnosis_years))
  if (v == "gender") fit_dat <- subset(fit_dat, gender %in% c("female", "male"))
  if (v == "stage_collapsed") fit_dat <- subset(fit_dat, !is.na(stage_collapsed))
  if (v == "t_collapsed") fit_dat <- subset(fit_dat, !is.na(t_collapsed))

  form <- as.formula(paste("Surv(OS_time, OS_event) ~", v))
  fit <- coxph(form, data = fit_dat, x = TRUE)
  s <- summary(fit)
  zph <- cox.zph(fit)
  ph_global <- zph$table["GLOBAL", "p"]

  coef_names <- rownames(s$coefficients)
  for (i in seq_along(coef_names)) {
    this_term <- make.names(coef_names[i])
    uni_rows[[paste(v, i, sep = "_")]] <- data.frame(
      variable = v,
      n = nrow(fit_dat),
      term = coef_names[i],
      label = ifelse(this_term %in% names(label_map), label_map[this_term], coef_names[i]),
      HR = s$coefficients[i, "exp(coef)"],
      lower95 = s$conf.int[i, "lower .95"],
      upper95 = s$conf.int[i, "upper .95"],
      p_value = s$coefficients[i, "Pr(>|z|)"],
      ph_global_p = ph_global,
      stringsAsFactors = FALSE
    )
  }

  uni_var_rows[[v]] <- data.frame(
    variable = v,
    n = nrow(fit_dat),
    ph_global_p = ph_global,
    ph_pass = ph_global > 0.05,
    stringsAsFactors = FALSE
  )
}

uni_df <- do.call(rbind, uni_rows)
uni_var_df <- do.call(rbind, uni_var_rows)
write.table(uni_df, file.path(data_dir, "block18_univariate_cox_ph.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(uni_var_df, file.path(data_dir, "block18_univariate_variable_ph.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

uni_sig_vars <- unique(uni_df$variable[uni_df$p_value < 0.05])
multi_vars <- intersect(uni_sig_vars, uni_var_df$variable[uni_var_df$ph_pass])
multivariate_exclusion_rows <- list()
if (all(c("stage_collapsed", "t_collapsed") %in% multi_vars)) {
  stage_t_tab <- table(dat$stage_collapsed, dat$t_collapsed, useNA = "no")
  dominant_fraction <- sum(apply(stage_t_tab, 1, max)) / sum(stage_t_tab)
  if (is.finite(dominant_fraction) && dominant_fraction >= 0.95) {
    multi_vars <- setdiff(multi_vars, "t_collapsed")
    multivariate_exclusion_rows[["t_collapsed"]] <- data.frame(
      variable = "t_collapsed",
      reason = paste0(
        "Excluded from multivariate Cox and nomogram because pathologic T is nearly collinear with AJCC stage in complete TCGA-LIHC cases; dominant stage-T mapping fraction=",
        sprintf("%.3f", dominant_fraction),
        ". T stage remains evaluated in univariate Cox."
      ),
      stringsAsFactors = FALSE
    )
  }
}
if (length(multivariate_exclusion_rows) > 0) {
  write.table(do.call(rbind, multivariate_exclusion_rows), file.path(data_dir, "block18_multivariate_excluded_variables.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
} else {
  write.table(data.frame(variable = character(), reason = character()), file.path(data_dir, "block18_multivariate_excluded_variables.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
}
if (length(multi_vars) < 1) {
  stop("No variables passed both univariate significance and PH filtering for Block18 multivariate Cox.")
}
multi_dat <- dat[complete.cases(dat[, c("OS_time", "OS_event", multi_vars), drop = FALSE]), , drop = FALSE]

multi_formula <- as.formula(paste("Surv(OS_time, OS_event) ~", paste(multi_vars, collapse = " + ")))
multi_fit <- coxph(multi_formula, data = multi_dat, x = TRUE)
multi_sum <- summary(multi_fit)
multi_zph <- cox.zph(multi_fit)

multi_df <- data.frame(
  term = rownames(multi_sum$coefficients),
  label = ifelse(make.names(rownames(multi_sum$coefficients)) %in% names(label_map), label_map[make.names(rownames(multi_sum$coefficients))], rownames(multi_sum$coefficients)),
  HR = multi_sum$coefficients[, "exp(coef)"],
  lower95 = multi_sum$conf.int[, "lower .95"],
  upper95 = multi_sum$conf.int[, "upper .95"],
  p_value = multi_sum$coefficients[, "Pr(>|z|)"],
  stringsAsFactors = FALSE
)
multi_df$ph_global_p <- multi_zph$table["GLOBAL", "p"]
write.table(multi_df, file.path(data_dir, "block18_multivariate_cox.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

drop_tab <- drop1(multi_fit, test = "Chisq")
drop_df <- data.frame(
  variable = rownames(drop_tab),
  df = drop_tab[, "Df"],
  AIC = drop_tab[, "AIC"],
  LRT = drop_tab[, "LRT"],
  p_value = drop_tab[, "Pr(>Chi)"],
  stringsAsFactors = FALSE
)
drop_df <- subset(drop_df, variable != "<none>")
var_ph_map <- setNames(vapply(drop_df$variable, function(v) extract_ph_p(multi_zph, v), numeric(1)), drop_df$variable)
drop_df$ph_p <- unname(var_ph_map[drop_df$variable])
drop_df$ph_pass <- drop_df$ph_p > 0.05
write.table(drop_df, file.path(data_dir, "block18_multivariate_variable_tests.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

independent_vars <- drop_df$variable[drop_df$p_value < 0.05 & drop_df$ph_pass]
if (length(independent_vars) < 1) {
  stop("No independent prognostic factors were retained for Block18 nomogram construction.")
}
nomogram_vars <- independent_vars
nomogram_formula <- as.formula(paste("Surv(OS_time, OS_event) ~", paste(nomogram_vars, collapse = " + ")))
nom_dat <- multi_dat
nom_fit <- coxph(nomogram_formula, data = nom_dat, x = TRUE)
nom_sum <- summary(nom_fit)
nom_df <- data.frame(
  term = rownames(nom_sum$coefficients),
  HR = nom_sum$coefficients[, "exp(coef)"],
  lower95 = nom_sum$conf.int[, "lower .95"],
  upper95 = nom_sum$conf.int[, "upper .95"],
  p_value = nom_sum$coefficients[, "Pr(>|z|)"],
  stringsAsFactors = FALSE
)
write.table(nom_df, file.path(data_dir, "block18_nomogram_model_terms.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

univ_plot_df <- uni_df
univ_plot_df$label <- factor(univ_plot_df$label, levels = rev(univ_plot_df$label))
univ_plot_df$hr_text <- sprintf("%.2f (%.2f-%.2f)", univ_plot_df$HR, univ_plot_df$lower95, univ_plot_df$upper95)
univ_plot_df$p_text <- paste0("Cox ", vapply(univ_plot_df$p_value, p_to_stars, character(1)), " | PH ", vapply(univ_plot_df$ph_global_p, p_to_stars, character(1)))

p_uni <- ggplot(univ_plot_df, aes(x = HR, y = label)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "#9aa1ac", linewidth = 0.8) +
  geom_errorbarh(aes(xmin = lower95, xmax = upper95), height = 0.18, color = "#a7384c", linewidth = 1.0) +
  geom_point(size = 3.8, color = "#d95872") +
  geom_text(aes(x = 5.55, label = hr_text), hjust = 0, size = 3.7, color = "#334155") +
  geom_text(aes(x = 0.43, label = p_text), hjust = 0, size = 3.4, color = "#4b5563") +
  scale_x_log10(breaks = c(0.5, 1, 2, 4), limits = c(0.40, 7.25)) +
  coord_cartesian(clip = "off") +
  theme_classic(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5, size = 16),
    plot.subtitle = element_text(hjust = 0.5, color = "#5b6470", size = 10.5),
    axis.title.y = element_blank(),
    axis.title.x = element_text(face = "bold"),
    axis.text.y = element_text(size = 11.5, color = "#1f2937"),
    panel.grid.major.x = element_line(color = "#eceff4", linewidth = 0.55),
    plot.margin = margin(16, 120, 14, 14)
  ) +
  labs(
    title = "Univariate Cox screening with PH test",
    subtitle = "Left annotation shows Cox and PH-test significance; right annotation shows HR (95% CI).",
    x = "Hazard ratio (log scale)"
  )
ggsave(file.path(fig_dir, "Block18A_univariate_forest.png"), p_uni, width = 10.4, height = 5.4, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block18A_univariate_forest.pdf"), p_uni, width = 10.4, height = 5.4, bg = "white")
ggsave(file.path(fig_dir, "Block18_panel_A_univariate_forest.png"), p_uni, width = 10.4, height = 5.4, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block18_panel_A_univariate_forest.pdf"), p_uni, width = 10.4, height = 5.4, bg = "white")

multi_sig_df <- subset(multi_df, p_value < 0.05)
if (!any(grepl("^stage_collapsed", multi_sig_df$term)) && any(grepl("^stage_collapsed", multi_df$term))) {
  multi_sig_df <- rbind(multi_sig_df, multi_df[grepl("^stage_collapsed", multi_df$term), ][1, , drop = FALSE])
}
multi_sig_df$label <- factor(multi_sig_df$label, levels = rev(multi_sig_df$label))
multi_sig_df$hr_text <- sprintf("%.2f (%.2f-%.2f)", multi_sig_df$HR, multi_sig_df$lower95, multi_sig_df$upper95)
multi_sig_df$p_text <- paste0("Cox ", vapply(multi_sig_df$p_value, p_to_stars, character(1)), " | PH ", p_to_stars(multi_zph$table["GLOBAL", "p"]))

p_multi <- ggplot(multi_sig_df, aes(x = HR, y = label)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "#9aa1ac", linewidth = 0.8) +
  geom_errorbarh(aes(xmin = lower95, xmax = upper95), height = 0.18, color = "#8d2f3d", linewidth = 1.05) +
  geom_point(size = 4.2, color = "#b23b52") +
  geom_text(aes(x = 5.05, label = hr_text), hjust = 0, size = 3.8, color = "#334155") +
  geom_text(aes(x = 0.47, label = p_text), hjust = 0, size = 3.5, color = "#4b5563") +
  scale_x_log10(breaks = c(0.5, 1, 2, 4), limits = c(0.44, 6.4)) +
  coord_cartesian(clip = "off") +
  theme_classic(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5, size = 16),
    plot.subtitle = element_text(hjust = 0.5, color = "#5b6470", size = 10.5),
    axis.title.y = element_blank(),
    axis.title.x = element_text(face = "bold"),
    axis.text.y = element_text(size = 12, color = "#1f2937"),
    panel.grid.major.x = element_line(color = "#eceff4", linewidth = 0.55),
    plot.margin = margin(16, 110, 14, 14)
  ) +
  labs(
    title = "Independent prognostic factors",
    subtitle = "Multivariate model based on PH-pass variables from the TCGA-LIHC training cohort.",
    x = "Hazard ratio (log scale)"
  )
ggsave(file.path(fig_dir, "Block18B_multivariate_forest.png"), p_multi, width = 9.8, height = 4.6, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block18B_multivariate_forest.pdf"), p_multi, width = 9.8, height = 4.6, bg = "white")
ggsave(file.path(fig_dir, "Block18_panel_B_multivariate_forest.png"), p_multi, width = 9.8, height = 4.6, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block18_panel_B_multivariate_forest.pdf"), p_multi, width = 9.8, height = 4.6, bg = "white")

attr(nom_dat$scaled_risk_score, "label") <- "Risk score"
attr(nom_dat$stage_collapsed, "label") <- "AJCC stage"
dd <- datadist(nom_dat[, c("OS_time", "OS_event", nomogram_vars), drop = FALSE])
options(datadist = "dd")
cph_fit <- cph(
  nomogram_formula,
  data = nom_dat,
  x = TRUE,
  y = TRUE,
  surv = TRUE,
  time.inc = 1095
)
nom <- nomogram(
  cph_fit,
  fun = list(
    function(x) Survival(cph_fit)(365, x),
    function(x) Survival(cph_fit)(1095, x),
    function(x) Survival(cph_fit)(1825, x)
  ),
  funlabel = c("1-year OS", "3-year OS", "5-year OS"),
  lp = FALSE
)
png(file.path(fig_dir, "Block18C_nomogram.png"), width = 2400, height = 1650, res = 220)
par(mar = c(3.5, 3.8, 2.0, 1.2))
plot(nom, xfrac = 0.42, cex.var = 1.0, cex.axis = 0.9, lmgp = 0.25)
dev.off()
pdf(file.path(fig_dir, "Block18C_nomogram.pdf"), width = 10.9, height = 7.5)
par(mar = c(3.5, 3.8, 2.0, 1.2))
plot(nom, xfrac = 0.42, cex.var = 1.0, cex.axis = 0.9, lmgp = 0.25)
dev.off()
file.copy(file.path(fig_dir, "Block18C_nomogram.png"), file.path(fig_dir, "Block18_panel_C_nomogram.png"), overwrite = TRUE)
file.copy(file.path(fig_dir, "Block18C_nomogram.pdf"), file.path(fig_dir, "Block18_panel_C_nomogram.pdf"), overwrite = TRUE)

cal_rows <- list()
for (time_point in c(365, 1095, 1825)) {
  pred_surv <- abs_surv(nom_fit, nom_dat, time_point)
  q <- unique(quantile(pred_surv, probs = seq(0, 1, length.out = 6), na.rm = TRUE))
  if (length(q) < 3) next
  bin <- cut(pred_surv, breaks = q, include.lowest = TRUE, labels = FALSE)
  for (b in sort(unique(bin))) {
    idx <- which(bin == b)
    obs <- km_surv_at(nom_dat[idx, , drop = FALSE], time_point)
    cal_rows[[paste(time_point, b, sep = "_")]] <- data.frame(
      time = factor(
        ifelse(time_point == 365, "1-year", ifelse(time_point == 1095, "3-year", "5-year")),
        levels = c("1-year", "3-year", "5-year")
      ),
      predicted = mean(pred_surv[idx], na.rm = TRUE),
      observed = obs$observed,
      lower = obs$lower,
      upper = obs$upper,
      n = obs$n
    )
  }
}
cal_df <- do.call(rbind, cal_rows)
write.table(cal_df, file.path(data_dir, "block18_nomogram_calibration_grouped.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

cal_palette <- c("1-year" = "#385574", "3-year" = "#c16a77", "5-year" = "#d7a431")
cal_plot <- ggplot(cal_df, aes(predicted, observed, color = time)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "#9a9a9a", linewidth = 0.8) +
  geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.014, linewidth = 0.8, alpha = 0.95) +
  geom_line(linewidth = 0.95, alpha = 0.95) +
  geom_point(size = 3.2) +
  scale_color_manual(values = cal_palette) +
  coord_equal(xlim = c(0.25, 1.0), ylim = c(0.25, 1.0)) +
  theme_classic(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5, size = 16),
    legend.position = "bottom",
    legend.title = element_blank(),
    axis.title = element_text(face = "bold"),
    panel.grid.major = element_line(color = "#eeeeee", linewidth = 0.45)
  ) +
  labs(title = "Nomogram calibration", x = "Nomogram-predicted OS (%)", y = "Observed OS (%)")
ggsave(file.path(fig_dir, "Block18D_calibration.png"), cal_plot, width = 5.8, height = 5.6, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block18D_calibration.pdf"), cal_plot, width = 5.8, height = 5.6, bg = "white")
ggsave(file.path(fig_dir, "Block18_panel_D_calibration.png"), cal_plot, width = 5.8, height = 5.6, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block18_panel_D_calibration.pdf"), cal_plot, width = 5.8, height = 5.6, bg = "white")

lp_nom <- predict(nom_fit, type = "lp")
roc_fit <- timeROC(
  T = nom_dat$OS_time,
  delta = nom_dat$OS_event,
  marker = lp_nom,
  cause = 1,
  weighting = "marginal",
  times = c(365, 1095, 1825),
  iid = FALSE
)
roc_rows <- list()
for (i in seq_len(length(roc_fit$times))) {
  roc_rows[[i]] <- data.frame(
    time = factor(c("1-year", "3-year", "5-year")[i], levels = c("1-year", "3-year", "5-year")),
    FP = roc_fit$FP[, i],
    TP = roc_fit$TP[, i],
    AUC = roc_fit$AUC[i]
  )
}
roc_df <- do.call(rbind, roc_rows)
write.table(roc_df, file.path(data_dir, "block18_nomogram_time_roc.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

auc_lab <- aggregate(AUC ~ time, data = roc_df, FUN = function(x) x[1])
auc_lab$label <- paste0(as.character(auc_lab$time), " AUC = ", sprintf("%.3f", auc_lab$AUC))
roc_plot <- ggplot(roc_df, aes(FP, TP, color = time)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "#9a9a9a", linewidth = 0.8) +
  geom_line(linewidth = 1.05) +
  scale_color_manual(values = cal_palette) +
  theme_classic(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5, size = 16),
    legend.position = "bottom",
    legend.title = element_blank(),
    axis.title = element_text(face = "bold"),
    panel.grid.major = element_line(color = "#eeeeee", linewidth = 0.45)
  ) +
  annotate("text", x = 0.58, y = c(0.22, 0.14, 0.06), label = auc_lab$label, hjust = 0, size = 3.8, color = unname(cal_palette[as.character(auc_lab$time)])) +
  labs(title = "Nomogram time-dependent ROC", x = "1 - Specificity", y = "Sensitivity")
ggsave(file.path(fig_dir, "Block18E_time_roc.png"), roc_plot, width = 5.8, height = 5.6, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block18E_time_roc.pdf"), roc_plot, width = 5.8, height = 5.6, bg = "white")
ggsave(file.path(fig_dir, "Block18_panel_E_time_roc.png"), roc_plot, width = 5.8, height = 5.6, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "Block18_panel_E_time_roc.pdf"), roc_plot, width = 5.8, height = 5.6, bg = "white")

summary_lines <- c(
  paste("n_survival_samples", nrow(dat), sep = "\t"),
  paste("n_multivariate_complete_cases", nrow(multi_dat), sep = "\t"),
  paste("univariate_ph_pass_vars", paste(uni_var_df$variable[uni_var_df$ph_pass], collapse = ","), sep = "\t"),
  paste("multivariate_candidate_vars", paste(multi_vars, collapse = ","), sep = "\t"),
  paste("multivariate_excluded_vars", if (length(multivariate_exclusion_rows) > 0) paste(names(multivariate_exclusion_rows), collapse = ",") else "none", sep = "\t"),
  paste("multivariate_global_ph_p", signif(multi_zph$table["GLOBAL", "p"], 4), sep = "\t"),
  paste("independent_variables", paste(independent_vars, collapse = ","), sep = "\t"),
  paste("nomogram_variables", paste(nomogram_vars, collapse = ","), sep = "\t"),
  paste("multivariate_concordance", signif(multi_sum$concordance[1], 5), sep = "\t"),
  paste("nomogram_auc_1y", sprintf("%.3f", roc_fit$AUC[1]), sep = "\t"),
  paste("nomogram_auc_3y", sprintf("%.3f", roc_fit$AUC[2]), sep = "\t"),
  paste("nomogram_auc_5y", sprintf("%.3f", roc_fit$AUC[3]), sep = "\t"),
  paste("clinical_features_evaluated", "scaled_risk_score,age_at_diagnosis_years,gender,stage_collapsed,t_collapsed", sep = "\t"),
  paste("clinical_features_not_evaluated", "histologic_grade_missing;tumor_stage_empty", sep = "\t"),
  paste("master_figure", "figures/Block18_independent_prognostic_nomogram_master_figure.png", sep = "\t"),
  paste("individual_panels", "Block18_panel_A_univariate_forest.png; Block18_panel_B_multivariate_forest.png; Block18_panel_C_nomogram.png; Block18_panel_D_calibration.png; Block18_panel_E_time_roc.png", sep = "\t")
)
writeLines(summary_lines, con = file.path(out_dir, "summary.txt"))

forest_u <- read_panel(file.path(fig_dir, "Block18A_univariate_forest.png"), "A", "2500x1350")
forest_m <- read_panel(file.path(fig_dir, "Block18B_multivariate_forest.png"), "B", "2500x1250")
nomogram_img <- read_panel(file.path(fig_dir, "Block18C_nomogram.png"), "C", "2350x1700")
calibration_img <- read_panel(file.path(fig_dir, "Block18D_calibration.png"), "D", "1700x1700")
roc_img <- read_panel(file.path(fig_dir, "Block18E_time_roc.png"), "E", "1700x1700")

top_row <- image_append(c(forest_u, forest_m), stack = FALSE)
bottom_row <- image_append(c(nomogram_img, calibration_img, roc_img), stack = FALSE)
master <- image_append(c(top_row, bottom_row), stack = TRUE)
master <- image_border(master, color = "white", geometry = "34x34")
image_write(master, file.path(fig_dir, "Block18_independent_prognostic_nomogram_master_figure.png"))
image_write(master, file.path(fig_dir, "Block18_independent_prognostic_nomogram_master_figure.pdf"))

readme_lines <- c(
  "# Block 18: independent prognostic analysis and nomogram",
  "",
  "Method implemented:",
  "- TCGA-LIHC survival tumors were used as the prognostic training cohort.",
  "- Block 15 risk score and available clinical features were tested by univariate Cox regression plus PH testing.",
  "- PH-pass and univariate-significant factors were entered into multivariate Cox regression.",
  "- Pathologic T was retained in univariate analysis but excluded from multivariate Cox when it was nearly collinear with AJCC stage.",
  "- Independent prognostic factors were used to build the nomogram, calibration plot, and 1/3/5-year time-dependent ROC curves.",
  "- Histologic grade was not evaluated because the local TCGA-LIHC clinical table has no usable grade column; the tumor_stage column is empty.",
  "",
  paste0("Independent variables: ", paste(independent_vars, collapse = ", ")),
  paste0("Nomogram variables: ", paste(nomogram_vars, collapse = ", ")),
  paste0("Nomogram AUCs: 1y=", sprintf("%.3f", roc_fit$AUC[1]), ", 3y=", sprintf("%.3f", roc_fit$AUC[2]), ", 5y=", sprintf("%.3f", roc_fit$AUC[3])),
  "",
  "Main outputs:",
  "- `figures/Block18_independent_prognostic_nomogram_master_figure.png`",
  "- `figures/Block18_panel_A_univariate_forest.png`",
  "- `figures/Block18_panel_B_multivariate_forest.png`",
  "- `figures/Block18_panel_C_nomogram.png`",
  "- `figures/Block18_panel_D_calibration.png`",
  "- `figures/Block18_panel_E_time_roc.png`"
)
writeLines(readme_lines, con = file.path(out_dir, "README.md"))

script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)[1]
if (!is.na(script_arg)) {
  script_source <- normalizePath(sub("^--file=", "", script_arg), mustWork = TRUE)
  script_target <- normalizePath(file.path(code_dir, "run_block18_independent_prognostic_nomogram.R"), mustWork = FALSE)
  if (!identical(script_source, script_target)) {
    file.copy(script_source, script_target, overwrite = TRUE)
  }
}
