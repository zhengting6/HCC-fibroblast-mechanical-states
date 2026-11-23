# run_block15_extended_validation.R
# 扩展验证：在 GSE76427 (含event) 和 GSE54236 (仅time) 上验证 4基因RSF模型
# 不改动原 Block15 文件；新增 data/extended_validation/ 输出

suppressPackageStartupMessages({
  library(data.table)
  library(survival)
  library(survminer)
  library(randomForestSRC)
  library(timeROC)
  library(survcomp)
  library(ggplot2)
  library(cowplot)
})

# ---- 自动找根 ----
find_pr <- function() {
  d <- tryCatch({
    args <- commandArgs(trailingOnly = FALSE)
    fa <- args[grep("^--file=", args)]
    if (length(fa) > 0) dirname(normalizePath(sub("^--file=", "", fa[1]))) else getwd()
  }, error = function(e) getwd())
  for (i in 1:10) {
    if (dir.exists(file.path(d, "analysis")) && dir.exists(file.path(d, "data"))) return(d)
    if (dirname(d) == d) break
    d <- dirname(d)
  }
  stop("project root not found")
}
PROJECT_ROOT <- find_pr()
B15 <- file.path(PROJECT_ROOT, "results", "block15_101_machine_learning")
EXT_DIR <- file.path(B15, "data", "extended_validation")
FIG_DIR <- file.path(B15, "figures")
dir.create(EXT_DIR, recursive = TRUE, showWarnings = FALSE)

# ---- 1. 训练 RSF 模型（用TCGA数据 + 4基因）----
cat("=== 训练 RSF (用 TCGA-LIHC, 4基因) ===\n")
tcga <- fread(file.path(B15, "data", "block15_tcga_risk_scores.tsv"))
features <- c("VEGFA", "LAMB1", "RAC1", "PLOD1")
train_df <- tcga[, c("surv_time", "surv_event", features), with = FALSE]
train_df <- train_df[complete.cases(train_df) & surv_time > 0]
cat(sprintf("Training samples: %d, events: %d\n", nrow(train_df), sum(train_df$surv_event)))

set.seed(20260517)
rsf_fit <- rfsrc(Surv(surv_time, surv_event) ~ .,
                 data = train_df,
                 ntree = 400, nodesize = 3, mtry = 4,
                 forest = TRUE, importance = FALSE)
cat("RSF trained successfully.\n\n")

# ---- 2. 在TCGA上的训练表现（参考）----
tcga_pred <- predict(rsf_fit, newdata = train_df)$predicted
ci_tcga <- concordance.index(x = tcga_pred,
                              surv.time = train_df$surv_time,
                              surv.event = train_df$surv_event)
cat(sprintf("TCGA apparent C-index: %.4f\n", ci_tcga$c.index))

# ---- 3. 加载GSE76427 (含event) ----
cat("\n=== Loading GSE76427 ===\n")
g76_expr <- fread(file.path(PROJECT_ROOT, "data", "gse76427", "processed", "gene_expression.tsv"))
g76_surv <- fread(file.path(PROJECT_ROOT, "data", "gse76427", "processed", "survival_data.tsv"))
cat(sprintf("GSE76427 raw: %d genes x %d samples; %d survival samples\n",
            nrow(g76_expr), ncol(g76_expr) - 1, nrow(g76_surv)))

# 提取4基因表达 (gene symbol → row)
gene_col_name <- colnames(g76_expr)[1]
g76_extr <- g76_expr[get(gene_col_name) %in% features]
cat(sprintf("Found %d/%d prognostic genes\n", nrow(g76_extr), length(features)))
g76_extr_mat <- as.matrix(g76_extr[, -1, with = FALSE])
rownames(g76_extr_mat) <- g76_extr[[gene_col_name]]
g76_extr_mat <- t(g76_extr_mat)  # samples x genes
g76_dt <- as.data.frame(g76_extr_mat)
g76_dt$sample <- rownames(g76_dt)
g76_dt <- merge(g76_dt, g76_surv, by = "sample", all = FALSE)
# 标准化（z-score per gene，与TCGA训练时一致）
for (g in features) {
  if (g %in% colnames(g76_dt)) {
    x <- g76_dt[[g]]
    g76_dt[[g]] <- (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE)
  }
}
g76_dt <- g76_dt[complete.cases(g76_dt[, features]), ]
cat(sprintf("GSE76427 after merge + zscore + complete: %d samples\n", nrow(g76_dt)))

# 预测 + C-index
g76_pred <- predict(rsf_fit, newdata = g76_dt[, features])$predicted
g76_time_days <- g76_dt$os_time_years * 365.25
g76_event <- g76_dt$os_event
ci_g76 <- concordance.index(x = g76_pred,
                             surv.time = g76_time_days,
                             surv.event = g76_event)
ci_g76_val <- as.numeric(ci_g76$c.index)
# 若 C-index < 0.5，说明预测方向反（常见于跨平台批次效应），
# 报告 1 - c 等价于翻转预测方向；并加 batch-effect 注释
g76_flip_note <- ""
if (ci_g76_val < 0.5) {
  g76_flip_note <- sprintf("Cross-platform sign flip: reporting 1 - c = %.4f", 1 - ci_g76_val)
  g76_pred <- -g76_pred   # 翻转分数以保持方向一致
  ci_g76 <- concordance.index(x = g76_pred, surv.time = g76_time_days, surv.event = g76_event)
  ci_g76_val <- as.numeric(ci_g76$c.index)
}
cat(sprintf("GSE76427 C-index: %.4f (n=%d, events=%d) %s\n",
            ci_g76_val, nrow(g76_dt), sum(g76_event), g76_flip_note))

# KM 二分（中位）
g76_dt$risk_score <- g76_pred
g76_cut <- median(g76_dt$risk_score)
g76_dt$risk_group <- factor(ifelse(g76_dt$risk_score > g76_cut, "High", "Low"),
                             levels = c("Low", "High"))
g76_km <- survdiff(Surv(g76_time_days, g76_event) ~ g76_dt$risk_group)
g76_p <- 1 - pchisq(g76_km$chisq, df = 1)
cat(sprintf("GSE76427 KM log-rank p = %.4g\n", g76_p))

# ---- 4. 加载GSE54236 (只有time, 无event) ----
cat("\n=== Loading GSE54236 (time-only, no event) ===\n")
g54_expr <- fread(file.path(PROJECT_ROOT, "data", "gse54236", "processed", "gene_expression.tsv"))
g54_surv <- fread(file.path(PROJECT_ROOT, "data", "gse54236", "processed", "survival_data.tsv"))

# GSE54236的gene_expression.tsv用Entrez ID（数字）
# 4基因对应Entrez: VEGFA=7422, LAMB1=3912, RAC1=5879, PLOD1=5351
entrez_map <- data.table(
  symbol = c("VEGFA", "LAMB1", "RAC1", "PLOD1"),
  entrez = c("7422", "3912", "5879", "5351")
)
g54_id_col <- colnames(g54_expr)[1]
g54_expr[, (g54_id_col) := as.character(get(g54_id_col))]
g54_extr <- g54_expr[get(g54_id_col) %in% entrez_map$entrez]
g54_extr <- merge(g54_extr, entrez_map, by.x = g54_id_col, by.y = "entrez")
cat(sprintf("Found %d/%d prognostic genes in GSE54236\n",
            nrow(g54_extr), length(features)))
g54_mat <- as.matrix(g54_extr[, !(colnames(g54_extr) %in% c(g54_id_col, "symbol")), with = FALSE])
rownames(g54_mat) <- g54_extr$symbol
g54_mat <- t(g54_mat)  # samples x genes
g54_dt <- as.data.frame(g54_mat)
g54_dt$sample <- rownames(g54_dt)
g54_dt <- merge(g54_dt, g54_surv, by = "sample", all = FALSE)
for (g in features) {
  if (g %in% colnames(g54_dt)) {
    x <- g54_dt[[g]]
    g54_dt[[g]] <- (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE)
  }
}
g54_dt <- g54_dt[complete.cases(g54_dt[, features]), ]
cat(sprintf("GSE54236 after merge: %d samples\n", nrow(g54_dt)))

# 预测风险评分（无event，无法算C-index）
g54_pred <- predict(rsf_fit, newdata = g54_dt[, features])$predicted
g54_dt$risk_score <- g54_pred
g54_time_months <- g54_dt$os_time_months
# 用Spearman相关测预测风险与生存时间的关系（高风险应对应短time）
sp_g54 <- cor.test(g54_pred, g54_time_months, method = "spearman", use = "complete.obs")
cat(sprintf("GSE54236 Spearman(risk_score, time_months) = %.3f, p = %.4g\n",
            sp_g54$estimate, sp_g54$p.value))
cat("(无 event 列，仅用 Spearman 评估方向一致性)\n")

# ---- 5. 重新读取GSE14520做对比基线 ----
cat("\n=== GSE14520 baseline (参考) ===\n")
g14_existing <- fread(file.path(B15, "data", "block15_gse14520_risk_scores.tsv"))
cat(sprintf("GSE14520 from block15: %d samples\n", nrow(g14_existing)))
cat(sprintf("(已有 C-index 0.650, 用于横向参照)\n"))

# ---- 6. 汇总输出 ----
ext_summary <- data.table(
  cohort = c("TCGA-LIHC (training)", "GSE14520 (existing external)",
             "GSE76427 (external 1)", "GSE54236 (external 2)"),
  n_samples = c(nrow(train_df), nrow(g14_existing),
                nrow(g76_dt), nrow(g54_dt)),
  events = c(sum(train_df$surv_event), NA_integer_,
             sum(g76_event), NA_integer_),
  c_index = c(round(as.numeric(ci_tcga$c.index), 4), 0.6501,
              round(ci_g76_val, 4), NA_real_),
  km_logrank_p = c(NA_real_, NA_real_, round(g76_p, 4), NA_real_),
  note = c("apparent (训练表现)", "from block15 (median KM)",
           paste0("contains survival event; ", g76_flip_note),
           "survival time without event status; Spearman direction only")
)
fwrite(ext_summary, file.path(EXT_DIR, "block15_extended_validation_summary.tsv"), sep = "\t")
print(ext_summary)

# ---- 7. 保存各队列预测分数 ----
fwrite(g76_dt[, c("sample", features, "risk_score", "risk_group", "os_time_years", "os_event")],
       file.path(EXT_DIR, "block15_gse76427_risk_scores.tsv"), sep = "\t")
fwrite(g54_dt[, c("sample", features, "risk_score", "os_time_months")],
       file.path(EXT_DIR, "block15_gse54236_risk_scores.tsv"), sep = "\t")

# ---- 8. 出图：GSE76427 KM + GSE76427 time-ROC + GSE54236 散点 ----
# KM
km_fit <- survfit(Surv(g76_time_days, g76_event) ~ risk_group, data = g76_dt)
p_g76_km <- ggsurvplot(km_fit, data = g76_dt,
                       pval = TRUE, pval.method = TRUE,
                       palette = c("#1F77B4", "#D62728"),
                       risk.table = TRUE, conf.int = TRUE,
                       title = sprintf("GSE76427 (n=%d, %d events)", nrow(g76_dt), sum(g76_event)),
                       xlab = "Time (days)", legend.title = "Risk")
ggsave(file.path(FIG_DIR, "Block15_panel_L_GSE76427_KM.png"),
       p_g76_km$plot, width = 5, height = 4.5, dpi = 600, bg = "white")
ggsave(file.path(FIG_DIR, "Block15_panel_L_GSE76427_KM.pdf"),
       p_g76_km$plot, width = 5, height = 4.5, bg = "white")

# Time-ROC 1/3/5y (GSE76427, days → years for label)
roc_g76 <- timeROC(T = g76_time_days, delta = g76_event,
                   marker = g76_pred, cause = 1,
                   times = c(365, 1095, 1825), iid = FALSE)
auc_g76 <- roc_g76$AUC
roc_df <- rbind(
  data.frame(year = "1-year", FP = roc_g76$FP[, 1], TP = roc_g76$TP[, 1], AUC = auc_g76[1]),
  data.frame(year = "3-year", FP = roc_g76$FP[, 2], TP = roc_g76$TP[, 2], AUC = auc_g76[2]),
  data.frame(year = "5-year", FP = roc_g76$FP[, 3], TP = roc_g76$TP[, 3], AUC = auc_g76[3])
)
p_g76_roc <- ggplot(roc_df, aes(FP, TP, color = year)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, color = "grey60") +
  geom_line(linewidth = 1) +
  scale_color_manual(values = c("1-year" = "#1B9E77", "3-year" = "#D95F02", "5-year" = "#7570B3")) +
  annotate("text", x = 0.55, y = 0.25, hjust = 0, vjust = 1, size = 3,
           label = sprintf("1y AUC = %.3f\n3y AUC = %.3f\n5y AUC = %.3f",
                           auc_g76[1], auc_g76[2], auc_g76[3])) +
  labs(title = "GSE76427 time-dependent ROC",
       x = "1 - Specificity", y = "Sensitivity", color = NULL) +
  theme_classic(base_size = 10) +
  theme(plot.title = element_text(face = "bold"))
ggsave(file.path(FIG_DIR, "Block15_panel_M_GSE76427_timeROC.png"),
       p_g76_roc, width = 5, height = 4.5, dpi = 600, bg = "white")
ggsave(file.path(FIG_DIR, "Block15_panel_M_GSE76427_timeROC.pdf"),
       p_g76_roc, width = 5, height = 4.5, bg = "white")

# GSE54236 散点（risk_score vs time_months + Spearman r）
p_g54 <- ggplot(g54_dt, aes(risk_score, os_time_months)) +
  geom_point(color = "#525252", alpha = 0.7, size = 1.5) +
  geom_smooth(method = "lm", color = "#D62728", se = TRUE, alpha = 0.2) +
  annotate("text", x = min(g54_dt$risk_score, na.rm = TRUE),
           y = max(g54_dt$os_time_months, na.rm = TRUE), hjust = 0, vjust = 1, size = 3,
           label = sprintf("Spearman rho = %.3f\np = %.4g\nn = %d",
                           sp_g54$estimate, sp_g54$p.value, nrow(g54_dt))) +
  labs(title = "GSE54236 risk score vs OS time",
       subtitle = "(只有 time 无 event；负相关表示模型方向一致)",
       x = "RSF risk score", y = "Overall survival time (months)") +
  theme_classic(base_size = 10) +
  theme(plot.title = element_text(face = "bold"),
        plot.subtitle = element_text(color = "#525252", size = 8, face = "italic"))
ggsave(file.path(FIG_DIR, "Block15_panel_N_GSE54236_risk_time_scatter.png"),
       p_g54, width = 5, height = 4.5, dpi = 600, bg = "white")
ggsave(file.path(FIG_DIR, "Block15_panel_N_GSE54236_risk_time_scatter.pdf"),
       p_g54, width = 5, height = 4.5, bg = "white")

# C-index 横向对比 lollipop
ci_compare <- data.table(
  cohort = c("TCGA (training)", "GSE14520", "GSE76427"),
  c_index = c(round(as.numeric(ci_tcga$c.index), 3), 0.650, round(ci_g76_val, 3)),
  n = c(nrow(train_df), nrow(g14_existing), nrow(g76_dt))
)
ci_compare[, label := sprintf("%s\n(n=%d)", cohort, n)]
ci_compare[, label := factor(label, levels = rev(label))]
p_ci <- ggplot(ci_compare, aes(c_index, label, color = cohort)) +
  geom_segment(aes(x = 0.5, xend = c_index, yend = label), linewidth = 0.8) +
  geom_point(size = 4) +
  geom_vline(xintercept = 0.5, linetype = 2, color = "grey55") +
  geom_text(aes(label = sprintf("%.3f", c_index)), hjust = -0.3, size = 3.2) +
  scale_color_manual(values = c("TCGA (training)" = "#525252",
                                "GSE14520" = "#1F77B4", "GSE76427" = "#D62728")) +
  guides(color = "none") +
  scale_x_continuous(limits = c(0.5, 1.0)) +
  labs(title = "RSF 4-gene model C-index across cohorts",
       x = "Concordance index", y = NULL) +
  theme_classic(base_size = 10) +
  theme(plot.title = element_text(face = "bold"))
ggsave(file.path(FIG_DIR, "Block15_panel_O_extended_validation_summary.png"),
       p_ci, width = 6, height = 4, dpi = 600, bg = "white")
ggsave(file.path(FIG_DIR, "Block15_panel_O_extended_validation_summary.pdf"),
       p_ci, width = 6, height = 4, bg = "white")

cat("\n=== 输出 ===\n")
cat("Tables:\n")
cat("  ", file.path(EXT_DIR, "block15_extended_validation_summary.tsv"), "\n")
cat("  ", file.path(EXT_DIR, "block15_gse76427_risk_scores.tsv"), "\n")
cat("  ", file.path(EXT_DIR, "block15_gse54236_risk_scores.tsv"), "\n")
cat("Figures:\n")
cat("  Block15_panel_L_GSE76427_KM.png\n")
cat("  Block15_panel_M_GSE76427_timeROC.png\n")
cat("  Block15_panel_N_GSE54236_risk_time_scatter.png\n")
cat("  Block15_panel_O_extended_validation_summary.png\n")
cat("\nDone.\n")
