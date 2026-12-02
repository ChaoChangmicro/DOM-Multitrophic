# Fig S15f | Abundance or molecular signal distributions for invertebrates.
# ===================== 依赖加载 =====================
# install.packages(c("sads","mobsim","tidyfst","VGAM","bbmle","truncdist","ggplot2"))
library(sads)
library(mobsim)
library(tidyfst)
library(VGAM)
library(bbmle)
library(truncdist)
library(ggplot2)

# ===================== 原有小工具 =====================
Rsquare <- function(obs, pred){
  1 - (sum((log10(obs) - log10(pred))^2) / sum((log10(obs) - mean(log10(obs)))^2))
}
se <- function(x, na.rm = FALSE){
  x <- as.numeric(x)
  stats::sd(x, na.rm = na.rm) / sqrt(length(x) - sum(is.na(x)))
}
rank_abun <- function(abun_vet){
  rep(names(table(log10(abun_vet))), table(log10(abun_vet))) |> rev() |> as.numeric()
}

# ===================== Zipf 拟合（保持原逻辑） =====================
fitsad_zipf <- function(x, N, trunc, start.value, upper = 20, ...) {
  dots <- list(...)
  if (any(x <= 0)) stop("All x must be positive integers")
  if (!missing(trunc)) {
    if (min(x) <= trunc) stop("truncation point should be lower than the lowest data value")
  }
  if (missing(N)) N <- sum(x)
  if (missing(start.value)) {
    p <- x / sum(x)
    lzipf <- function(s, N) -s * log(1:N) - log(sum(1 / (1:N)^s))
    opt.f <- function(s) sum((log(p) - lzipf(s, length(p)))^2)
    opt <- optimize(opt.f, c(0.5, length(p)))
    sss <- opt$minimum
  } else sss <- start.value
  if (missing(trunc)) {
    LL <- function(N, s) -sum(dzipf(x, N = N, s = s, log = TRUE))
  } else {
    LL <- function(N, s) -sum(dtrunc("zipf", x = x, coef = list(N = N, s = s), trunc = trunc, log = TRUE))
  }
  result <- do.call("mle2", c(list(LL,
                                   start = list(s = sss),
                                   data = list(x = x),
                                   fixed = list(N = N),
                                   method = "Brent",
                                   lower = 0,
                                   upper = upper), dots))
  if (abs(as.numeric(result@coef) - upper) < 0.001) {
    warning("mle equal to upper bound provided.\n Try increase value for the 'upper' argument")
  }
  new("fitsad", result, sad = "zipf", distr = "discrete", trunc = ifelse(missing(trunc), NaN, trunc))
}

# ===================== 新增：提取系数与SE =====================
get_coef_se <- function(fit, fixed_names = NULL){
  cf <- try(as.numeric(fit@fullcoef), silent = TRUE)
  if (inherits(cf, "try-error")) cf <- as.numeric(coef(fit))
  nm <- names(fit@fullcoef)
  if (is.null(nm) || any(nm == "")) nm <- paste0("par", seq_along(cf))
  vc <- try(vcov(fit), silent = TRUE)
  se_vec <- rep(NA_real_, length(cf))
  if (!inherits(vc, "try-error") && is.matrix(vc)) {
    got <- intersect(nm, colnames(vc))
    if (length(got) > 0) {
      se_vec[match(got, nm)] <- sqrt(diag(vc))[match(got, colnames(vc))]
    }
  }
  if (!is.null(fixed_names)) {
    idx <- match(fixed_names, nm, nomatch = 0)
    if (any(idx > 0)) se_vec[idx[idx > 0]] <- NA_real_
  }
  data.frame(term = nm, estimate = cf, std_error = se_vec, stringsAsFactors = FALSE)
}

# ===================== 新增：计算 log–log 斜率及 SE =====================
get_loglog_slope <- function(pred){
  rk <- seq_along(pred)
  df <- data.frame(x = log10(rk), y = log10(as.numeric(pred)))
  fit <- lm(y ~ x, data = df)
  sm  <- summary(fit)
  c(slope = coef(sm)[2, "Estimate"],
    slope_se = coef(sm)[2, "Std. Error"],
    intercept = coef(sm)[1, "Estimate"],
    intercept_se = coef(sm)[1, "Std. Error"],
    r2 = sm$r.squared)
}

# ===================== 新增：安全预测工具（优先 sim_sad，失败回退） =====================
safe_pred_from_fit <- function(fit_obj, model = c("poilog","ls","bs"),
                               s_pool = NULL, n_sim = NULL, sad_coef = NULL,
                               fix_s_sim = TRUE) {
  model <- match.arg(model)
  ok_vec <- function(v) {
    is.numeric(v) && length(v) > 0 && all(is.finite(v)) && sum(v) > 0 && !all(v == 0)
  }
  # 1) 首选：mobsim::sim_sad
  pred <- try({
    mobsim::sim_sad(s_pool = s_pool, n_sim = n_sim,
                    sad_type = model, sad_coef = sad_coef,
                    fix_s_sim = fix_s_sim)
  }, silent = TRUE)
  if (inherits(pred, "try-error") || !ok_vec(pred)) {
    # 2) 回退：sads::radpred（fitsad 对象的期望秩丰度）
    pred <- try({
      v <- sads::radpred(fit_obj)
      as.numeric(v)
    }, silent = TRUE)
  }
  if (inherits(pred, "try-error") || !ok_vec(pred)) {
    # 3) 兜底：拟合使用的观测序列
    pred <- try(as.numeric(fit_obj@data$x), silent = TRUE)
  }
  # 统一清洗 → 正整数降序
  pred <- suppressWarnings(round(as.numeric(pred), 0))
  pred <- pred[is.finite(pred)]
  pred <- pred[pred > 0]
  if (length(pred) == 0) pred <- 1L
  sort(pred, decreasing = TRUE)
}

# ===================== 主函数：SAD_models（仅对预测处做最小改动） =====================
SAD_models <- function(data){
  require(sads); require(mobsim); require(tidyfst)
  xx <- matrix(0, nrow(data), 4)
  rank_sample <- list()
  param_rows  <- list()
  slope_rows  <- list()   # 逐样本×模型斜率记录
  
  for (r in 1:nrow(data)) {
    cat("Fitting sample", r, "\n")
    obs <- round(data[r, ], 0) |> as.integer() |> sort(decreasing = TRUE)
    obs <- obs[obs > 0]
    if (length(obs) < 2 || sum(obs) <= 1) {
      warning(sprintf("Sample %d skipped due to insufficient positive counts.", r))
      next
    }
    
    # 1) Lognormal（poilog）
    pl <- fitsad(obs, "poilog")
    pred_pl <- tryCatch(
      sim_sad(
        s_pool = length(pl@data$x),
        n_sim  = sum(pl@data$x),
        sad_type = "poilog",
        sad_coef = list(mu = pl@fullcoef[1], sig = pl@fullcoef[2]),
        fix_s_sim = TRUE
      ),
      error = function(e) NULL
    )
    if (is.null(pred_pl) || length(pred_pl) == 0 || any(!is.finite(pred_pl)) || sum(pred_pl) == 0) {
      pred_pl <- safe_pred_from_fit(
        fit_obj = pl, model = "poilog",
        s_pool = length(pl@data$x),
        n_sim  = sum(pl@data$x),
        sad_coef = list(mu = pl@fullcoef[1], sig = pl@fullcoef[2]),
        fix_s_sim = TRUE
      )
    }
    Rq_pl <- Rsquare(obs, pred_pl)
    
    # 2) Log-series
    ls <- fitsad(obs, "ls")
    pred_ls <- tryCatch(
      sim_sad(
        s_pool = NULL,
        n_sim  = sum(ls@data$x),
        sad_type = "ls",
        sad_coef = list(N = ls@fullcoef[1], alpha = ls@fullcoef[2]),
        fix_s_sim = TRUE
      ),
      error = function(e) NULL
    )
    if (is.null(pred_ls) || length(pred_ls) == 0 || any(!is.finite(pred_ls)) || sum(pred_ls) == 0) {
      pred_ls <- safe_pred_from_fit(
        fit_obj = ls, model = "ls",
        s_pool = NULL,
        n_sim  = sum(ls@data$x),
        sad_coef = list(N = ls@fullcoef[1], alpha = ls@fullcoef[2]),
        fix_s_sim = TRUE
      )
    }
    Rq_ls <- Rsquare(obs, pred_ls)
    
    # 3) Broken-stick
    bs <- fitsad(obs, "bs")
    pred_bs <- tryCatch(
      sim_sad(
        s_pool = NULL,
        n_sim  = sum(bs@data$x),
        sad_type = "bs",
        sad_coef = list(N = bs@fullcoef[1], S = bs@fullcoef[2]),
        fix_s_sim = TRUE
      ),
      error = function(e) NULL
    )
    if (is.null(pred_bs) || length(pred_bs) == 0 || any(!is.finite(pred_bs)) || sum(pred_bs) == 0) {
      pred_bs <- safe_pred_from_fit(
        fit_obj = bs, model = "bs",
        s_pool = NULL,
        n_sim  = sum(bs@data$x),
        sad_coef = list(N = bs@fullcoef[1], S = bs@fullcoef[2]),
        fix_s_sim = TRUE
      )
    }
    Rq_bs <- Rsquare(obs, pred_bs)
    
    # 4) Zipf（你的自定义逻辑 + 稳健兜底）
    zi <- fitsad_zipf(obs)
    pred_zi <- try({
      zvec <- VGAM::rzipf(length(zi@data$x), zi@fullcoef[1], zi@fullcoef[2]) |> sort(decreasing = TRUE)
      prop <- zvec / sum(zvec); names(prop) <- paste0("species", 1:length(zvec))
      tab <- sample(paste0("species", 1:length(zvec)), zi@fullcoef[1], replace = TRUE, prob = prop) |>
        factor(levels = names(prop)) |> table() |> sort(decreasing = TRUE)
      tab[tab == 0] <- 1
      as.numeric(tab)
    })
    if (inherits(pred_zi, "try-error") || length(pred_zi) == 0 || any(!is.finite(pred_zi)) || sum(pred_zi) == 0) {
      pred_zi <- try({
        v <- sads::radpred(zi); as.numeric(v)
      }, silent = TRUE)
      if (inherits(pred_zi, "try-error") || length(pred_zi) == 0) pred_zi <- as.numeric(zi@data$x)
      pred_zi <- round(pred_zi, 0); pred_zi <- pred_zi[pred_zi > 0]
      pred_zi <- sort(pred_zi, decreasing = TRUE)
    }
    Rq_zi <- Rsquare(obs, pred_zi)
    
    # ===== rank-abundance 数据 =====
    rank_sample[[r]] <- sapply(
      list(Observed = obs,
           `Lognormal` = pred_pl,
           `Broken-stick` = pred_bs,
           `Log-series` = pred_ls,
           `Zipf` = pred_zi),
      rank_abun
    ) |> mutate_dt(rank = seq(1, length(obs)), reps = r)
    
    # ===== R² =====
    Rsquare_vec <- c(Rq_pl, Rq_ls, Rq_bs, Rq_zi)
    xx[r, ] <- Rsquare_vec
    colnames(xx) <- c("Lognormal","Log-series","Broken-stick","Zipf")
    
    # ===== 参数表 =====
    param_rows[[r]] <- rbind(
      cbind(sample = r, model = "Lognormal",
            get_coef_se(pl), 
            AIC = tryCatch(AIC(pl), error = function(e) NA_real_),
            logLik = tryCatch(as.numeric(logLik(pl)), error = function(e) NA_real_)),
      cbind(sample = r, model = "Log-series",
            get_coef_se(ls),
            AIC = tryCatch(AIC(ls), error = function(e) NA_real_),
            logLik = tryCatch(as.numeric(logLik(ls)), error = function(e) NA_real_)),
      cbind(sample = r, model = "Broken-stick",
            get_coef_se(bs),
            AIC = tryCatch(AIC(bs), error = function(e) NA_real_),
            logLik = tryCatch(as.numeric(logLik(bs)), error = function(e) NA_real_)),
      cbind(sample = r, model = "Zipf",
            get_coef_se(zi, fixed_names = c("N")),
            AIC = tryCatch(AIC(zi), error = function(e) NA_real_),
            logLik = tryCatch(as.numeric(logLik(zi)), error = function(e) NA_real_))
    )
    
    # ===== 新增：斜率（lm: log10(pred) ~ log10(rank)） =====
    slope_rows[[r]] <- rbind(
      c(sample = r, model = "Lognormal", get_loglog_slope(pred_pl)),
      c(sample = r, model = "Log-series", get_loglog_slope(pred_ls)),
      c(sample = r, model = "Broken-stick", get_loglog_slope(pred_bs)),
      c(sample = r, model = "Zipf",       get_loglog_slope(pred_zi))
    )
  }
  
  # 汇总
  M  <- colMeans(xx, na.rm = TRUE)
  SE <- apply(xx, 2, se)
  best_idx <- apply(xx, 1, function(z) if (all(is.na(z))) NA_integer_ else which.max(z))
  counts <- table(factor(best_idx, levels = seq_len(ncol(xx))))
  prob <- as.numeric(counts) / sum(counts)
  names(prob) <- colnames(xx)
  
  params_tbl <- data.table::rbindlist(param_rows, use.names = TRUE, fill = TRUE)
  slopes_tbl <- data.table::rbindlist(lapply(slope_rows, function(m) {
    as.data.frame(m, stringsAsFactors = FALSE)
  }), use.names = TRUE, fill = TRUE)
  # 转换数值列
  num_cols <- c("sample","slope","slope_se","intercept","intercept_se","r2")
  suppressWarnings({
    slopes_tbl[, (num_cols) := lapply(.SD, as.numeric), .SDcols = num_cols]
  })
  
  # 按模型汇总平均斜率 ± SE（跨样本）
  slopes_summary <- slopes_tbl[, .(
    n = .N,
    mean_slope = mean(slope, na.rm = TRUE),
    se_slope   = sd(slope,  na.rm = TRUE) / sqrt(sum(!is.na(slope)))
  ), by = .(model)]
  
  list(
    Rsq = xx, mean = M, se = SE, prob = prob,
    rank_sample = data.table::rbindlist(rank_sample, use.names = TRUE, fill = TRUE),
    params = params_tbl,
    slopes_per_sample = slopes_tbl,
    slopes_summary = slopes_summary
  )
}

# ===================== 示例运行（按你的方式） =====================
set.seed(1)
abund_mat <- read.csv("invertebrate-combo.csv", row.names = 1, check.names = FALSE)
abund_mat <- abund_mat[rowSums(abund_mat) != 0, ]
abund_mat <- t(abund_mat)

res <- SAD_models(abund_mat)

# 查看关键信息
str(res$prob)
print(res$slopes_summary)


# 查看“平均斜率 ± SE”
res$slopes_summary
# 查看逐样本的斜率与SE
head(res$slopes_per_sample)
# 查看各模型的 R^2（每行一个样本，四列四个模型）
res$Rsq
res$mean  # 四个模型的平均 R^2
res$se    # 四个模型 R^2 的 SE
res$prob  # 每个模型成为样本内“最佳”的比例

# ===================== 可视化：模型优劣 & rank-abundance =====================
# (A) 各模型 R^2 的均值±SE
df_sum <- data.frame(
  model = names(res$mean),
  R2_mean = as.numeric(res$mean),
  R2_se   = as.numeric(res$se)
)
write.csv(df_sum,file = "result_df_sum_invertebrate.csv")
df_all <- data.frame(
  res = res$slopes_per_sample
)
write.csv(df_sum,file = "result_df_all_invertebrate.csv")

ggplot(df_sum, aes(x = model, y = R2_mean)) +
  geom_point(size = 3) +
  geom_errorbar(aes(ymin = R2_mean - R2_se, ymax = R2_mean + R2_se), width = 0.2) +
  labs(x = "SAD 模型", y = expression(R^2), title = "SAD 拟合优度（均值±SE）") +
  theme_bw(base_size = 12)

# (B) 最佳模型出现频率（“饼图”或条形图均可）
df_prob <- data.frame(model = names(res$prob), p = as.numeric(res$prob))
ggplot(df_prob, aes(x = model, y = p)) +
  geom_col() +
  scale_y_continuous(labels = scales::percent) +
  labs(x = "SAD 模型", y = "成为最佳模型的比例", title = "最佳模型的样本占比") +
  theme_bw(base_size = 12)

# (C) 选取第 1 个样本的 rank-abundance 曲线对比
library(dplyr)
rank1 <- res$rank_sample |> as.data.frame() |> filter(reps == 1)
rank_long <- tidyr::pivot_longer(rank1, cols = c("Observed","Lognormal","Broken-stick","Log-series","Zipf"),
                                 names_to = "Series", values_to = "Abundance")
ggplot(rank_long, aes(rank, Abundance, color = Series)) +
  geom_line() + scale_y_log10() +
  labs(x = "Rank", y = "Abundance (log10)", title = "Rank–abundance 对比（样本1）") +
  theme_bw(base_size = 12)


# ===================== 一次性整合绘图与导出 =====================
# 前提：你已运行完 SAD_models，并且有对象 res

# ---- 依赖 ----
suppressPackageStartupMessages({
  library(ggplot2)
  library(cowplot)
  library(grid)
  library(dplyr)
  library(tidyr)
  library(scales)
})

# ---- 1) 基本设置 ----
sample_to_show <- 1
model_levels <- c("Lognormal","Log-series","Broken-stick","Zipf")
model_cols <- c(
  "Lognormal"    = "#F29941",
  "Log-series"   = "#C5297C",
  "Broken-stick" = "#50388F",
  "Zipf"         = "#6AB239"
)

# 图例标签（平均斜率 ± SE）
lab_df <- res$slopes_summary |>
  dplyr::mutate(
    model = factor(model, levels = model_levels),
    lab   = sprintf("%s: %.2f \u00B1 %.2f", model, mean_slope, se_slope)
  ) |>
  dplyr::arrange(model)

# 主图数据
rank_df <- res$rank_sample |>
  as.data.frame() |>
  dplyr::filter(reps == sample_to_show) |>
  dplyr::select(rank, `Lognormal`, `Log-series`, `Broken-stick`, `Zipf`) |>
  tidyr::pivot_longer(cols = all_of(model_levels),
                      names_to = "Model", values_to = "Intensity") |>
  dplyr::mutate(
    Model = factor(Model, levels = model_levels),
    y = log10(as.numeric(Intensity))
  )

# ---- 2) 主图（屏幕预览用：保留坐标刻度）----
p_main <- ggplot(rank_df, aes(x = rank, y = y, color = Model)) +
  geom_line(linewidth = 1) +
  scale_color_manual(
    values = model_cols,
    breaks = model_levels,
    labels = lab_df$lab
  ) +
  labs(
    title = "Invertebrate",
    x = "Rank in abundance",
    y = expression(log[10]*"(abundance)"),
    color = NULL
  ) +
  theme_bw(base_size = 14, base_family = "sans") +
  theme(
    panel.background = element_blank(),
    plot.background  = element_blank(),
    panel.grid       = element_blank(),
    axis.line = element_line(color = "black", linewidth = 0.7),
    
    # 坐标标题不加粗
    axis.title.x = element_text(size = 16, face = "plain", vjust = -0.5),
    axis.title.y = element_text(size = 16, face = "plain", vjust =  1.2),
    
    axis.text.x  = element_text(size = 13, color = "black"),
    axis.text.y  = element_text(size = 13, color = "black"),
    
    # 图例无边框
    legend.position   = c(0.27, 0.82),
    legend.background = element_rect(fill = NA, color = NA),
    legend.key        = element_blank(),
    legend.text       = element_text(size = 13, face = "bold", family = "sans"),
    legend.key.width  = unit(1.3, "lines"),
    legend.spacing.y  = unit(0.3, "lines"),
    
    plot.title = element_text(size = 18, hjust = 0.5, face = "bold",
                              margin = margin(b = 8), family = "sans")
  )

# ---- 3) 饼图（只显示最高占比的百分比，非圆环）----
df_prob <- data.frame(model = names(res$prob), p = as.numeric(res$prob)) |>
  dplyr::mutate(
    model = factor(model, levels = model_levels),
    fill  = model_cols[as.character(model)]
  ) |>
  dplyr::arrange(model)

top_idx     <- which.max(df_prob$p)
top_pct_lab <- sprintf("%.2f%%", 100 * df_prob$p[top_idx])

p_pie <-  ggplot(df_prob, aes(x = 1, y = p, fill = model)) +
  geom_col(color = NA, width = 1) +        # 填满圆心
  coord_polar(theta = "y") +
  scale_fill_manual(values = model_cols, breaks = model_levels) +
  guides(fill = "none") +
  theme_void(base_family = "sans") +
  annotate(
    "text",
    x = 1, y = 0,
    label = top_pct_lab,
    size = 4,
    color = "black",
    family = "sans"
  )


# ---- 4) 组合 ----
# 屏幕预览版本（保留坐标刻度）
p_final <- cowplot::ggdraw() +
  cowplot::draw_plot(p_main) +
  cowplot::draw_plot(p_pie, x = 0.64, y = 0.57, width = 0.32, height = 0.38)

# 导出版本：隐藏坐标轴数字与刻度
p_main_export <- p_main +
  theme(axis.text = element_blank(), axis.ticks = element_blank())

p_final_export <- cowplot::ggdraw() +
  cowplot::draw_plot(p_main_export) +
  cowplot::draw_plot(p_pie, x = 0.64, y = 0.57, width = 0.32, height = 0.38)

# ---- 5) 导出（PDF & PNG）----
# PDF：使用 cairo_pdf（不要传 useDingbats），PDF 不需要 dpi
ggsave(
  filename = "Fig_S15f.pdf",
  plot     = p_final_export,
  width    = 8, height = 8,
  device   = grDevices::cairo_pdf,
  bg       = "transparent"   # 如需白底改为 "white"
)
