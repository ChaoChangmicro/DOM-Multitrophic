# Fig S15h | Plot transformed summaries along the spatial gradient.
# ── 必要包 ─────────────────────────────────────────────────────────────────────
library(ggplot2)
library(dplyr)

df <- read.csv("plot_data.csv",header = T,row.names = 1,sep = ",")


scale_factor <- max(df$turnover, na.rm = TRUE) /
  max(df$mse , na.rm = TRUE)

# ── ④ 作图：左轴柱子 + 右轴散点 + x=50 虚线 ────────────────────────────────
col_purple <- "#9B7BB5"   # 柱子颜色
col_blue   <- "#3A8FB7"   # 散点颜色

p <- ggplot(df, aes(x = mass)) +
  # 左轴：柱子（Absolute transformation turnover）
  geom_col(aes(y = turnover),
           width =  0.95,
           fill = col_purple, color = NA, alpha = 0.6) +
  # 右轴：散点（Mean square error ×100，先缩放后绘制）
  geom_point(aes(y = mse  * scale_factor),
             size = 0.4, color = col_blue, alpha = 1) +
  # 竖虚线 x = 50
  geom_vline(xintercept = 50, linetype = "dashed", linewidth = 0.8) +
  # 坐标轴设置与右轴
  scale_x_continuous(
    limits = c(0, 360),
    breaks = seq(0, 360, by = 50),   # 每隔50显示一个刻度
    expand = expansion(mult = c(0.02, 0.02))
  )+
  scale_y_continuous(
    name = "Absolute transformation turnover",
    breaks = seq(0, 26, by = 3),   # 左轴每隔3显示一个刻度
    expand = expansion(mult = c(0, 0.02)),
    sec.axis = sec_axis(
      ~ . / scale_factor,
      name = "Mean square error (×100)",
      breaks = seq(0, 500, by = 50)   # 右轴每隔50显示一个刻度
    )
  ) +
  # 主题尽量贴近：黑框、小面板、无网格
  theme_bw(base_size = 10) +
  theme(
    panel.grid       = element_blank(),
    panel.border     = element_rect(color = "black", linewidth = 1),
    axis.ticks       = element_line(color = "black"),
    axis.title.x     = element_text(margin = margin(t = 6)),
    axis.title.y     = element_text(margin = margin(r = 6)),
    axis.title.y.right = element_text(color = col_blue, margin = margin(l = 6)),
    axis.text.y.right  = element_text(color = col_blue)
  ) +
  labs(x = "Transformation mass (Da)")

p

# ── ⑤ 导出（可选） ────────────────────────────────────────────────────────────
 ggsave("Fig_S15h.pdf", p, width = 3.4, height = 2.9,
        device = grDevices::cairo_pdf)
