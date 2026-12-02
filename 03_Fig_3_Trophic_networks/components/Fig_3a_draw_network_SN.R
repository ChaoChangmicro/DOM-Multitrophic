# Fig 3a | Draw the SN network.
set.seed(100)
n <- 165
r <- 2  # 控制圆半径

theta <- runif(n, 0, 2*pi)
radius <- sqrt(runif(n, 0, r^2))

x <- radius * cos(theta)
y <- radius * sin(theta)

# 保存为 PDF
pdf("Fig_3a_archaea.pdf", width = 10, height = 10)  # 你可以调节 width/height 控制尺寸

plot(x, y, pch = 16, col = "#80b1d2",
     asp = 1, axes = FALSE, xlab = "", ylab = "",
     xlim = c(-r-0.5, r+0.5), ylim = c(-r-0.5, r+0.5))

# 添加圆边界（可选）
#symbols(0, 0, circles = r, inches = FALSE, add = TRUE, lwd = 2, fg = "gray40")

dev.off()  # 关闭图形设备




set.seed(100)
n <- 281
r <- 2  # 控制圆半径

theta <- runif(n, 0, 2*pi)
radius <- sqrt(runif(n, 0, r^2))

x <- radius * cos(theta)
y <- radius * sin(theta)

# 保存为 PDF
pdf("Fig_3a_bacteria.pdf", width = 10, height = 10)  # 你可以调节 width/height 控制尺寸

plot(x, y, pch = 16, col = "#FB8071",
     asp = 1, axes = FALSE, xlab = "", ylab = "",
     xlim = c(-r-0.5, r+0.5), ylim = c(-r-0.5, r+0.5))

# 添加圆边界（可选）
#symbols(0, 0, circles = r, inches = FALSE, add = TRUE, lwd = 2, fg = "gray40")

dev.off()  # 关闭图形设备





set.seed(100)
n <- 52
r <- 2  # 控制圆半径

theta <- runif(n, 0, 2*pi)
radius <- sqrt(runif(n, 0, r^2))

x <- radius * cos(theta)
y <- radius * sin(theta)

# 保存为 PDF
pdf("Fig_3a_fungi.pdf", width = 10, height = 10)  # 你可以调节 width/height 控制尺寸

plot(x, y, pch = 16, col = "#BEBBDA",
     asp = 1, axes = FALSE, xlab = "", ylab = "",
     xlim = c(-r-0.5, r+0.5), ylim = c(-r-0.5, r+0.5))

# 添加圆边界（可选）
#symbols(0, 0, circles = r, inches = FALSE, add = TRUE, lwd = 2, fg = "gray40")

dev.off()  # 关闭图形设备




set.seed(100)
n <- 136
r <- 2  # 控制圆半径

theta <- runif(n, 0, 2*pi)
radius <- sqrt(runif(n, 0, r^2))

x <- radius * cos(theta)
y <- radius * sin(theta)

# 保存为 PDF
pdf("Fig_3a_algae.pdf", width = 10, height = 10)  # 你可以调节 width/height 控制尺寸

plot(x, y, pch = 16, col = "#8dd3c8",
     asp = 1, axes = FALSE, xlab = "", ylab = "",
     xlim = c(-r-0.5, r+0.5), ylim = c(-r-0.5, r+0.5))

# 添加圆边界（可选）
#symbols(0, 0, circles = r, inches = FALSE, add = TRUE, lwd = 2, fg = "gray40")

dev.off()  # 关闭图形设备




set.seed(100)
n <- 166
r <- 2  # 控制圆半径

theta <- runif(n, 0, 2*pi)
radius <- sqrt(runif(n, 0, r^2))

x <- radius * cos(theta)
y <- radius * sin(theta)

# 保存为 PDF
pdf("Fig_3a_protozoa.pdf", width = 10, height = 10)  # 你可以调节 width/height 控制尺寸

plot(x, y, pch = 16, col = "#b3de6a",
     asp = 1, axes = FALSE, xlab = "", ylab = "",
     xlim = c(-r-0.5, r+0.5), ylim = c(-r-0.5, r+0.5))

# 添加圆边界（可选）
#symbols(0, 0, circles = r, inches = FALSE, add = TRUE, lwd = 2, fg = "gray40")

dev.off()  # 关闭图形设备




set.seed(100)
n <- 13
r <- 2  # 控制圆半径

theta <- runif(n, 0, 2*pi)
radius <- sqrt(runif(n, 0, r^2))

x <- radius * cos(theta)
y <- radius * sin(theta)

# 保存为 PDF
pdf("Fig_3a_inver.pdf", width = 10, height = 10)  # 你可以调节 width/height 控制尺寸

plot(x, y, pch = 16, col = "#fdb563",
     asp = 1, axes = FALSE, xlab = "", ylab = "",
     xlim = c(-r-0.5, r+0.5), ylim = c(-r-0.5, r+0.5))

# 添加圆边界（可选）
symbols(0, 0, circles = r, inches = FALSE, add = TRUE, lwd = 2, fg = "gray40")

dev.off()  # 关闭图形设备
