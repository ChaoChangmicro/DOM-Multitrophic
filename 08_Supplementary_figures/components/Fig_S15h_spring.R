# Fig S15h | Season-specific spring transformation analysis.
# @Project: DOM-in-MicroEco
# @File: Trans_turnover.R
# @Author: Kai Ma
# Date: 14/05/2023


library(tidyfst)

trans <- fread('./molecular_transformations_profile.csv')

geo <- fread('./geo_site.csv')
geo$dendritic <- log1p(geo$Network) 

lat_abun <- cbind(geo[, c(1, 3)], trans[, -1]) %>% reshape2::melt(id.vars = c('site', 'dendritic'))

captrue_trans <- names(table(lat_abun$variable))
slope_t <- matrix(NA, length(captrue_trans), 6)

for (i in 1:length(captrue_trans)) {
  model <- lm(value ~ dendritic, data = filter_dt(lat_abun, variable == captrue_trans[i]))
  summ <- summary(model)
  res <- summ$coefficients
  
  # 检查p值是否存在且有效
  if (nrow(res) >= 2 && !is.na(res[2, 4]) && res[2, 4] <= 0.05) {
    message(captrue_trans[i])
    mse <- sum(summ$residuals**2)/length(summ$residuals)
    
    if (res[2, 4] <= 0.001) {
      star <- '***'
    } else if (res[2, 4] <= 0.01) {
      star <- '**'
    } else if (res[2, 4] <= 0.05) {
      star <- '*'
    } else if (res[2, 4] <= 0.1) {
      star <- '.'
    } else {
      star <- ''
    }
    slope_t[i, ] <- c(captrue_trans[i], res[2, 1], res[2, 3], res[2, 4], star, mse)
  } else {
    # 处理无法计算p值的情况
    message(paste("跳过", captrue_trans[i], ": p值不可用"))
    slope_t[i, ] <- c(captrue_trans[i], NA, NA, NA, NA, NA)
  }
}

colnames(slope_t) <- c('Name', 'slope', 't_value', 'P_value', 'star', 'MSE')
slope_t <- as.data.frame(slope_t[!is.na(slope_t[, 1]), ])
bio <- fread('./Biotic-abiotic-transfromation-classification.csv')
slope_t_bio <- merge(slope_t, bio)
slope_t_bio$slope <- as.numeric(slope_t_bio$slope)
slope_t_bio$MSE <- as.numeric(slope_t_bio$MSE)
slope_t_bio <- arrange_dt(slope_t_bio, slope)
slope_t_bio
nrow(slope_t_bio)
fwrite(slope_t_bio, 'trans-slope-P.csv')
