# Fig. 5a. Colour scale, labels and layout of the carbon-processing profile.

lab_en <- c("Galactose utilization", "Galacturonate utilization", "Glucuronate utilization", "Galactonate utilization", 
    "Catechol ortho-cleavage", "Catechol meta-cleavage", "Salicylate transformation", "Cinnamate transformation", 
    "Leucine metabolism", "Histidine metabolism", "Lysine metabolism", "Methionine metabolism", "Fatty-acid beta-oxidation", 
    "VLCFA beta-oxidation", "Acylglycerol degradation", "Sphingosine metabolism")

lab_cn <- c("半乳糖利用", "半乳糖醛酸利用", "葡萄糖醛酸利用", "半乳糖酸利用", "邻苯二酚邻位开环", 
    "邻苯二酚间位开环", "水杨酸转化", "肉桂酸转化", "亮氨酸代谢", "组氨酸代谢", "赖氨酸代谢", 
    "甲硫氨酸代谢", "脂肪酸β氧化", "超长链脂肪酸β氧化", "酰基甘油分解", "鞘氨醇代谢")

fam_en <- c("Sugar carbon", "Aromatic\ncarbon", "N-containing\ncarbon", "Lipid carbon")

fam_cn <- c("糖类碳加工", "芳香族碳加工", "含氮有机碳加工", "脂类碳加工")

pal <- colorRampPalette(c("#F3A332", "#F7F7F7", "#018A67"))(256)

map_col <- function(x) pal[pmax(1, pmin(256, round((x + 2.5)/5 * 255) + 1))]

draw_profile <- function(lang = "en", font = "Helvetica") {
    cn <- lang == "cn"
    ll <- if (cn) 
        lab_cn
    else lab_en
    ff <- if (cn) 
        fam_cn
    else fam_en
    grid.newpage()
    pushViewport(viewport(gp = gpar(fontfamily = font, col = "black")))
    tx <- function(label, x, y, size = 10, just = "centre", rot = 0, bold = FALSE, col = "black") grid.text(label, 
        x, y, just = just, rot = rot, gp = gpar(fontfamily = font, fontsize = size, fontface = if (bold) 
            "bold"
        else "plain", col = col))
    re <- function(x, y, w, h, fill, col = NA, lwd = 0.5) grid.rect(x, y, w, h, gp = gpar(fill = fill, col = col, 
        lwd = lwd))
    ln <- function(x0, y0, x1, y1, col = "#555555", lwd = 0.5, lty = "solid") grid.segments(x0, y0, x1, y1, gp = gpar(col = col, 
        lwd = lwd, lty = lty))
    left <- 0.315
    hw <- 0.49
    rx <- 0.853
    rw <- 0.117
    ns <- sum(sm$season == "Spring")
    gap <- 4L
    slot <- hw/(nrow(sm) + gap)
    xx <- left + (seq_len(nrow(sm)) - 0.5 + ifelse(sm$season == "Autumn", gap, 0)) * slot
    ranges <- list(c(left, left + ns * slot), c(left + (ns + gap) * slot, left + hw))
    top <- 0.805
    bottom <- 0.235
    dy <- (top - bottom)/(16 + 3 * 0.45)
    yy <- top - ((seq_len(16) - 1) + floor((seq_len(16) - 1)/4) * 0.45 + 0.5) * dy
    ytop <- yy[1] + dy * 0.49
    ybottom <- yy[16] - dy * 0.49
    tx("(a)", 0.025, 0.966, 15, just = "left", bold = TRUE)
    tx(if (cn) 
        "候选碳加工功能基因谱"
    else "Selected carbon-processing gene profiles", left, 0.966, 11.5, just = "left", bold = TRUE)
    for (j in 1:2) {
        sea <- c("Spring", "Autumn")[j]
        rr <- ranges[[j]]
        n <- sum(sm$season == sea)
        re(mean(rr), 0.919, diff(rr), 0.031, SEASON_COL[sea], "#444444", 0.35)
        tx(if (cn) 
            paste0(if (j == 1) 
                "春季"
            else "秋季", "（n = ", n, "）")
        else paste0(sea, " (n = ", n, ")"), mean(rr), 0.919, 10)
    }
    lnnet <- log1p(sm$Network)
    gn <- (lnnet - min(lnnet))/diff(range(lnnet))
    grey <- colorRampPalette(c("#F3F3F3", "#656565"))(256)
    gc <- grey[pmax(1, pmin(256, round(gn * 255) + 1))]
    grid.rect(x = xx, y = 0.87, width = slot * 0.99, height = 0.014, gp = gpar(fill = gc, col = NA))
    tx(if (cn) 
        "河网规模"
    else "River size", left - 0.014, 0.87, 9.5, just = "right")
    tx(if (cn) 
        "小 → 大"
    else "Smaller to larger", left + hw, 0.849, 8, just = "right", col = "#555555")
    tx(if (cn) 
        "季节平均信号\n（行内Z分数）"
    else "Seasonal mean\n(row z-score)", rx + rw/2, 0.895, 9.5, bold = TRUE)
    for (g in 1:4) {
        ii <- ((g - 1) * 4 + 1):(g * 4)
        y1 <- yy[ii[1]] + dy * 0.49
        y0 <- yy[ii[4]] - dy * 0.49
        re(0.049, (y1 + y0)/2, 0.028, y1 - y0, "#EFEFEF", "#5F5F5F", 0.5)
        tx(ff[g], 0.049, (y1 + y0)/2, 9.5, rot = 90)
        for (j in 1:2) {
            rr <- ranges[[j]]
            re(mean(rr), (y1 + y0)/2, diff(rr), y1 - y0, "white", "#555555", 0.5)
        }
    }
    for (i in 1:16) {
        tx(ll[i], left - 0.014, yy[i], 10, just = "right")
        grid.rect(x = xx, y = rep(yy[i], nrow(sm)), width = slot * 0.97, height = dy * 0.94, gp = gpar(fill = map_col(zd[i, 
            ]), col = NA))
    }
    lim <- 1.25
    xmean <- function(v) rx + (v + lim)/(2 * lim) * rw
    ln(xmean(0), ybottom - 0.005, xmean(0), ytop + 0.005, col = "#AAAAAA", lwd = 0.6, lty = "dashed")
    for (i in 1:16) {
        v <- seasonal[i, ]
        ln(xmean(v[1]), yy[i], xmean(v[2]), yy[i], col = "#7B7B7B", lwd = 0.7)
        grid.points(x = xmean(v), y = rep(yy[i], 2), pch = 21, size = unit(1.65, "mm"), gp = gpar(fill = unname(SEASON_COL[c("Spring", 
            "Autumn")]), col = "#333333", lwd = 0.4))
    }
    ay <- ybottom - 0.017
    ln(rx, ay, rx + rw, ay)
    for (t in c(-1, 0, 1)) {
        xc <- xmean(t)
        ln(xc, ay, xc, ay - 0.006)
        tx(format(t), xc, ay - 0.02, 8.5)
    }
    grid.points(x = c(rx + 0.008, rx + 0.071), y = c(0.846, 0.846), pch = 21, size = unit(1.6, "mm"), gp = gpar(fill = unname(SEASON_COL), 
        col = "#333333", lwd = 0.4))
    tx(if (cn) 
        "春"
    else "Spring", rx + 0.017, 0.846, 8, just = "left")
    tx(if (cn) 
        "秋"
    else "Autumn", rx + 0.08, 0.846, 8, just = "left")
    tx(if (cn) 
        "每列一个水样；各季节内按河网规模由小到大排列"
    else "One water sample per column; ordered by river-network size within each season", left + hw/2, 0.183, 8.6, 
        col = "#444444")
    lx <- left + 0.07
    lw <- 0.285
    ly <- 0.106
    for (j in 1:256) re(lx + (j - 0.5)/256 * lw, ly, lw/256 + 1e-04, 0.017, pal[j])
    for (t in c(-2.5, 0, 2.5)) {
        xc <- lx + (t + 2.5)/5 * lw
        ln(xc, ly - 0.01, xc, ly - 0.016)
        tx(as.character(t), xc, ly - 0.031, 8.7)
    }
    tx(if (cn) 
        "相对于该功能自身平均水平的偏离"
    else "Deviation from each function's mean (row z-score)", lx + lw/2, ly + 0.034, 9.5)
    tx(if (cn) 
        "偏低"
    else "Lower", lx - 0.012, ly, 9, just = "right")
    tx(if (cn) 
        "偏高"
    else "Higher", lx + lw + 0.012, ly, 9, just = "left")
    popViewport()
}

walk <- function(e, panel) {
    if (!is.call(e)) 
        return(e)
    h <- if (is.symbol(e[[1]])) 
        as.character(e[[1]])
    else ""
    if (h == "grid.newpage") 
        return(quote(invisible(NULL)))
    if (h == "gpar" && "fontsize" %in% names(e) && identical(e[["fontsize"]], as.name("size"))) 
        e[["fontsize"]] <- quote(size * font_scale)
    if (h == "<-" && is.symbol(e[[2]])) {
        n <- as.character(e[[2]])
        if (panel == "a") {
            if (n == "left") 
                e[[3]] <- 0.325
            if (n == "hw") 
                e[[3]] <- 0.64
            if (n == "rx") 
                e[[3]] <- 0.847
            if (n == "rw") 
                e[[3]] <- 0.125
            if (n == "ly") 
                e[[3]] <- 0.08
            if (n == "lx") 
                e[[3]] <- quote(left + 0.16)
            if (n == "lw") 
                e[[3]] <- 0.32
        }
        else if (n == "xgr") 
            e[[3]] <- 0.584
    }
    if (h == "tx" && length(e) >= 5L) {
        label <- paste(deparse(e[[2]]), collapse = " ")
        if (panel == "a") {
            if (grepl("Seasonal mean", label, fixed = TRUE) || grepl("\\brx\\b", paste(deparse(e[[3]]), collapse = " "))) 
                return(quote(invisible(NULL)))
            if (identical(e[[2]], "(a)")) {
                e[[3]] <- 0.012/0.92
                e[[5]] <- 11/0.72
            }
            if (grepl("Selected carbon-processing gene profiles", label, fixed = TRUE)) {
                e[[2]] <- quote(if (cn) "碳加工功能基因谱" else "Carbon-processing gene profiles")
                e[[3]] <- 0.06
                e[[5]] <- 9/0.72
            }
            if (identical(e[[2]], quote(ff[g]))) {
                e[[3]] <- 0.298
                e[[5]] <- 8.6
            }
            if (identical(e[[2]], quote(ll[i]))) 
                e[[3]] <- 0.276
        }
        else {
            if (identical(e[[2]], "(b)")) 
                e[[5]] <- 11/0.8
            if (grepl("Biological attributes, carbon-processing genes and DOM chemical diversity", label, fixed = TRUE)) {
                e[[2]] <- quote(if (cn) "生物特征、功能基因与DOM的关联" else "Biological, functional-gene and DOM associations")
                e[[3]] <- 0.0552
                e[[5]] <- 9/0.8
            }
            if (grepl("Carbon-processing gene signals", label, fixed = TRUE)) 
                e[[3]] <- 0.4825
            if (grepl("32 biological--gene links", label, fixed = TRUE)) 
                return(quote(invisible(NULL)))
        }
    }
    if (panel == "a") {
        txt <- paste(deparse(e), collapse = " ")
        if (h == "for" && (grepl("seasonal\\[i", txt) || grepl("xmean", txt, fixed = TRUE))) 
            return(quote(invisible(NULL)))
        if (h == "ln" && (grepl("xmean", txt, fixed = TRUE) || (length(e) >= 3L && identical(e[[2]], as.name("rx")) && 
            identical(e[[3]], as.name("ay"))))) 
            return(quote(invisible(NULL)))
        if (h == "grid.points" && grepl("\\brx\\b", txt)) 
            return(quote(invisible(NULL)))
    }
    if (panel == "a" && h == "re" && is.numeric(e[[2]]) && identical(e[[2]], 0.049)) {
        e[[2]] <- 0.298
        e[[4]] <- 0.019
        e[[6]] <- quote(unname(family_col[g]))
    }
    if (panel == "b" && h == "grid.rect" && is.numeric(e[[2]]) && identical(e[[2]], 0.4775)) {
        e[[2]] <- 0.4825
        e[[4]] <- 0.185
    }
    if (panel == "b" && h == "ln" && is.numeric(e[[2]]) && identical(e[[2]], 0.565)) 
        e[[2]] <- 0.575
    if (length(e) > 1L) 
        for (i in 2:length(e)) e[[i]] <- walk(e[[i]], panel)
    e
}
