#!/usr/bin/env Rscript
# Step 17. How similar is the 5-gene signature to GPS and CCP? Each cohort on its own, scores of step 8. Per pair: Spearman rho (two-sided p),
# rho^2, and agreement of the median split (% same group, Cohen's kappa). Figure: bubble heatmap (circle size = |rho|, colour = -log10 p).
# Output: results/tables/signature_correlation.tsv, results/figures/signature_correlation.png.
source("R/00_setup.R")
suppressPackageStartupMessages({ library(ggplot2) })
sc <- fread(file.path(PROC, "scores.tsv"))
PR <- list(c("Signature", "GPS"), c("Signature", "CCP"), c("GPS", "CCP"))
res <- rbindlist(lapply(CO, function(k) { d <- sc[cohort == k]; rbindlist(lapply(PR, function(p) {
    x <- d[[p[1]]]; y <- d[[p[2]]]; ct <- suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE))
    hx <- x > median(x); hy <- y > median(y); po <- mean(hx == hy); pe <- mean(hx) * mean(hy) + mean(!hx) * mean(!hy)
    data.table(cohort = k, a = p[1], b = p[2], n = nrow(d), rho = unname(ct$estimate), p = ct$p.value, rho2 = unname(ct$estimate)^2,
               agree = po, kappa = (po - pe) / (1 - pe)) })) }))
fwrite(res, file.path(TAB, "signature_correlation.tsv"), sep = "\t"); print(res, digits = 3)
res[, pair := factor(paste(LAB[a], "vs", LAB[b]), levels = rev(sapply(PR, function(p) paste(LAB[p[1]], "vs", LAB[p[2]]))))]
res[, coh := factor(sprintf("%s\n(n = %d)", cohort, n), levels = unique(sprintf("%s\n(n = %d)", cohort, n)))]
res[, lp := -log10(pmax(p, 1e-300))]
g <- ggplot(res, aes(coh, pair)) + geom_tile(fill = NA, colour = "grey85") +
    geom_point(aes(size = abs(rho), fill = lp), shape = 21, colour = "grey30") +
    geom_text(aes(label = sprintf("%.2f%s", rho, ifelse(p < 0.05, "", " (n.s.)"))), vjust = -3.1, size = 3.4) +
    scale_size_area(limits = c(0, 1), max_size = 22, breaks = c(0.2, 0.4, 0.6, 0.8, 1), name = "|Spearman rho|") +
    scale_fill_gradient(low = "#deebf7", high = "#08306b", limits = c(0, max(res$lp)), name = expression(-log[10]~p)) +
    labs(x = NULL, y = NULL, title = "Correlation between the 5-gene signature, GPS and CCP",
         subtitle = "Spearman correlation within each cohort; number above each circle = rho; n.s. = p >= 0.05",
         caption = "Scores as in the main results (log2 values, no z-scores). Each cohort analysed on its own.") +
    theme_minimal(base_size = 12) + theme(panel.grid = element_blank(), plot.title.position = "plot", plot.caption.position = "plot",
                                           plot.caption = element_text(hjust = 0, colour = "grey40"), plot.margin = margin(14, 10, 8, 8), legend.box.spacing = unit(18, "pt"))
ggsave(file.path(FIG, "signature_correlation.png"), g, width = 9.5, height = 6.2, dpi = 150, bg = "white")
