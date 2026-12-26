# Usage: Rscript plot_results.R results
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Provide the directory containing the generated CSV tables.")
pairs <- read.csv(file.path(args[1], "eligible_positions.csv"))
summary <- read.csv(file.path(args[1], "summary.csv"))
intervals <- read.csv(file.path(args[1], "intervals.csv"))
observed <- pairs[pairs$complete, ]
excluded <- setdiff(seq_len(summary$fragment_positions), pairs$position)
estimate <- mean(observed$A_minus_G)
stopifnot(nrow(observed) == summary$complete_pairs,
          abs(estimate - summary$mean_A_minus_G) < 1e-12,
          nrow(intervals) == 3L, all(abs(intervals$estimate - estimate) < 1e-12))

ink <- "#24343E"
teal <- "#137E75"
orange <- "#AE542B"
gray <- "#72828D"
png(file.path(args[1], "paired_stability.png"), width = 1500, height = 870, res = 150,
    type = if (capabilities("cairo")) "cairo" else getOption("bitmapType"))
layout(matrix(1:2, ncol = 1), heights = c(1.45, 1))
par(col.axis = ink, col.lab = ink, col.main = ink, las = 1, bty = "l",
    mar = c(4.1, 5.2, 3.7, 1.3))
plot(observed$position, observed$A_minus_G, type = "n", xlim = c(1, 65),
     ylim = range(c(-1, 2.9, observed$A_minus_G)), xlab = "Position in the assayed fragment",
     ylab = "A minus G (kcal/mol)", main = "Same-position differences across DNAJA1")
abline(h = 0, col = gray, lty = 2)
abline(h = estimate, col = teal, lwd = 1.6)
points(observed$position, observed$A_minus_G, pch = 19,
       col = ifelse(observed$A_minus_G > 0, teal, orange))
rug(excluded, col = gray, ticksize = 0.035)
rug(pairs$position[!pairs$complete], col = orange, ticksize = 0.065, lwd = 2)
legend("topright", c("Mean of 55 pairs", "Native A/G", "Incomplete pair"),
       col = c(teal, gray, orange), lty = 1, lwd = c(1.6, 1, 2), bty = "n", cex = 0.74)

par(mar = c(4.3, 9.6, 2.8, 1.3))
y <- rev(seq_len(nrow(intervals)))
labels <- c("Paired t", paste0("Blocks of ", intervals$block_length[-1], " residues"))
plot(NA, xlim = c(0, max(intervals$upper) + 0.08), ylim = c(0.55, 3.45),
     xlab = "Mean A minus G (kcal/mol)", ylab = "", yaxt = "n",
     main = "Model-conditional 95% intervals")
axis(2, at = y, labels = labels, tick = FALSE, cex.axis = 0.88)
abline(v = 0, col = gray, lty = 2)
segments(intervals$lower, y, intervals$upper, y, col = teal, lwd = 2.2)
points(intervals$estimate, y, pch = 19, col = teal)
dev.off()
