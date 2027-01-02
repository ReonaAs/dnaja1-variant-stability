# Usage: Rscript plot_contact_diagnostics.R results
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Provide the directory containing the analysis tables.")
sites <- read.csv(file.path(args[1], "structure_by_position.csv"))
influence <- read.csv(file.path(args[1], "contact_influence.csv"))
slopes <- read.csv(file.path(args[1], "exploratory_contact_slope.csv"))
stopifnot(identical(sites$position, influence$position), nrow(sites) == 55L,
          max(abs(sites$A_minus_G - influence$fitted - influence$residual)) < 1e-12)
full <- unique(slopes$slope_kcal_mol_per_contact)
fit <- lm(A_minus_G ~ contacts8, data = sites)
stopifnot(length(full) == 1L, abs(coef(fit)[2] - full) < 1e-12,
          all(is.finite(influence$leave_one_out_slope)))
highlights <- c(which.min(influence$leave_one_out_slope), which.max(influence$leave_one_out_slope))

ink <- "#24343E"
teal <- "#137E75"
orange <- "#AE542B"
gray <- "#72828D"
png(file.path(args[1], "contact_diagnostics.png"), width = 1600, height = 740, res = 140,
    type = if (capabilities("cairo")) "cairo" else getOption("bitmapType"))
par(mfrow = c(1, 2), mar = c(5.5, 5.2, 4, 1.2), las = 1, bty = "l",
    col.axis = ink, col.lab = ink, col.main = ink)
plot(sites$contacts8, sites$A_minus_G, pch = 19, col = teal,
     xlab = "Median nonlocal C-alpha contacts (within 8 A)",
     ylab = "A minus G (kcal/mol)", main = "Contact count and stability difference")
abline(h = 0, lty = 3, col = gray)
abline(fit, col = ink, lwd = 2)
points(sites$contacts8[highlights], sites$A_minus_G[highlights], pch = 21,
       bg = orange, col = ink, cex = 1.15)
text(sites$contacts8[highlights], sites$A_minus_G[highlights],
     labels = sites$position[highlights], pos = c(4, 4), col = orange)

plot(influence$position, influence$leave_one_out_slope, pch = 19, col = teal,
     xlim = c(1, 65), ylim = c(0.09, 0.14), xlab = "Omitted fragment position",
     ylab = "Refitted slope (kcal/mol per contact)", main = "Sensitivity to omitting one position")
abline(h = full, lty = 2, col = gray)
points(influence$position[highlights], influence$leave_one_out_slope[highlights],
       pch = 21, bg = orange, col = ink, cex = 1.15)
text(influence$position[highlights], influence$leave_one_out_slope[highlights],
     labels = influence$position[highlights], pos = c(4, 4), col = orange)
legend("topright", legend = "All 55 positions", col = gray, lty = 2, bty = "n", cex = 0.8)
invisible(dev.off())
