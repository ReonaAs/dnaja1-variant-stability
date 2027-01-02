# Usage: Rscript explore_contacts.R structure_by_position.csv output_directory
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Provide the structural site table and an output directory.")
if (!requireNamespace("boot", quietly = TRUE)) stop("Install the R package boot.")

sites <- read.csv(args[1])
sites <- sites[order(sites$position), ]
stopifnot(nrow(sites) == 55L, !anyDuplicated(sites$position),
          all(sites$position %in% seq_len(65)),
          all(is.finite(sites$A_minus_G)), all(is.finite(sites$contacts8)))
x <- sites$contacts8
y <- sites$A_minus_G
fit <- lm(y ~ x)
design <- model.matrix(fit)
inverse <- solve(crossprod(design))
adjusted_residuals <- residuals(fit) / (1 - hatvalues(fit))
hc3 <- inverse %*% crossprod(design, design * adjusted_residuals^2) %*% inverse
slope <- unname(coef(fit)[2])
hc3_limits <- slope + c(-1, 1) * qt(0.975, df.residual(fit)) * sqrt(hc3[2, 2])
interval <- function(method, limits, block_length = NA_integer_, replicates = NA_integer_) {
    data.frame(method, n = nrow(sites), slope_kcal_mol_per_contact = slope,
               lower = limits[1], upper = limits[2], r_squared = summary(fit)$r.squared,
               block_length, replicates)
}
report <- interval("HC3", hc3_limits)

# Resample sufficient statistics jointly along the full residue grid. An
# unobserved position contributes neither a pair nor any term to the slope.
series <- matrix(0, nrow = 65, ncol = 5)
series[sites$position, ] <- cbind(1, x, y, x^2, x * y)
block_slope <- function(z) {
    s <- colSums(z)
    denominator <- s[4] - s[2]^2 / s[1]
    (s[5] - s[2] * s[3] / s[1]) / denominator
}
stopifnot(abs(block_slope(series) - slope) < 1e-12)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
replicates <- 20000L
for (block_length in c(3L, 5L)) {
    set.seed(20261211L + block_length)
    resampled <- boot::tsboot(series, block_slope, R = replicates,
                             l = block_length, sim = "fixed", endcorr = TRUE)
    stopifnot(all(is.finite(resampled$t)))
    limits <- quantile(resampled$t, c(0.025, 0.975), names = FALSE)
    report <- rbind(report, interval("Sequence block bootstrap", limits, block_length, replicates))
}
dir.create(args[2], recursive = TRUE, showWarnings = FALSE)
write.csv(report, file.path(args[2], "exploratory_contact_slope.csv"), row.names = FALSE)

leave_one_out <- vapply(seq_along(y), function(i) {
    unname(coef(lm(y[-i] ~ x[-i]))[2])
}, numeric(1))
stopifnot(all(is.finite(leave_one_out)))
diagnostics <- data.frame(position = sites$position, fitted = fitted(fit),
                          residual = residuals(fit), leverage = hatvalues(fit),
                          cooks_distance = cooks.distance(fit),
                          leave_one_out_slope = leave_one_out)
write.csv(diagnostics, file.path(args[2], "contact_influence.csv"), row.names = FALSE)
print(report, row.names = FALSE)
