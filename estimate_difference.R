# Usage: Rscript estimate_difference.R eligible_positions.csv output_directory
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Provide the eligible-position CSV and an output directory.")
if (!requireNamespace("boot", quietly = TRUE)) stop("Install the R package boot.")

pairs <- read.csv(args[1])
pairs <- pairs[order(pairs$position), ]
stopifnot(is.numeric(pairs$position), all(pairs$position %in% seq_len(65)),
          nrow(pairs) == 56L, !anyDuplicated(pairs$position), !anyNA(pairs$complete),
          identical(pairs$complete, complete.cases(pairs$score_A, pairs$score_G)))
complete <- pairs[pairs$complete, ]
differences <- complete$score_A - complete$score_G
stopifnot(length(differences) == 55L, all(is.finite(differences)),
          max(abs(differences - complete$A_minus_G)) < 1e-12)

paired <- t.test(differences)
estimate <- mean(differences)
interval <- function(method, limits, block_length = NA_integer_, replicates = NA_integer_) {
    data.frame(method, estimate, lower = limits[1], upper = limits[2],
               block_length, replicates)
}
results <- interval("Paired t", paired$conf.int)

# Keep native A/G and incomplete sites in their sequence positions. A zero
# contribution with mask 0 is bookkeeping and does not enter the denominator.
series <- matrix(0, nrow = 65, ncol = 2)
series[complete$position, ] <- cbind(differences, 1)
observed_mean <- function(x) sum(x[, 1]) / sum(x[, 2])
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
replicates <- 50000L
for (block_length in c(3L, 5L)) {
    set.seed(20261210L + block_length)
    fit <- boot::tsboot(series, observed_mean, R = replicates, l = block_length,
                       sim = "fixed", endcorr = TRUE)
    stopifnot(all(is.finite(fit$t)))
    limits <- quantile(fit$t, probs = c(0.025, 0.975), names = FALSE)
    results <- rbind(results, interval("Sequence block bootstrap", limits, block_length, replicates))
}

dir.create(args[2], recursive = TRUE, showWarnings = FALSE)
write.csv(results, file.path(args[2], "intervals.csv"), row.names = FALSE)
print(results, row.names = FALSE)
