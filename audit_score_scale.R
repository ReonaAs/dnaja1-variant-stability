# Usage: Rscript audit_score_scale.R raw_assay.csv processed_assay.csv eligible_positions.csv score_audit.csv
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L) stop("Provide raw scores, processed scores, eligible positions and an output CSV.")
raw <- read.csv(args[1])
processed <- read.csv(args[2])
pairs <- read.csv(args[3])
pairs <- pairs[which(pairs$complete), ]

by_sequence <- split(seq_len(nrow(raw)), raw$aa_seq)
matched <- by_sequence[match(processed$mutated_sequence, names(by_sequence))]
stopifnot(nrow(raw) == 2383L, nrow(processed) == 2264L, all(lengths(matched) > 0),
          all(is.finite(processed$DMS_score)), !anyDuplicated(processed$mutant))
median_score <- function(field) {
    values <- suppressWarnings(as.numeric(raw[[field]]))
    vapply(matched, function(indices) median(values[indices], na.rm = TRUE), numeric(1))
}
raw_relative <- median_score("ddG_ML_float")
raw_absolute <- median_score("dG_ML_float")
score_error <- max(abs(processed$DMS_score - raw_relative))
offsets <- raw_absolute - raw_relative
offset_spread <- diff(range(offsets))
stopifnot(all(is.finite(offsets)), score_error < 1e-12, offset_spread < 1e-12)

a <- match(paste0(pairs$native, pairs$position, "A"), processed$mutant)
g <- match(paste0(pairs$native, pairs$position, "G"), processed$mutant)
stopifnot(nrow(pairs) == 55L, !anyDuplicated(pairs$position),
          !anyNA(c(a, g)), all(is.finite(pairs$A_minus_G)))
absolute_difference <- raw_absolute[a] - raw_absolute[g]
pair_error <- max(abs(pairs$A_minus_G - absolute_difference))
stopifnot(pair_error < 1e-12)

report <- data.frame(raw_records = nrow(raw), processed_records = nrow(processed),
                     processed_with_multiple_raw_records = sum(lengths(matched) > 1L),
                     max_score_median_error = score_error,
                     inferred_WT_offset_kcal_mol = median(offsets),
                     WT_offset_spread_kcal_mol = offset_spread,
                     complete_pairs = nrow(pairs),
                     max_pair_difference_error_kcal_mol = pair_error,
                     mean_A_minus_G_kcal_mol = mean(absolute_difference))
write.csv(report, args[4], row.names = FALSE)
print(report, row.names = FALSE)
