# Usage: Rscript pair_positions.R assay.csv DMS_substitutions.csv output_directory
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) stop("Provide the assay CSV, the reference CSV and an output directory.")
id <- "DNJA1_HUMAN_Tsuboyama_2023_2LO1"
assay <- read.csv(args[1], stringsAsFactors = FALSE)
refs <- read.csv(args[2], stringsAsFactors = FALSE)
ref <- refs[refs$DMS_id == id, ]
stopifnot(nrow(ref) == 1L, ref$raw_DMS_directionality == 1)
native <- strsplit(ref$target_seq, "", fixed = TRUE)[[1]]
eligible <- which(!native %in% c("A", "G"))

single <- assay[grepl("^[A-Z][0-9]+[A-Z]$", assay$mutant) & is.finite(assay$DMS_score), ]
stopifnot(!anyDuplicated(single$mutant))
positions <- as.integer(sub("^[A-Z]([0-9]+)[A-Z]$", "\\1", single$mutant))
for (i in seq_len(nrow(single))) {
    pos <- positions[i]
    label <- single$mutant[i]
    to <- substr(label, nchar(label), nchar(label))
    stopifnot(pos >= 1, pos <= length(native), substr(label, 1, 1) == native[pos], to != native[pos])
    expected <- native
    expected[pos] <- to
    stopifnot(paste0(expected, collapse = "") == single$mutated_sequence[i])
}

score_at <- function(to) {
    labels <- paste0(native[eligible], eligible, to)
    single$DMS_score[match(labels, single$mutant)]
}
pairs <- data.frame(position = eligible, native = native[eligible],
                    score_A = score_at("A"), score_G = score_at("G"))
pairs$complete <- complete.cases(pairs$score_A, pairs$score_G)
pairs$A_minus_G <- pairs$score_A - pairs$score_G
dir.create(args[3], recursive = TRUE, showWarnings = FALSE)
write.csv(pairs, file.path(args[3], "eligible_positions.csv"), row.names = FALSE)
summary <- data.frame(fragment_positions = length(native), eligible_positions = nrow(pairs),
                      complete_pairs = sum(pairs$complete),
                      mean_A_minus_G = mean(pairs$A_minus_G[pairs$complete]))
write.csv(summary, file.path(args[3], "summary.csv"), row.names = FALSE)
print(summary, row.names = FALSE)
