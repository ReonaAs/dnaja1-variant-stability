# Usage: Rscript map_structure.R 2LO1.pdb eligible_positions.csv output_directory
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) stop("Provide the 2LO1 PDB, eligible positions and an output directory.")
records <- readLines(args[1])
stopifnot(startsWith(records[1], "HEADER"), substr(records[1], 63, 66) == "2LO1")
pairs <- read.csv(args[2])
stopifnot(nrow(pairs) == 56L, !anyDuplicated(pairs$position),
          all(pairs$position %in% seq_len(65)), !anyNA(pairs$complete),
          sum(pairs$complete) == 55L)

# Fragment positions 1–65 correspond to chain A residues 6–70.
residues <- 6:70
model <- cumsum(startsWith(records, "MODEL "))
ca <- startsWith(records, "ATOM  ") & trimws(substr(records, 13, 16)) == "CA" &
    substr(records, 22, 22) == "A" & substr(records, 17, 17) == " " &
    substr(records, 27, 27) == " "
models <- split(records[ca], model[ca])
stopifnot(length(models) == 20L)
amino_acids <- setNames(strsplit("ACDEFGHIKLMNPQRSTVWY", "")[[1]],
                         strsplit("ALA CYS ASP GLU PHE GLY HIS ILE LYS LEU MET ASN PRO GLN ARG SER THR VAL TRP TYR", " ")[[1]])
nonlocal <- abs(outer(residues, residues, "-")) > 2
contacts <- vapply(models, function(lines) {
    ids <- as.integer(substr(lines, 23, 26))
    stopifnot(!anyDuplicated(ids), all(residues %in% ids))
    selected <- lines[match(residues, ids)]
    native <- unname(amino_acids[substr(selected, 18, 20)])
    stopifnot(!anyNA(native), all(native[pairs$position] == pairs$native))
    xyz <- cbind(as.numeric(substr(selected, 31, 38)),
                 as.numeric(substr(selected, 39, 46)),
                 as.numeric(substr(selected, 47, 54)))
    stopifnot(all(is.finite(xyz)))
    rowSums(as.matrix(dist(xyz)) < 8 & nonlocal)
}, numeric(length(residues)))

helix <- records[startsWith(records, "HELIX ") & substr(records, 20, 20) == "A" &
                 substr(records, 32, 32) == "A"]
stopifnot(length(helix) > 0)
annotation <- rep("Not annotated helical", length(residues))
for (line in helix) {
    inside <- residues >= as.integer(substr(line, 22, 25)) &
        residues <= as.integer(substr(line, 34, 37))
    annotation[inside] <- if (as.integer(substr(line, 39, 40)) == 1L) {
        "Alpha-helix annotation"
    } else {
        "Other helix annotation"
    }
}

site <- pairs[pairs$complete, c("position", "native", "A_minus_G")]
stopifnot(all(is.finite(site$A_minus_G)))
site <- site[order(site$position), ]
site$pdb_residue <- residues[site$position]
site$annotation <- annotation[site$position]
site$contacts8 <- apply(contacts, 1, median)[site$position]
groups <- do.call(rbind, lapply(split(site, site$annotation), function(group) {
    data.frame(annotation = group$annotation[1], n = nrow(group),
               mean_A_minus_G = mean(group$A_minus_G),
               positive = sum(group$A_minus_G > 0), negative = sum(group$A_minus_G < 0))
}))
dir.create(args[3], recursive = TRUE, showWarnings = FALSE)
write.csv(site, file.path(args[3], "structure_by_position.csv"), row.names = FALSE)
write.csv(groups, file.path(args[3], "structure_by_annotation.csv"), row.names = FALSE)
