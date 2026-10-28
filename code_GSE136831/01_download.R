# =============================================================================
# Script 01 (GSE136831): Random draw of 3 Control + 3 IPF subjects, download.
# =============================================================================
# GSE136831 (Adams et al., Sci Adv 2020) - human lung, whole-tissue dissociation,
# 312,928 cells from Control / COPD / IPF. COPD is ignored.
#
# The deposit has one combined 2 GB matrix, but also one zUMIs dgecounts.rds per
# 10x library. We use the per-library files because (a) only six subjects are
# needed, so ~1-2 GB instead of 16 GB, and (b) each keeps the top 10,000
# barcodes, i.e. thousands of EMPTY droplets - which lets SoupX and DecontX run
# in their proper mode, unlike the filtered-only mouse data.
#
# Draw rules: random with a fixed seed, only subjects with >= 2,000 atlas cells
# (so B/T/NK lineages clear the 30-cell DEG minimum) and whose every library has
# a file on GEO.
# =============================================================================

SEED      <- 2026
N_PER_ARM <- 3
MIN_CELLS <- 2000
MAX_CELLS <- 50000   # above this, 02_pipeline.R keeps only immune cells

BASE_DIR <- "E:/solo-project-rna-contamination"
DATA_DIR <- file.path(BASE_DIR, "data_GSE136831")
RAW_DIR  <- file.path(DATA_DIR, "raw")
SUPPL    <- "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE136nnn/GSE136831/suppl/"
dir.create(RAW_DIR, recursive = TRUE, showWarnings = FALSE)
options(timeout = 3600)   # R's default 60 s kills the larger (up to 444 MB) files

fetch <- function(url, dest) {
  if (file.exists(dest)) return(invisible(TRUE))
  message("  downloading ", basename(dest))
  download.file(url, dest, mode = "wb", quiet = TRUE)
}

# --- Series-level tables: cell metadata, gene IDs, file list ---------------
fetch(paste0(SUPPL, "GSE136831_AllCells.Samples.CellType.MetadataTable.txt.gz"),
      file.path(DATA_DIR, "metadata.txt.gz"))
fetch(paste0(SUPPL, "GSE136831_AllCells.GeneIDs.txt.gz"),
      file.path(DATA_DIR, "gene_ids.txt.gz"))
fetch(paste0(SUPPL, "filelist.txt"), file.path(DATA_DIR, "filelist.txt"))

meta  <- read.delim(gzfile(file.path(DATA_DIR, "metadata.txt.gz")), stringsAsFactors = FALSE)
files <- read.delim(file.path(DATA_DIR, "filelist.txt"), stringsAsFactors = FALSE)$Name
files <- files[grepl("dgecounts", files)]

# File names are GSMxxxxxxx_<Library_Identity>.dgecounts.rds.gz
file_tab <- data.frame(
  file    = files,
  gsm     = sub("_.*$", "", files),
  library = sub("[.]dgecounts[.]rds[.]gz$", "", sub("^GSM[0-9]+_", "", files)),
  stringsAsFactors = FALSE)


# --- Eligible subjects -----------------------------------------------------
# Match on Library_Identity, never on the subject name: e.g. subject 218C also
# owns libraries named 219C-a/-b, and library 210CO has no file at all.

ci <- meta[meta$Disease_Identity %in% c("Control", "IPF"), ]
subj <- do.call(rbind, lapply(split(ci, ci$Subject_Identity), function(d) data.frame(
  subject    = d$Subject_Identity[1],
  disease    = d$Disease_Identity[1],
  cells      = nrow(d),
  libraries  = paste(sort(unique(d$Library_Identity)), collapse = ","),
  files_ok   = all(unique(d$Library_Identity) %in% file_tab$library),
  stringsAsFactors = FALSE)))

eligible <- subj[subj$cells >= MIN_CELLS & subj$files_ok, ]
message(sprintf("Eligible: %d Control, %d IPF (>= %d cells, all files present)",
                sum(eligible$disease == "Control"), sum(eligible$disease == "IPF"), MIN_CELLS))


# --- Random draw -----------------------------------------------------------
set.seed(SEED)
drawn <- do.call(rbind, lapply(c("Control", "IPF"), function(dz) {
  pool <- eligible[eligible$disease == dz, ]
  pool[sample(nrow(pool), N_PER_ARM), ]
}))
print(drawn[, c("subject", "disease", "cells", "libraries")], row.names = FALSE)

total <- sum(drawn$cells)
immune_only <- total > MAX_CELLS
message(sprintf("\nTotal atlas cells: %s -> %s", format(total, big.mark = ","),
                if (immune_only) "ABOVE 50k, immune-only filter will apply" else "under 50k, all cells kept"))


# --- Download only the drawn libraries -------------------------------------

libs <- file_tab[file_tab$library %in% unlist(strsplit(drawn$libraries, ",")), ]
libs$subject <- ci$Subject_Identity[match(libs$library, ci$Library_Identity)]
libs$disease <- ci$Disease_Identity[match(libs$library, ci$Library_Identity)]
libs$atlas_cells <- as.integer(table(ci$Library_Identity)[libs$library])

for (i in seq_len(nrow(libs))) {
  gsm_dir <- paste0(substr(libs$gsm[i], 1, nchar(libs$gsm[i]) - 3), "nnn")
  url <- sprintf("https://ftp.ncbi.nlm.nih.gov/geo/samples/%s/%s/suppl/%s",
                 gsm_dir, libs$gsm[i], libs$file[i])
  fetch(url, file.path(RAW_DIR, libs$file[i]))
}

# 02_pipeline.R reads these: which libraries, and the authors' calls per cell.
saveRDS(list(seed = SEED, subjects = drawn, libraries = libs, immune_only = immune_only),
        file.path(DATA_DIR, "sample_metadata.rds"))
saveRDS(ci[ci$Library_Identity %in% libs$library, ],
        file.path(DATA_DIR, "cell_metadata.rds"))

message("\nDownloaded ", nrow(libs), " libraries to ", RAW_DIR)
print(libs[, c("library", "subject", "disease", "atlas_cells", "gsm")], row.names = FALSE)
