# =============================================================================
# Script 01: Download the 9 filtered count matrices of GSE280003 from GEO.
# =============================================================================
# GEO ships FILTERED matrices only for this series (no raw droplet matrix),
# which is why DecontX is the primary correction method - it needs no empties.
# Files are renamed to the standard 10x triplet so Read10X() can read them.
# =============================================================================

BASE_DIR <- "E:/solo-project-rna-contamination"
DATA_DIR <- file.path(BASE_DIR, "data", "raw_counts")
FTP_BASE <- "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8585nnn"

samples <- data.frame(
  gsm       = c("GSM8585421", "GSM8585422", "GSM8585423",
                "GSM8585479", "GSM8585480", "GSM8585481",
                "GSM8585490", "GSM8585491", "GSM8585492"),
  prefix    = c("GSM8585421_Homeostasis_D00_CD45_rep1",
                "GSM8585422_Homeostasis_D00_CD45_rep2",
                "GSM8585423_Homeostasis_D00_CD45_rep3",
                "GSM8585479_bleo_D07_CD45_rep1",
                "GSM8585480_bleo_D07_CD45_rep2",
                "GSM8585481_bleo_D07_CD45_rep3",
                "GSM8585490_bleo_D14_CD45_rep1",
                "GSM8585491_bleo_D14_CD45_rep2",
                "GSM8585492_bleo_D14_CD45_rep3"),
  condition = rep(c("Control", "Day7_BLM", "Day14_BLM"), each = 3),
  timepoint = rep(c("D00", "D07", "D14"), each = 3),
  replicate = rep(1:3, times = 3),
  stringsAsFactors = FALSE
)

dir.create(DATA_DIR, recursive = TRUE, showWarnings = FALSE)

# One sample = three files, renamed to the canonical 10x names.
for (i in seq_len(nrow(samples))) {
  gsm        <- samples$gsm[i]
  sample_dir <- file.path(DATA_DIR, gsm)
  dir.create(sample_dir, recursive = TRUE, showWarnings = FALSE)
  message(sprintf("[%d/%d] %s (%s rep%d)",
                  i, nrow(samples), gsm, samples$timepoint[i], samples$replicate[i]))

  for (ftype in c("barcodes.tsv.gz", "features.tsv.gz", "matrix.mtx.gz")) {
    local_file <- file.path(sample_dir, ftype)
    if (file.exists(local_file)) { message("  [skip] ", ftype); next }

    url <- paste0(FTP_BASE, "/", gsm, "/suppl/", samples$prefix[i], "_", ftype)
    tryCatch({
      download.file(url, local_file, mode = "wb", quiet = TRUE)
      message("  [ok]   ", ftype)
    }, error = function(e) message("  [FAIL] ", ftype, ": ", conditionMessage(e)))
  }
}

# 02_pipeline.R reads this table to know each sample's condition and timepoint.
saveRDS(samples, file.path(DATA_DIR, "sample_metadata.rds"))
message("\nDone. Metadata: ", file.path(DATA_DIR, "sample_metadata.rds"))
