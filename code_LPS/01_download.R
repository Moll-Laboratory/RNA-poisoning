# =============================================================================
# Script 01 (LPS): Download the 9 CD45-sorted matrices of the LPS arm of GSE280003.
# =============================================================================
# Same series and same sorting gate as the bleomycin analysis, different injury:
# LPS gives acute lung inflammation that RESOLVES without fibrosis. The controls
# are the very same homeostasis libraries used by the bleomycin arm, so they are
# copied from data/raw_counts/ rather than downloaded twice.
# GEO ships filtered matrices only, so DecontX (no empty droplets needed) is the
# correction method here as well.
# =============================================================================

BASE_DIR <- "E:/solo-project-rna-contamination"
DATA_DIR <- file.path(BASE_DIR, "data_LPS", "raw_counts")
BLEO_DIR <- file.path(BASE_DIR, "data", "raw_counts")
FTP_BASE <- "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8585nnn"

options(timeout = 3600)   # the default 60 s kills the 40-56 MB matrices

samples <- data.frame(
  gsm       = c("GSM8585421", "GSM8585422", "GSM8585423",
                "GSM8585434", "GSM8585435", "GSM8585436",
                "GSM8585448", "GSM8585449", "GSM8585450",
                "GSM8585459", "GSM8585460"),
  prefix    = c("GSM8585421_Homeostasis_D00_CD45_rep1",
                "GSM8585422_Homeostasis_D00_CD45_rep2",
                "GSM8585423_Homeostasis_D00_CD45_rep3",
                "GSM8585434_LPS_D03_CD45_rep1",
                "GSM8585435_LPS_D03_CD45_rep2",
                "GSM8585436_LPS_D03_CD45_rep3",
                "GSM8585448_LPS_D06_CD45_rep1",
                "GSM8585449_LPS_D06_CD45_rep2",
                "GSM8585450_LPS_D06_CD45_rep3",
                "GSM8585459_LPS_D15_CD45_rep1",
                "GSM8585460_LPS_D15_CD45_rep2"),
  condition = c(rep(c("Control", "Day3_LPS", "Day6_LPS"), each = 3), rep("Day15_LPS", 2)),
  timepoint = c(rep(c("D00", "D03", "D06"), each = 3), rep("D15", 2)),
  replicate = c(rep(1:3, times = 3), 1:2),
  stringsAsFactors = FALSE
)

dir.create(DATA_DIR, recursive = TRUE, showWarnings = FALSE)

for (i in seq_len(nrow(samples))) {
  gsm        <- samples$gsm[i]
  sample_dir <- file.path(DATA_DIR, gsm)
  dir.create(sample_dir, recursive = TRUE, showWarnings = FALSE)
  message(sprintf("[%d/%d] %s (%s rep%d)",
                  i, nrow(samples), gsm, samples$timepoint[i], samples$replicate[i]))

  for (ftype in c("barcodes.tsv.gz", "features.tsv.gz", "matrix.mtx.gz")) {
    local_file <- file.path(sample_dir, ftype)
    if (file.exists(local_file)) { message("  [skip] ", ftype); next }

    # The three homeostasis controls are already on disk from the bleomycin run.
    from_bleo <- file.path(BLEO_DIR, gsm, ftype)
    if (file.exists(from_bleo)) {
      file.copy(from_bleo, local_file)
      message("  [copy] ", ftype, " (from bleomycin raw_counts)")
      next
    }

    url <- paste0(FTP_BASE, "/", gsm, "/suppl/", samples$prefix[i], "_", ftype)
    tryCatch({
      download.file(url, local_file, mode = "wb", quiet = TRUE)
      message("  [ok]   ", ftype)
    }, error = function(e) message("  [FAIL] ", ftype, ": ", conditionMessage(e)))
  }
}

saveRDS(samples, file.path(DATA_DIR, "sample_metadata.rds"))
message("\nDone. Metadata: ", file.path(DATA_DIR, "sample_metadata.rds"))
