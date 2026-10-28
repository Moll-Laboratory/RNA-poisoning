# =============================================================================
# Script 09: Assemble the A4 figures into one Word document, one figure per page.
# =============================================================================
#   final-figures/<name>_A4.png  ->  final-figures/All_figures_A4.docx
#
# Built as raw OOXML rather than through officer/pandoc (neither is installed, and
# both would need a reference .docx to control the page setup anyway). A .docx is
# just a zip of XML parts, so writing them directly is what gives us an exact A4
# page with 0.5 cm margins - which is the whole point: Word scales an inserted
# image down to the text width, so wide margins are what made the figures small.
#
# Order is the manuscript convention: main figures first, then supplementary in
# number order. Change FIGURES below to reorder.
# =============================================================================

suppressPackageStartupMessages({
  library(zip)
  library(png)
})

BASE_DIR <- "E:/solo-project-rna-contamination"
FIG_DIR  <- file.path(BASE_DIR, "final-figures")
OUT      <- file.path(FIG_DIR, "All_figures_A4.docx")

FIGURES <- c("Fig1", "Fig2",
             paste0("SuppFig", 1:9))   # SuppFig5 = T/B/NK GSEA (code/20_suppfig5_gsea.R)

# --- Page geometry -----------------------------------------------------------
# Word measures the page in twips (1/1440 in) and images in EMU (1/914400 in,
# = 360000 per cm). A4 is 11906 x 16838 twips.
TWIP_A4_W <- 11906
TWIP_A4_H <- 16838
MARGIN_CM <- 0.5                     # printable on essentially any desktop printer
MARGIN_TW <- round(MARGIN_CM / 2.54 * 1440)
IMG_W_CM  <- 19.8                    # text width is 20 cm; 19.8 leaves a little slack
IMG_W_EMU <- IMG_W_CM * 360000
# Usable text height, as a ceiling on the scaled image.
MAX_H_EMU <- (TWIP_A4_H - 2 * MARGIN_TW) / 1440 * 914400


# --- XML parts ---------------------------------------------------------------

content_types <- paste0(
  '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n',
  '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">',
  '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>',
  '<Default Extension="xml" ContentType="application/xml"/>',
  '<Default Extension="png" ContentType="image/png"/>',
  '<Override PartName="/word/document.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.document.main+xml"/>',
  '</Types>')

root_rels <- paste0(
  '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n',
  '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">',
  '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="word/document.xml"/>',
  '</Relationships>')

# One inline image in its own paragraph. `first` suppresses the page break, so
# every figure after the first starts a fresh page without an empty paragraph
# (which would add a line of height and could push a tall figure over the page).
image_paragraph <- function(id, rid, cx, cy, name, first) {
  paste0(
    '<w:p><w:pPr>',
    if (first) '' else '<w:pageBreakBefore/>',
    '<w:spacing w:before="0" w:after="0" w:line="240" w:lineRule="auto"/>',
    '<w:jc w:val="center"/></w:pPr>',
    '<w:r><w:drawing>',
    '<wp:inline distT="0" distB="0" distL="0" distR="0">',
    '<wp:extent cx="', cx, '" cy="', cy, '"/>',
    '<wp:effectExtent l="0" t="0" r="0" b="0"/>',
    '<wp:docPr id="', id, '" name="', name, '" descr="', name, '"/>',
    '<wp:cNvGraphicFramePr><a:graphicFrameLocks noChangeAspect="1"/></wp:cNvGraphicFramePr>',
    '<a:graphic><a:graphicData uri="http://schemas.openxmlformats.org/drawingml/2006/picture">',
    '<pic:pic>',
    '<pic:nvPicPr><pic:cNvPr id="', id, '" name="', name, '"/><pic:cNvPicPr/></pic:nvPicPr>',
    '<pic:blipFill><a:blip r:embed="', rid, '"/><a:stretch><a:fillRect/></a:stretch></pic:blipFill>',
    '<pic:spPr><a:xfrm><a:off x="0" y="0"/><a:ext cx="', cx, '" cy="', cy, '"/></a:xfrm>',
    '<a:prstGeom prst="rect"><a:avLst/></a:prstGeom></pic:spPr>',
    '</pic:pic></a:graphicData></a:graphic>',
    '</wp:inline></w:drawing></w:r></w:p>')
}


# --- Stage the parts ---------------------------------------------------------

stage <- file.path(tempdir(), "docx_stage")
unlink(stage, recursive = TRUE)
dir.create(file.path(stage, "word", "media"), recursive = TRUE)
dir.create(file.path(stage, "word", "_rels"), recursive = TRUE)
dir.create(file.path(stage, "_rels"), recursive = TRUE)

paras <- character(0)
rels  <- character(0)

for (i in seq_along(FIGURES)) {
  name <- FIGURES[i]
  src  <- file.path(FIG_DIR, paste0(name, "_A4.png"))
  if (!file.exists(src)) stop("missing figure: ", src)

  # Scale to the text width, then clamp to the usable height so nothing spills
  # onto a second page. Aspect ratio is read from the PNG itself.
  dims <- dim(readPNG(src))          # rows (height), cols (width), channels
  cx   <- IMG_W_EMU
  cy   <- cx * dims[1] / dims[2]
  if (cy > MAX_H_EMU) { cx <- cx * MAX_H_EMU / cy; cy <- MAX_H_EMU }

  media <- paste0("image", i, ".png")
  file.copy(src, file.path(stage, "word", "media", media))

  rid   <- paste0("rId", 100 + i)
  rels  <- c(rels, paste0('<Relationship Id="', rid,
                          '" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/image"',
                          ' Target="media/', media, '"/>'))
  paras <- c(paras, image_paragraph(i, rid, round(cx), round(cy),
                                    sub("^SuppFig", "Supplementary Figure ", sub("^Fig", "Figure ", name)),
                                    first = (i == 1)))

  message(sprintf("  %-9s %5d x %4d px -> %.1f x %.1f cm", name, dims[2], dims[1],
                  cx / 360000, cy / 360000))
}

document <- paste0(
  '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n',
  '<w:document ',
  'xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main" ',
  'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships" ',
  'xmlns:wp="http://schemas.openxmlformats.org/drawingml/2006/wordprocessingDrawing" ',
  'xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main" ',
  'xmlns:pic="http://schemas.openxmlformats.org/drawingml/2006/picture">',
  '<w:body>',
  paste(paras, collapse = ""),
  '<w:sectPr>',
  '<w:pgSz w:w="', TWIP_A4_W, '" w:h="', TWIP_A4_H, '"/>',
  '<w:pgMar w:top="', MARGIN_TW, '" w:right="', MARGIN_TW, '" w:bottom="', MARGIN_TW,
  '" w:left="', MARGIN_TW, '" w:header="0" w:footer="0" w:gutter="0"/>',
  '</w:sectPr>',
  '</w:body></w:document>')

doc_rels <- paste0(
  '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n',
  '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">',
  paste(rels, collapse = ""), '</Relationships>')

writeLines(content_types, file.path(stage, "[Content_Types].xml"), useBytes = TRUE)
writeLines(root_rels,     file.path(stage, "_rels", ".rels"),      useBytes = TRUE)
writeLines(document,      file.path(stage, "word", "document.xml"), useBytes = TRUE)
writeLines(doc_rels,      file.path(stage, "word", "_rels", "document.xml.rels"), useBytes = TRUE)


# --- Zip it up ---------------------------------------------------------------
# [Content_Types].xml must be a member of the archive; Word does not care about
# its position, but it does have to be there.

if (file.exists(OUT)) unlink(OUT)
zip::zip(OUT,
         files = c("[Content_Types].xml", "_rels", "word"),
         root = stage, include_directories = FALSE)

message("\nWrote ", OUT, " (", round(file.size(OUT) / 1e6, 2), " MB, ",
        length(FIGURES), " pages)")
