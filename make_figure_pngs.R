# ==============================================================================
# make_figure_pngs.R  -  collect the manuscript figures and make PNG copies
#
# EMF figures render incorrectly outside Word on macOS, so the Word document
# needs PNGs. The repository keeps the PDFs, which stay the figures of record.
#
#   <project root>/*.pdf   figures just written by the figure scripts
#   figures/*.pdf          source assets not made by any script (S11, S21, S23-S25)
#     -> figures/pdf/      the PDFs, for the repository
#     -> figures/png/      PNG copies, for the Word document
#
# For each figure the NEWEST copy wins, wherever it is, so a fresh run of the
# figure scripts is always preferred over an older copy sitting in figures/.
# That removes the manual "copy the new figures into the folder" step: run the
# figure scripts, then source this, and both folders are correct.
#
# PNGs are rendered FROM the PDF rather than re-plotted, so the two always match
# exactly: same fonts, same cairo_pdf output, no chance of drift.
#
# Run from the project folder, after the figure scripts:
#   source("make_figure_pngs.R")
# ==============================================================================

FIG_DIR    <- "figures"
PNG_DIR    <- file.path(FIG_DIR, "png")
PDF_DIR    <- file.path(FIG_DIR, "pdf")
PNG_DPI    <- 600      # comfortably above most journals' 300 dpi floor
FORCE_REDO <- FALSE    # TRUE re-renders even when the PNG is newer than its PDF

# Every figure in the manuscript, in order. Names are the file names the figure
# scripts write. EDIT here if a figure is renamed, added or dropped.
FIGURES <- c(
  paste0("Figure_", 1:6, "_Final.pdf"),       # main figures 1-6
  paste0("supp_fig", 1:25, ".pdf")            # supplementary figures S1-S25
)

# Figures no script produces: BioRender schematics and the FISH images. They
# live in figures/ and are only copied and converted, never looked for in root.
SOURCE_ASSETS <- paste0("supp_fig", c(11, 21, 23, 24, 25), ".pdf")

if (!dir.exists(FIG_DIR))
  stop("No '", FIG_DIR, "' folder here. Run this from the project folder.")

# ---- renderer ----------------------------------------------------------------
# pdftools (poppler) first; magick second. Both rasterise the PDF itself.
have_pdftools <- requireNamespace("pdftools", quietly = TRUE)
render_png <- if (have_pdftools) {
  # When `filenames` holds a single name, pdftools treats it as an sprintf template
  # and calls sprintf(filenames, pages, format) on it (pdftools, R/render.R). Our
  # names carry no % placeholders, so sprintf returns the name unchanged but warns
  # "2 arguments not used by format '<name>'" - once per figure, 26 times a run.
  # The file written is correct; only the warning is spurious, so it is muffled by
  # name. Every other warning from the conversion still comes through.
  function(pdf, png, dpi)
    withCallingHandlers(
      pdftools::pdf_convert(pdf, format = "png", pages = 1, dpi = dpi,
                            filenames = png, verbose = FALSE),
      warning = function(w) {
        if (grepl("arguments not used by format", conditionMessage(w), fixed = TRUE))
          invokeRestart("muffleWarning")
      })
} else if (requireNamespace("magick", quietly = TRUE)) {
  function(pdf, png, dpi) {
    img <- magick::image_read_pdf(pdf, pages = 1, density = dpi)
    magick::image_write(magick::image_flatten(img), png, format = "png")
  }
} else {
  stop("Need either 'pdftools' or 'magick' to make the PNGs.\n",
       '  install.packages("pdftools")')
}

dir.create(PNG_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(PDF_DIR, showWarnings = FALSE, recursive = TRUE)

# Newest copy of one figure: the project root (a fresh run) or figures/ (a
# source asset, or a copy from an earlier run). Returns NA if neither exists.
newest_copy <- function(fig) {
  here <- if (fig %in% SOURCE_ASSETS) character(0) else fig
  cands <- c(here, file.path(FIG_DIR, fig))
  cands <- cands[file.exists(cands)]
  if (length(cands) == 0) return(NA_character_)
  cands[which.max(file.mtime(cands))]
}

n_made <- 0L; n_skip <- 0L; missing <- character(0); stale <- character(0)

for (fig in FIGURES) {
  src <- newest_copy(fig)
  if (is.na(src)) { missing <- c(missing, fig); next }

  # Flag a figures/ copy that a fresh run has superseded (informational: the
  # newer one is the one used, and it overwrites figures/pdf/ below).
  old <- file.path(FIG_DIR, fig)
  if (src != old && file.exists(old) && file.mtime(src) > file.mtime(old))
    stale <- c(stale, fig)

  stem <- tools::file_path_sans_ext(fig)
  png  <- file.path(PNG_DIR, paste0(stem, ".png"))

  if (!FORCE_REDO && file.exists(png) && file.mtime(png) >= file.mtime(src)) {
    n_skip <- n_skip + 1L
    next
  }

  if (have_pdftools) {
    n_pages <- tryCatch(pdftools::pdf_info(src)$pages, error = function(e) NA_integer_)
    if (!is.na(n_pages) && n_pages > 1)
      warning(fig, " has ", n_pages, " pages; only page 1 is converted.", call. = FALSE)
  }

  render_png(src, png, PNG_DPI)
  file.copy(src, file.path(PDF_DIR, fig), overwrite = TRUE)
  n_made <- n_made + 1L
  message(sprintf("  %-26s from %-10s -> png (%.1f MB)",
                  fig, if (dirname(src) == ".") "root" else dirname(src),
                  file.size(png) / 1e6))
}

message(sprintf("\nFigures: %d written at %d dpi, %d already up to date.",
                n_made, PNG_DPI, n_skip))
if (length(stale) > 0)
  message("Refreshed from a newer run in the project folder: ",
          paste(stale, collapse = ", "))
if (length(missing) > 0)
  warning("No PDF found for: ", paste(missing, collapse = ", "),
          "\n  Run the script that makes it, or put the file in ", FIG_DIR, "/.",
          call. = FALSE)
