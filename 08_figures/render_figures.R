## Renders the saved figures of the figure tool to PDF, one file per figure and one page per panel, with headless Chrome.
##
## Each figure (figures/<file>.js, listed in figures/index.tsv) is drawn by the figure tool itself (explorer/, the same code and data
## the figures of the paper were made with) in render.html, cut into its panels by render.js, and printed: pdf/<file>.pdf.
## A page is as large as the panel is in the figure, so the panels keep their printed size; text stays text (vector PDF).
##
## Run from the repository root:   Rscript 08_figures/render_figures.R                 every figure
##                                 Rscript 08_figures/render_figures.R 05_Figure_4     some of them
##                                 Rscript 08_figures/render_figures.R --full ...      also the whole figure, pdf/<file>_full.pdf
## Needs Google Chrome or Chromium (CHROME, or the usual install locations). Nothing is sent anywhere: the page and its data are
## local files; Chrome runs headless with its sandbox, in a throw-away profile.
args <- commandArgs(TRUE)
full <- "--full" %in% args; want <- setdiff(args, "--full")
here <- normalizePath("08_figures", winslash = "/", mustWork = TRUE)

chrome <- Sys.getenv("CHROME")
if (!nzchar(chrome)) {
  cand <- c("C:/Program Files/Google/Chrome/Application/chrome.exe", "C:/Program Files (x86)/Google/Chrome/Application/chrome.exe",
            "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome", Sys.which(c("google-chrome", "chromium", "chromium-browser")))
  chrome <- cand[nzchar(cand) & file.exists(cand)][1]
}
if (is.na(chrome) || !nzchar(chrome)) stop("Chrome not found: set CHROME to the browser's executable")

index <- read.delim(file.path(here, "figures", "index.tsv"), stringsAsFactors = FALSE)
if (length(want)) { stopifnot("unknown figure" = all(want %in% index$file)); index <- index[index$file %in% want, ] }
dir.create(file.path(here, "pdf"), showWarnings = FALSE)
profile <- tempfile("chrome_profile_"); dir.create(profile)
q <- function(x) shQuote(x, type = if (.Platform$OS.type == "windows") "cmd" else "sh")
url <- function(file, extra = "") paste0("file:///", utils::URLencode(sub("^/", "", file.path(here, "render.html"))), "?fig=", file, extra)
run <- function(...) system2(chrome, c("--headless=new", "--disable-gpu", "--mute-audio", "--hide-scrollbars", paste0("--user-data-dir=", q(profile)),
                                       "--virtual-time-budget=90000", ...), stdout = TRUE, stderr = FALSE)

for (i in seq_len(nrow(index))) {
  f <- index$file[i]
  for (mode in c("", if (full) "&full=1")) {
    dom <- run("--dump-dom", q(url(f, mode)))
    status <- regmatches(paste(dom, collapse = "\n"), regexpr("<title>[^<]*</title>", paste(dom, collapse = "\n")))
    status <- sub("</title>", "", sub("<title>", "", status))
    if (!length(status) || !startsWith(status, "READY")) stop(sprintf("%s: the figure did not render (%s)", f, if (length(status)) status else "no status"))
    out <- file.path(here, "pdf", paste0(f, if (nzchar(mode)) "_full" else "", ".pdf"))
    if (file.exists(out)) file.remove(out)
    run("--no-pdf-header-footer", paste0("--print-to-pdf=", q(out)), q(url(f, mode)))
    if (!file.exists(out)) stop(sprintf("%s: no PDF written", f))
    cat(sprintf("%-38s %s  (%.0f kB)\n", basename(out), sub("^READY ", "", status), file.size(out) / 1e3))
  }
}
unlink(profile, recursive = TRUE)
