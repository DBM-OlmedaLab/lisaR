# Copyright (C) 2026 Agencia Estatal Consejo Superior de Investigaciones
# Científicas (CSIC). Author: David Olmeda Casadomé.
# This file is part of lisaR, free software under the GNU General Public
# License version 3 (GPL-3). See the DESCRIPTION file and
# <https://www.gnu.org/licenses/gpl-3.0.html>.

# Portable export of a finished HTML report. A run written on Linux keeps its
# deep, descriptive file names; once copied to Windows, full paths longer than
# 260 characters cannot be extracted or opened, and a page double-clicked inside
# a ZIP is opened alone from a temporary folder. The exporter copies only the
# shareable report files, moves the few files whose relative path exceeds the
# budget to short names under x/, rewrites every literal reference to them,
# adds a visible warning to each page that cannot find its companion files and
# verifies the result before it writes the ZIP. Scientific tables and figures
# are copied byte for byte; only text files that point at a moved file change.

lisa_export_text_extensions <- c("html", "htm", "js", "json", "css", "svg",
  "tsv", "csv", "txt", "md", "r")

lisa_export_token_pattern <- paste0(
  "(?<![A-Za-z0-9_./%~+-])[A-Za-z0-9_.~+-][A-Za-z0-9_./%~+-]*",
  "\\.(?:html?|png|svg|pdf|tsv|gz|csv|xlsx|json|js|css|R|r|txt|md|rds)",
  "(?![A-Za-z0-9_/%~+-])")

lisa_export_probe_path <- "report_assets/lisa_export_check.png"

# 1 x 1 transparent PNG used by each page to detect missing companion files.
lisa_export_probe_png <- function() {
  as.raw(c(0x89, 0x50, 0x4e, 0x47, 0x0d, 0x0a, 0x1a, 0x0a, 0x00, 0x00, 0x00,
    0x0d, 0x49, 0x48, 0x44, 0x52, 0x00, 0x00, 0x00, 0x01, 0x00, 0x00, 0x00,
    0x01, 0x08, 0x06, 0x00, 0x00, 0x00, 0x1f, 0x15, 0xc4, 0x89, 0x00, 0x00,
    0x00, 0x0d, 0x49, 0x44, 0x41, 0x54, 0x78, 0x9c, 0x63, 0x00, 0x01, 0x00,
    0x00, 0x05, 0x00, 0x01, 0x0d, 0x0a, 0x2d, 0xb4, 0x00, 0x00, 0x00, 0x00,
    0x49, 0x45, 0x4e, 0x44, 0xae, 0x42, 0x60, 0x82))
}

lisa_export_extension <- function(path) {
  tolower(tools::file_ext(path))
}

lisa_export_dirname <- function(path) {
  out <- dirname(path)
  out[out == "."] <- ""
  out
}

# Resolve `ref` against the directory `dir` (both relative to the report
# root). Returns NA when the reference leaves the report folder.
lisa_export_resolve <- function(dir, ref) {
  parts <- c(if (nzchar(dir)) strsplit(dir, "/", fixed = TRUE)[[1L]],
    strsplit(ref, "/", fixed = TRUE)[[1L]])
  out <- character()
  for (part in parts) {
    if (!nzchar(part) || identical(part, ".")) next
    if (identical(part, "..")) {
      if (!length(out)) return(NA_character_)
      out <- out[-length(out)]
    } else {
      out <- c(out, part)
    }
  }
  if (!length(out)) return(NA_character_)
  paste(out, collapse = "/")
}

lisa_export_relative <- function(from_dir, to) {
  a <- if (nzchar(from_dir)) strsplit(from_dir, "/", fixed = TRUE)[[1L]] else character()
  b <- strsplit(to, "/", fixed = TRUE)[[1L]]
  shared <- 0L
  while (shared < length(a) && shared < length(b) - 1L &&
         identical(a[[shared + 1L]], b[[shared + 1L]])) shared <- shared + 1L
  paste(c(rep("..", length(a) - shared), b[(shared + 1L):length(b)]), collapse = "/")
}

lisa_export_decode <- function(x) {
  encoded <- grepl("%", x, fixed = TRUE)
  x[encoded] <- vapply(x[encoded], utils::URLdecode, character(1))
  x
}

# Short, unique and stable name for a file that does not fit the budget.
lisa_export_short_path <- function(path, max_path) {
  key <- substr(digest::digest(path, algo = "sha256", serialize = FALSE), 1L, 10L)
  base <- basename(path)
  ext <- if (grepl("\\.tsv\\.gz$", base, ignore.case = TRUE)) "tsv.gz" else tools::file_ext(base)
  stem <- if (nzchar(ext)) substr(base, 1L, nchar(base) - nchar(ext) - 1L) else base
  room <- max(8L, min(60L, max_path - nchar("x/") - nchar(key) - 2L - nchar(ext)))
  stem <- substr(stem, 1L, room)
  paste0("x/", key, "_", stem, if (nzchar(ext)) paste0(".", ext) else "")
}

lisa_export_read_text <- function(path) {
  size <- file.info(path)$size
  if (is.na(size)) stop("LISA-EXPORT-006 cannot read ", path, call. = FALSE)
  raw <- readBin(path, "raw", n = size)
  if (any(raw == as.raw(0L))) return(NULL)
  text <- rawToChar(raw)
  Encoding(text) <- "bytes"
  text
}

lisa_export_write_text <- function(text, path) {
  connection <- file(path, open = "wb")
  on.exit(close(connection), add = TRUE)
  writeBin(charToRaw(text), connection)
  invisible(path)
}

# Rewrite every literal reference in `text` (a file stored at `old_path`
# and exported to `new_path`) that points at a file whose location changed.
lisa_export_rewrite_text <- function(text, old_path, new_path, map) {
  match_data <- gregexpr(lisa_export_token_pattern, text, perl = TRUE, useBytes = TRUE)
  tokens <- regmatches(text, match_data)[[1L]]
  if (!length(tokens)) return(list(text = text, changed = FALSE))
  old_dir <- lisa_export_dirname(old_path)
  new_dir <- lisa_export_dirname(new_path)
  self_moved <- !identical(old_dir, new_dir)
  unique_tokens <- unique(tokens)
  decoded <- lisa_export_decode(unique_tokens)
  replacement <- unique_tokens
  for (i in seq_along(unique_tokens)) {
    token <- decoded[[i]]
    target <- lisa_export_resolve(old_dir, token)
    hit <- if (is.na(target)) NA_integer_ else match(target, map$old)
    if (!is.na(hit)) {
      if (self_moved || map$moved[[hit]]) {
        replacement[[i]] <- lisa_export_relative(new_dir, map$new[[hit]])
      }
      next
    }
    if (startsWith(token, "./") || startsWith(token, "../")) next
    hit <- match(token, map$old)
    if (!is.na(hit) && map$moved[[hit]]) replacement[[i]] <- map$new[[hit]]
  }
  changed_tokens <- replacement != unique_tokens
  if (!any(changed_tokens)) return(list(text = text, changed = FALSE))
  regmatches(text, match_data) <- list(replacement[match(tokens, unique_tokens)])
  list(text = text, changed = TRUE)
}

lisa_export_warning_html <- function(probe_href) {
  paste0(
    "\n<div id=\"lisa-export-check\" role=\"alert\" style=\"display:none;",
    "position:fixed;left:0;right:0;top:0;z-index:2147483647;padding:14px 18px;",
    "background:#8a1c1c;color:#fff;font:15px/1.45 system-ui,sans-serif\">",
    "<strong>This page cannot find the rest of the report.</strong> ",
    "Extract the complete ZIP archive first (Windows: right-click the ZIP and ",
    "choose Extract All), preferably into a short folder such as C:\\LISA, then ",
    "open report_index.html from the extracted folder. A page opened directly ",
    "inside the ZIP cannot follow its links.</div>\n",
    "<script>(function(){var i=new Image();i.onerror=function(){",
    "var d=document.getElementById('lisa-export-check');",
    "if(d){d.style.display='block';}};i.src='", probe_href, "';})();</script>\n")
}

lisa_export_add_warning <- function(text, page_path) {
  href <- lisa_export_relative(lisa_export_dirname(page_path), lisa_export_probe_path)
  snippet <- lisa_export_warning_html(href)
  Encoding(snippet) <- "bytes"
  positions <- gregexpr("</body>", text, ignore.case = TRUE, useBytes = TRUE)[[1L]]
  if (positions[[1L]] < 0L) return(paste0(text, snippet))
  at <- positions[[length(positions)]]
  paste0(substr(text, 1L, at - 1L), snippet, substr(text, at, nchar(text, type = "bytes")))
}

lisa_export_readme <- function(name) {
  c(
    "LISA HTML report - how to open it",
    "",
    "1. Extract the whole ZIP archive before opening anything.",
    "   Windows: right-click the ZIP file and choose 'Extract All...'.",
    "   macOS: double-click the ZIP file.",
    "   Extract into a short folder (for example C:\\LISA). Windows cannot open",
    "   files whose full path is longer than 260 characters.",
    paste0("2. Open ", name, "/report_index.html in a web browser."),
    "",
    "Pages opened directly inside the ZIP show a red warning because their links",
    "and figures are not available there.",
    "",
    "shareable_report_manifest.tsv lists every file with its SHA-256 checksum.",
    "report_export_map.tsv records the original location of files moved to x/",
    "so that their paths stay short."
  )
}

lisa_export_html_links <- function(text) {
  m <- gregexpr("(?:href|src)\\s*=\\s*[\"']([^\"'#?]*)", text, perl = TRUE, useBytes = TRUE)
  values <- regmatches(text, m)[[1L]]
  if (!length(values)) return(character())
  values <- sub("^(?:href|src)\\s*=\\s*[\"']", "", values, perl = TRUE)
  # External URLs (scheme or protocol-relative) are not part of the report.
  values <- values[nzchar(values) & !grepl("^[A-Za-z][A-Za-z0-9+.-]*:", values) &
    !startsWith(values, "//")]
  unique(lisa_export_decode(values))
}

lisa_export_write_tsv <- function(x, path) {
  utils::write.table(lisa_tsv_safe_fields(x), file = path, sep = "\t", quote = FALSE, row.names = FALSE,
    col.names = TRUE, na = "", fileEncoding = "UTF-8")
  invisible(path)
}

#' Export a portable copy of a lisaR HTML report
#'
#' Copies the shareable files of a finished lisaR report into a new folder that
#' opens correctly after it is moved to another computer, and optionally packs
#' it into a ZIP archive.
#'
#' A run keeps long, descriptive file names. Windows cannot extract or open a
#' file whose full path exceeds 260 characters, so a report copied from Linux
#' may lose figures and tables, and a page opened directly inside a ZIP file
#' cannot reach the rest of the report. `export_lisa_report()`:
#'
#' * copies only the files listed in `shareable_report_manifest.tsv`, after
#'   checking their SHA-256 checksums;
#' * moves every file whose path inside the report folder is longer than
#'   `max_path` characters to a short, unique name under `x/` and rewrites all
#'   references to it in the HTML, JavaScript, JSON, SVG, TSV and R files;
#' * adds to every page a red notice that appears only when the page cannot
#'   find its companion files (for example, when it is opened inside the ZIP);
#' * verifies that every page link and image resolves, that no reference to a
#'   moved file remains and that all paths fit the budget, then writes a new
#'   manifest, an export map, a `README_FIRST.txt` and the ZIP archive.
#'
#' Scientific tables and figures are copied byte for byte. The run itself is
#' not modified.
#'
#' @param run_dir Directory of a finished lisaR run; it must contain
#'   `report_index.html` and `shareable_report_manifest.tsv`.
#' @param destination Directory to create for the export. It must not exist.
#' @param name Name of the report folder inside `destination` and of the ZIP
#'   file. Up to 40 letters, digits, `_` or `-`.
#' @param max_path Maximum number of characters of any path inside the report
#'   folder. The default, 120, leaves room for the folder where the archive is
#'   extracted within the 260-character Windows limit.
#' @param zip If `TRUE`, also create `<destination>/<name>.zip`. Requires a
#'   `zip` program (see [utils::zip()]).
#' @param verify_checksums If `TRUE`, check every source file against the
#'   SHA-256 recorded in the run manifest before copying.
#' @return Invisibly, a list with `report_dir`, `index`, `zip`, `files`,
#'   `relocated`, `rewritten` and `max_path_used`.
#' @export
#' @examples
#' run_dir <- tempfile("lisa-report-")
#' dir.create(run_dir)
#' writeLines("<html><body>Synthetic report</body></html>",
#'            file.path(run_dir, "report_index.html"))
#' index <- file.path(run_dir, "report_index.html")
#' manifest <- data.frame(
#'   relative_path = "report_index.html", role = "report", bytes = file.size(index),
#'   sha256 = digest::digest(file = index, algo = "sha256"), integrity = "sha256"
#' )
#' utils::write.table(manifest, file.path(run_dir, "shareable_report_manifest.tsv"),
#'                    sep = "\t", quote = FALSE, row.names = FALSE)
#' export_lisa_report(run_dir, tempfile("lisa-export-"), name = "Synthetic")
export_lisa_report <- function(run_dir, destination, name = "LISA_report",
                               max_path = 120L, zip = TRUE,
                               verify_checksums = TRUE) {
  if (!is.character(name) || length(name) != 1L || !grepl("^[A-Za-z0-9_-]{1,40}$", name))
    stop("LISA-EXPORT-001 `name` must be 1-40 letters, digits, '_' or '-'.", call. = FALSE)
  max_path <- as.integer(max_path)
  if (length(max_path) != 1L || is.na(max_path) || max_path < 40L || max_path > 200L)
    stop("LISA-EXPORT-001 `max_path` must be between 40 and 200.", call. = FALSE)
  run_dir <- normalizePath(run_dir, winslash = "/", mustWork = TRUE)
  manifest_path <- file.path(run_dir, "shareable_report_manifest.tsv")
  if (!file.exists(file.path(run_dir, "report_index.html")) || !file.exists(manifest_path))
    stop("LISA-EXPORT-002 ", run_dir, " is not a finished lisaR report: ",
      "report_index.html and shareable_report_manifest.tsv are required.", call. = FALSE)
  if (file.exists(destination))
    stop("LISA-EXPORT-003 destination already exists: ", destination,
      ". Choose a new folder; existing files are never overwritten.", call. = FALSE)

  manifest <- read_lisa_tsv(manifest_path)
  lisa_require_columns(manifest, c("relative_path", "role", "bytes", "sha256", "integrity"),
    "shareable report manifest")
  manifest <- manifest[manifest$relative_path != "shareable_report_manifest.tsv", , drop = FALSE]
  old <- as.character(manifest$relative_path)
  bad <- is.na(old) | !nzchar(old) | grepl("^/|^[A-Za-z]:|(^|/)\\.\\.(/|$)|\\\\", old)
  if (any(bad) || anyDuplicated(old))
    stop("LISA-EXPORT-004 the shareable manifest contains unsafe or duplicated paths.", call. = FALSE)
  source <- file.path(run_dir, old)
  missing <- !file.exists(source)
  if (any(missing))
    stop("LISA-EXPORT-004 ", sum(missing), " manifest file(s) are missing, first: ",
      old[missing][[1L]], call. = FALSE)
  if (isTRUE(verify_checksums)) {
    hashed <- manifest$integrity == "sha256"
    observed <- vapply(source[hashed], lisa_sha256_file, character(1), USE.NAMES = FALSE)
    wrong <- observed != tolower(manifest$sha256[hashed])
    if (any(wrong))
      stop("LISA-EXPORT-005 ", sum(wrong), " file(s) differ from their recorded SHA-256, first: ",
        old[hashed][wrong][[1L]], call. = FALSE)
  }

  moved <- nchar(old) > max_path
  new <- old
  new[moved] <- vapply(old[moved], lisa_export_short_path, character(1), max_path = max_path,
    USE.NAMES = FALSE)
  reserved <- c(lisa_export_probe_path, "README_FIRST.txt", "report_export_map.tsv",
    "shareable_report_manifest.tsv")
  if (anyDuplicated(tolower(c(new, reserved))))
    stop("LISA-EXPORT-007 exported names collide (letter case included).", call. = FALSE)
  map <- data.frame(old = old, new = new, moved = moved, stringsAsFactors = FALSE)

  report_dir <- file.path(destination, name)
  dir.create(report_dir, recursive = TRUE)
  target <- file.path(report_dir, new)
  for (folder in unique(dirname(target))) dir.create(folder, recursive = TRUE, showWarnings = FALSE)

  text_like <- lisa_export_extension(old) %in% lisa_export_text_extensions
  rewritten <- logical(length(old))
  for (i in seq_along(old)) {
    is_page <- lisa_export_extension(old[[i]]) %in% c("html", "htm")
    text <- if (text_like[[i]]) lisa_export_read_text(source[[i]]) else NULL
    if (is.null(text)) {
      if (!file.copy(source[[i]], target[[i]], copy.date = TRUE))
        stop("LISA-EXPORT-006 cannot copy ", old[[i]], call. = FALSE)
      next
    }
    result <- lisa_export_rewrite_text(text, old[[i]], new[[i]], map)
    out <- result$text
    if (is_page) out <- lisa_export_add_warning(out, new[[i]])
    if (result$changed || is_page) {
      lisa_export_write_text(out, target[[i]])
      rewritten[[i]] <- TRUE
    } else if (!file.copy(source[[i]], target[[i]], copy.date = TRUE)) {
      stop("LISA-EXPORT-006 cannot copy ", old[[i]], call. = FALSE)
    }
  }
  dir.create(file.path(report_dir, dirname(lisa_export_probe_path)), recursive = TRUE,
    showWarnings = FALSE)
  writeBin(lisa_export_probe_png(), file.path(report_dir, lisa_export_probe_path))
  writeLines(lisa_export_readme(name), file.path(report_dir, "README_FIRST.txt"), useBytes = TRUE)

  export_map <- data.frame(
    original_path = old, exported_path = new,
    original_sha256 = tolower(as.character(manifest$sha256)),
    exported_sha256 = ifelse(rewritten, vapply(target, lisa_sha256_file, character(1),
      USE.NAMES = FALSE), tolower(as.character(manifest$sha256))),
    relocated = moved, references_rewritten = rewritten, stringsAsFactors = FALSE)
  lisa_export_write_tsv(export_map, file.path(report_dir, "report_export_map.tsv"))

  extra <- c(lisa_export_probe_path, "README_FIRST.txt", "report_export_map.tsv")
  extra_files <- file.path(report_dir, extra)
  new_manifest <- data.frame(
    relative_path = c(new, extra, "shareable_report_manifest.tsv"),
    role = c(as.character(manifest$role), "asset", "documentation", "manifest", "manifest"),
    bytes = c(as.character(file.info(target)$size), as.character(file.info(extra_files)$size), "SELF"),
    sha256 = c(export_map$exported_sha256, vapply(extra_files, lisa_sha256_file, character(1),
      USE.NAMES = FALSE), "SELF"),
    integrity = c(rep("sha256", length(new) + length(extra)), "self-reference-not-hashed"),
    stringsAsFactors = FALSE)
  lisa_export_write_tsv(new_manifest, file.path(report_dir, "shareable_report_manifest.tsv"))

  check <- lisa_export_verify(report_dir, new_manifest$relative_path, map, max_path)
  zip_path <- NA_character_
  if (isTRUE(zip)) zip_path <- lisa_export_zip(destination, name, nrow(new_manifest))
  invisible(list(report_dir = normalizePath(report_dir, winslash = "/"),
    index = normalizePath(file.path(report_dir, "report_index.html"), winslash = "/"),
    zip = zip_path, files = nrow(new_manifest), relocated = sum(moved),
    rewritten = sum(rewritten), max_path_used = check$max_path_used))
}

# Independent read-back of the exported folder.
lisa_export_verify <- function(report_dir, files, map, max_path) {
  on_disk <- list.files(report_dir, recursive = TRUE, all.files = TRUE, no.. = TRUE)
  if (!setequal(on_disk, files))
    stop("LISA-EXPORT-008 exported folder and manifest disagree.", call. = FALSE)
  if (any(nchar(files) > max_path))
    stop("LISA-EXPORT-008 path budget exceeded: ", files[nchar(files) > max_path][[1L]], call. = FALSE)
  lisa_assert_portable_path(file.path("X:", files), windows = TRUE, limit = max_path + 3L)
  directories <- unique(unlist(lapply(files, function(p) {
    parts <- strsplit(p, "/", fixed = TRUE)[[1L]]
    if (length(parts) < 2L) return(character())
    vapply(seq_len(length(parts) - 1L), function(k) paste(parts[seq_len(k)], collapse = "/"), "")
  })))
  known <- c(files, directories)
  stale <- map$old[map$moved]
  surface <- files[lisa_export_extension(files) %in% c("html", "htm", "js", "json", "css", "svg")]
  for (page in surface) {
    text <- lisa_export_read_text(file.path(report_dir, page))
    if (is.null(text)) next
    page_dir <- lisa_export_dirname(page)
    if (lisa_export_extension(page) %in% c("html", "htm")) {
      links <- lisa_export_html_links(text)
      resolved <- vapply(links, function(x) {
        if (startsWith(x, "/")) NA_character_ else lisa_export_resolve(page_dir, x)
      }, character(1))
      # An absolute local path cannot work on another computer.
      broken <- links[is.na(resolved) | !resolved %in% known]
      if (length(broken))
        stop("LISA-EXPORT-009 ", page, " links to a missing file: ", broken[[1L]], call. = FALSE)
    }
    if (length(stale)) {
      tokens <- unique(lisa_export_decode(regmatches(text, gregexpr(lisa_export_token_pattern,
        text, perl = TRUE, useBytes = TRUE))[[1L]]))
      page_hits <- vapply(tokens, function(x) lisa_export_resolve(page_dir, x), character(1))
      left <- tokens[(page_hits %in% stale & !page_hits %in% files) |
        (tokens %in% stale & !tokens %in% files)]
      if (length(left))
        stop("LISA-EXPORT-010 ", page, " still points at a moved file: ", left[[1L]], call. = FALSE)
    }
  }
  list(max_path_used = max(nchar(files)))
}

lisa_export_zip <- function(destination, name, expected_files) {
  zip_path <- file.path(normalizePath(destination, winslash = "/"), paste0(name, ".zip"))
  # R_ZIPCMD may be set but empty; fall back to a zip program on the PATH.
  program <- Sys.getenv("R_ZIPCMD")
  if (!nzchar(program)) program <- unname(Sys.which("zip"))
  if (!nzchar(program))
    stop("LISA-EXPORT-011 no 'zip' program was found; install one or use zip = FALSE ",
      "and compress the exported folder yourself.", call. = FALSE)
  old_wd <- setwd(destination)
  on.exit(setwd(old_wd), add = TRUE)
  status <- utils::zip(basename(zip_path), files = name, flags = "-rXq", zip = program)
  if (!identical(as.integer(status), 0L) || !file.exists(zip_path))
    stop("LISA-EXPORT-011 the ZIP archive could not be created; install a 'zip' program or ",
      "use zip = FALSE and compress the folder yourself.", call. = FALSE)
  listed <- utils::unzip(zip_path, list = TRUE)
  entries <- listed$Name[!grepl("/$", listed$Name)]
  if (length(entries) != expected_files)
    stop("LISA-EXPORT-011 the ZIP archive holds ", length(entries), " files instead of ",
      expected_files, ".", call. = FALSE)
  zip_path
}
