# Keep integration fixtures clear of R CMD check's nested Windows temp path.
# Only Windows changes; all Linux roots and assertions remain unchanged.
lisa_test_short_tempfile <- function(pattern = "fixture-", fileext = "") {
  if (.Platform$OS.type != "windows") return(tempfile(pattern, fileext = fileext))
  root <- Sys.getenv("LISAR_TEST_TMPDIR", "")
  if (!nzchar(root)) {
    # A user's writable profile avoids the deeper AppData/Local/Temp/Rtmp
    # tree without requiring permission to create a directory at drive root.
    root <- Sys.getenv("USERPROFILE", dirname(tempdir()))
  }
  # Keep the leaf to seven characters: some planning fixtures retain nested
  # user-facing results paths even after removing R CMD check's Rtmp layer.
  repeat {
    token <- substr(digest::digest(tempfile(), algo = "sha256",
                                  serialize = FALSE), 1L, 6L)
    path <- file.path(root, paste0("l", token, fileext))
    if (!lisaR:::lisa_path_entry_exists(path)) return(path)
  }
}
