# Run `code` in the C locale, as a batch job often does, and restore the session's own.
in_c_locale <- function(code) {
  old <- Sys.getlocale("LC_CTYPE")
  on.exit(suppressWarnings(Sys.setlocale("LC_CTYPE", old)))
  if (!nzchar(suppressWarnings(Sys.setlocale("LC_CTYPE", "C")))) skip("no C locale to set")
  force(code)
}
