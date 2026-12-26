# One-time release of the tested 0.7.2 archive. Manual dispatch is read-only.
mode <- match.arg(commandArgs(TRUE), c("rehearse", "submit"))
archive <- normalizePath("fasttrop_0.7.2.tar.gz", mustWork = TRUE)
email <- "alexfarach@gmail.com"
info <- read.dcf("fasttrop/DESCRIPTION")
stopifnot(info[1, "Package"] == "fasttrop", info[1, "Version"] == "0.7.2",
          info[1, "Maintainer"] == paste0("Alex Farach <", email, ">"))
log <- readLines("fasttrop.Rcheck/00check.log")
tests <- readLines("fasttrop.Rcheck/tests/testthat.Rout")
stopifnot(any(grepl("FAIL 0 | WARN 0 | SKIP 0 | PASS 1825", tests, fixed = TRUE)),
          any(grepl("checking PDF version of manual.*OK", log)))
status <- grep("^Status:", log, value = TRUE)
if (!identical(status, "Status: OK") &&
    !(identical(status, "Status: 1 NOTE") && "New submission" %in% log)) {
  stop("Review R CMD check results before submitting.")
}

summary_line <- function(text) {
  message(text)
  cat(text, "\n\n", file = Sys.getenv("GITHUB_STEP_SUMMARY"), append = TRUE)
}

portal <- "https://xmpalantir.wu.ac.at/cransubmit/"
read_page <- function(url) {
  req <- httr2::req_timeout(httr2::request(url), 45)
  httr2::req_perform(req)
}

# No CRAN credentials or confirmation links are needed. Leave the email to Alex.
check_cran <- function() {
  cran <- "https://cran.r-project.org/"
  policy <- httr2::resp_body_string(read_page(paste0(cran, "web/packages/policies.html")))
  if (!grepl("Revision: 6985 ", policy, fixed = TRUE)) {
    stop("The CRAN policy has changed. Review it before submitting.")
  }
  index <- httr2::resp_body_raw(read_page(paste0(cran, "src/contrib/PACKAGES.gz")))
  packages <- rawToChar(memDecompress(index, "gzip"))
  stopifnot(grepl("Package: devtools\n", packages, fixed = TRUE))
  if (grepl("(?im)^Package: fasttrop\\s*$", packages, perl = TRUE)) {
    stop("fasttrop is already published.")
  }
  incoming <- function(path) {
    page <- httr2::resp_body_html(read_page(paste0(cran, "incoming/", path)))
    heading <- xml2::xml_text(xml2::xml_find_first(page, "//h1"))
    if (!startsWith(heading, "Index of /incoming")) stop("Cannot verify CRAN queue.")
    links <- xml2::xml_attr(xml2::xml_find_all(page, "//a[@href]"), "href")
    if (any(grepl("^fasttrop_", links, ignore.case = TRUE))) {
      stop("fasttrop found in CRAN incoming/", path)
    }
    links
  }
  dirs <- grep("^[a-zA-Z0-9_-]+/$", incoming(""), value = TRUE)
  stopifnot(all(c("pending/", "newbies/", "pretest/") %in% dirs))
  for (path in dirs) incoming(path)
  message("No fasttrop in CRAN's package index or ", length(dirs), " queues.")
  page <- httr2::resp_body_html(read_page(portal))
  length(xml2::xml_find_all(page, "//form//input[@name='uploaded_file']")) == 1L
}

# devtools::submit_cran() rebuilds from a directory. Its upload helper takes
# the exact archive that passed check. Rehearse both requests before live use.
client <- devtools:::upload_cran
stopifnot(identical(devtools:::cran_submission_url, paste0(portal, "index2.php")))
comments <- c(
  "This is the first submission of fasttrop, version 0.7.2.",
  "The maintainer scheduled this upload through GitHub Actions. The archive",
  "passed R CMD check --as-cran on Linux with R-devel, including the PDF",
  "manual and 1,825 test assertions.",
  "", readLines("cran-comments.md")
)
writeLines(comments, "fasttrop/cran-comments.md")

if (mode == "rehearse") {
  open <- check_cran()
  message("Upload form currently available: ", open)
  if (!open && Sys.getenv("MODE") == "submit") stop("CRAN is closed or the form changed.")
  calls <- 0L
  simulate <- function(req) {
    calls <<- calls + 1L
    data <- req$body$data
    stopifnot(identical(req$url, devtools:::cran_submission_url),
              identical(data$name, "Alex Farach"), identical(data$email, email))
    if (calls == 1L) {
      stopifnot(!is.null(data$uploaded_file),
                identical(data$comment, paste(comments, collapse = "\n")))
      query <- "?pkg_id=rehearsal"
    } else {
      stopifnot(calls == 2L, identical(data$pkg_id, "rehearsal"),
                identical(data$submit, "Submit package"))
      query <- "?submit=1"
    }
    httr2::response(url = paste0(portal, "index.php", query))
  }
  message("Simulating both CRAN responses. No files will be sent.")
  invisible(capture.output(
    httr2::with_mocked_responses(simulate, suppressMessages(client("fasttrop", archive)))
  ))
  stopifnot(calls == 2L)
  if (open && Sys.getenv("MODE") == "submit") {
    stopifnot(file.create("fasttrop.Rcheck/ready-to-submit"))
  }
  summary_line("R-devel checks passed. Both form requests were simulated. No upload was made in this step.")
} else {
  now <- format(Sys.time(), "%Y-%m-%d %H", tz = "America/New_York")
  stopifnot(Sys.getenv("GITHUB_REPOSITORY") == "farach/fasttrop",
            Sys.getenv("GITHUB_REF") == "refs/heads/main",
            Sys.getenv("GITHUB_EVENT_NAME") == "schedule",
            Sys.getenv("GITHUB_RUN_ATTEMPT") == "1",
            now >= "2027-01-08 09", now < "2027-01-09 00")
  stopifnot(file.exists("fasttrop.Rcheck/ready-to-submit"))
  tryCatch(
    client("fasttrop", archive),
    error = function(e) stop("Submission status unknown. Check email and CRAN before any further attempt.")
  )
  summary_line("CRAN acknowledged the upload. Alex must accept the email confirmation. Review is pending.")
}
