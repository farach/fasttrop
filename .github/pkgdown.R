# Only edit a disposable checkout of the selected release or main branch.
site_version <- function(path, tag = "") {
  desc <- read.dcf(file.path(path, "DESCRIPTION"))
  version <- unname(desc[1, "Version"])
  stopifnot(desc[1, "Package"] == "fasttrop")
  if (nzchar(tag)) {
    stopifnot(grepl("^v[0-9]+[.][0-9]+[.][0-9]+$", tag), tag == paste0("v", version))
  }
  version
}

prepare_site <- function(path, tag = "") {
  version <- site_version(path, tag)
  stable <- nzchar(tag)
  file <- file.path(path, "_pkgdown.yml")
  config <- yaml::read_yaml(file)
  config$development <- list(mode = if (stable) "release" else "devel", destination = "dev")
  config$navbar$components$versions <- list(
    text = "Versions",
    menu = list(
      list(text = if (stable) "CRAN release" else "Release site", href = config$url),
      list(text = "Development (main)", href = paste0(config$url, "dev/"))
    )
  )
  config$navbar$structure$right <- unique(c("versions", config$navbar$structure$right))
  if (stable) {
    marker <- sprintf('<meta name="cran-release" content="%s">', version)
    config$template$includes$in_header <- paste(
      c(config$template$includes$in_header, marker), collapse = "\n"
    )
  } else {
    config$template$includes$before_body <- paste0(
      '<div class="container mt-3" role="note"><strong>Development documentation.</strong> ',
      'These pages follow the main branch. <a href="', config$url, '">View the release site</a>.</div>'
    )
  }
  yaml::write_yaml(config, file)
  # The first release predates the CRAN listing. Its source still describes
  # a GitHub-only installation. Keep the rest of the tagged homepage intact.
  index <- file.path(path, "pkgdown", "index.md")
  text <- readLines(index, warn = FALSE, encoding = "UTF-8")
  start <- which(text == "## Install the package")
  stopifnot(length(start) == 1L)
  end <- min(which(seq_along(text) > start & startsWith(text, "## ")))
  stopifnot(is.finite(end))
  install <- if (stable) {
    c("Install the [CRAN release](https://cran.r-project.org/package=fasttrop) in R.",
      "", "```r", 'install.packages("fasttrop")', "```")
  } else {
    c("To build from GitHub, install a C compiler (Rtools on Windows) and the",
      "`remotes` package. Then run the following in R.", "", "```r",
      'remotes::install_github("farach/fasttrop")', "```")
  }
  writeLines(c(text[seq_len(start)], "", install, "", text[end:length(text)]), index)
}

build_site <- function(path, tag = "") {
  version <- site_version(path, tag)
  stopifnot(identical(as.character(packageVersion("fasttrop")), version))
  prepare_site(path, tag)
  pkgdown::build_site_github_pages(path, new_process = FALSE, install = FALSE)
  stable <- nzchar(tag)
  out <- file.path(path, "docs")
  if (!stable) out <- file.path(out, "dev")
  home <- paste(readLines(file.path(out, "index.html"), warn = FALSE), collapse = "\n")
  marker <- sprintf('<meta name="cran-release" content="%s">', version)
  stopifnot(
    grepl(paste0(">", version, "</small>"), home, fixed = TRUE),
    grepl(marker, home, fixed = TRUE) == stable,
    grepl('<meta name="robots" content="noindex', home, fixed = TRUE) == !stable,
    !grepl("not on CRAN", home, fixed = TRUE),
    file.exists(file.path(out, "articles", "study-workflow.html")),
    file.exists(file.path(out, "reference", "index.html")),
    file.copy(file.path(path, "llms.txt"), file.path(out, "llms.txt"), overwrite = TRUE),
    file.copy(file.path(path, "inst/agents/guide.md"), file.path(out, "llms-full.txt"), overwrite = TRUE)
  )
}
