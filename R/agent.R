#' Read the offline agent guide
#'
#' @param skill If true, read the reusable SKILL.md instead of the guide.
#' @return A single string of Markdown, including a runnable example in
#'   the default guide. No files are installed into an agent configuration.
#' @examples
#' guide <- trop_agent_guide()
#' cat(substr(guide, 1, 70))
#' @export
trop_agent_guide <- function(skill = FALSE) {
  check_flag(skill, "skill")
  path <- if (skill) "fasttrop/SKILL.md" else "guide.md"
  file <- system.file("agents", path, package = "fasttrop", mustWork = TRUE)
  paste(readLines(file, encoding = "UTF-8"), collapse = "\n")
}
