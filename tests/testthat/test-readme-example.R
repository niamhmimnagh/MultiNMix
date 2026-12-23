find_repo_file <- function(rel_path) {
  candidates <- c(rel_path, file.path("..", "..", rel_path))
  for (path in candidates) {
    if (file.exists(path)) {
      return(normalizePath(path, winslash = "/", mustWork = TRUE))
    }
  }
  NULL
}

extract_r_blocks_between <- function(lines, start_pattern, end_pattern) {
  start_idx <- grep(start_pattern, lines)[1]
  end_idx <- grep(end_pattern, lines)[1]
  expect_false(is.na(start_idx))
  expect_false(is.na(end_idx))
  section <- lines[start_idx:end_idx]

  fence_starts <- grep("^\\s*```\\s*[Rr]", section)
  fence_ends <- grep("^\\s*```\\s*$", section)
  lapply(fence_starts, function(s) {
    e <- fence_ends[fence_ends > s][1]
    section[(s + 1):(e - 1)]
  })
}

test_that("README birds MNM_fit example parses and matches MNM_fit dimensions", {
  readme_path <- find_repo_file("README.md")
  skip_if(is.null(readme_path), "README.md is not present in this check environment")

  lines <- readLines(readme_path, warn = FALSE)
  blocks <- extract_r_blocks_between(
    lines,
    "^### The birds Dataset",
    "^We can then access elements of the model"
  )

  # Expect the data(birds) block, the array formatting block, and the MNM_fit block
  expect_length(blocks, 3)

  format_exprs <- parse(text = blocks[[2]])
  fit_exprs <- parse(text = blocks[[3]])
  expect_true(length(fit_exprs) >= 1)

  # Run the README formatting and MNM_fit call in an isolated environment
  # with the real MNM_fit dimension checks and stubbed Nimble backends.
  env <- new.env(parent = baseenv())
  if ("package:MultiNMix" %in% search()) {
    env$MNM_fit <- MultiNMix::MNM_fit
    utils::data("birds", package = "MultiNMix", envir = env)
  } else {
    mnm_fit_path <- find_repo_file(file.path("R", "MNM_fit.R"))
    birds_rda_path <- find_repo_file(file.path("data", "birds.rda"))
    skip_if(is.null(mnm_fit_path) || is.null(birds_rda_path), "Source files not found")
    source(mnm_fit_path, local = env)
    load(birds_rda_path, envir = env)
  }

  called <- list()
  stub_backend <- function(name) {
    function(Y, ...) {
      called <<- list(backend = name, dim = dim(Y))
      structure(list(Y = Y), class = "stub_MNM")
    }
  }
  env$MNM <- stub_backend("MNM")
  env$MNM_AR <- stub_backend("MNM_AR")
  env$MNM_Hurdle <- stub_backend("MNM_Hurdle")
  env$MNM_Hurdle_AR <- stub_backend("MNM_Hurdle_AR")
  environment(env$MNM_fit) <- env

  eval(format_exprs, envir = env)
  expect_silent(eval(fit_exprs, envir = env))
  expect_identical(called$backend, "MNM")
  expect_identical(called$dim, c(15L, 10L, 10L))
})
