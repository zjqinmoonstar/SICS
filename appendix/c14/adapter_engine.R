# The C.14 reported A/B/AB arms all use SICS and the default full-ratio fit.
# Route the estimator's nested sources to the same isolated environment.
load_engine <- function(root) {
  e <- new.env(parent=globalenv())
  e$base <- root
  e$source <- local({engine <- e; function(file,...) sys.source(file,envir=engine)})
  sys.source(file.path(root,"joint_core.R"),envir=e)
  e$score_cache <- new.env(parent=emptyenv())
  e
}
