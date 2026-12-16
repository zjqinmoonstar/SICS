

load_engine <- function(root) {
  e <- new.env(parent=globalenv())
  e$base <- root
  e$source <- local({engine <- e; function(file,...) sys.source(file,envir=engine)})
  sys.source(file.path(root,"joint_core.R"),envir=e)
  e$score_cache <- new.env(parent=emptyenv())
  e
}
