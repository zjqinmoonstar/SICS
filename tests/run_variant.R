# Internal test runner. Call through verify_equivalence.R.
argv <- commandArgs(TRUE)
original_dir <- normalizePath(argv[1], winslash='/')
test_mode <- argv[2]
test_root <- normalizePath(argv[3], winslash='/')
outfile <- argv[4]
prior_names <- ls(.GlobalEnv, all.names=TRUE)
if (test_mode == 'original') {
  base <- original_dir
  source(file.path(original_dir, 'joint_core.R'), keep.source=FALSE)
} else {
  source(file.path(test_root, 'R', 'scheme_A.R'), keep.source=FALSE)
}
loaded_names <- setdiff(ls(.GlobalEnv, all.names=TRUE), prior_names)
function_names <- sort(loaded_names[vapply(loaded_names, function(nm) is.function(get(nm, .GlobalEnv)), logical(1))])
function_names <- intersect(function_names, jsonlite::fromJSON(file.path(test_root,"SOURCE_MANIFEST.json"))$algorithm_function_names)
function_definitions <- setNames(lapply(function_names, function(nm) {
  f <- get(nm, .GlobalEnv)
  list(formals=formals(f), body=body(f))
}), function_names)
constants <- list(candidates_new=candidates_new, mode=mode,
                  cache_empty=identical(ls(score_cache, all.names=TRUE), character()),
                  cache_parent_empty=identical(parent.env(score_cache), emptyenv()))
# Deterministic low-level cases, including original failure semantics.
set.seed(81)
xx <- matrix(rnorm(100*4), 100, 4); yy <- 1+xx[,1]*2+rnorm(100)
helpers <- list(
  ols=new_ols(yy,xx), intercept_only=new_ols(yy,xx[,FALSE,drop=FALSE]),
  rank_failure=new_ols(yy,cbind(xx[,1],xx[,1])),
  sample_failure=new_ols(yy[1:3],xx[1:3,,drop=FALSE]),
  screening=new_sics(yy,xx,2L), folds=fold30(103L,10L),
  scan=lrs_candidates(yy,xx,15L,1L),
  selection_ties=select_ch(2:99,rep(1,98),10L,1.5,100L),
  ratio_fallback=ratio_count(c(100,80,60,40),2),
  ratio_drop=ratio_count(c(100,50,45,44),1),
  deletion=new_delete(c(20L,40L,60L),function(b) 100 + 3*length(b)),
  illegal_h=tryCatch(make_path(yy,xx,4L,1,1.5),error=function(e)conditionMessage(e)))
cases <- list(list(name='no_break_n200', n=200L,p=30L,seed=9321L,changed=FALSE),
              list(name='two_regimes_n250',n=250L,p=32L,seed=9322L,changed=TRUE))
full <- list(); summaries <- list()
for(case in cases) {
  set.seed(case$seed)
  X <- matrix(rnorm(case$n*case$p),case$n,case$p)
  beta <- if(case$changed) rep(c(1.5,-1.5),c(case$n%/%2,case$n-case$n%/%2)) else rep(1.5,case$n)
  y <- 0.4+X[,1]*beta+X[,2]*0.8+rnorm(case$n,sd=0.4)
  started <- proc.time()[['elapsed']]
  ans <- fit_A(list(y=y,X=X))
  stopifnot(is.list(ans),is.list(ans$fit),is.matrix(ans$hcv$loss))
  full[[case$name]] <- ans
  # Exercise repeated calls with a populated cache.
  repeated <- make_path(y,X,ans$screen$d,ans$hcv$ah,ans$hcv$Ch)
  stopifnot(identical(ans$path,repeated))
  summaries[[case$name]] <- list(n=case$n,p=case$p,seed=case$seed,
    d=ans$screen$d,ah=ans$hcv$ah,Ch=ans$hcv$Ch,a1=ans$hcv$a1,a2=ans$a2cv$a2,
    breaks=ans$fit$breaks,candidates=nrow(ans$hcv$grid),folds=ncol(ans$hcv$loss),
    elapsed_seconds=unname(proc.time()[['elapsed']]-started))
  cat(test_mode,case$name,'PASS',summaries[[case$name]]$elapsed_seconds,'seconds\n')
}
saveRDS(list(functions=function_definitions,constants=constants,helpers=helpers,
             full=full,summaries=summaries,cache_keys=sort(ls(score_cache,all.names=TRUE))),outfile)
