library(digest);library(jsonlite)
root<-normalizePath(Sys.getenv('R06_ROOT'),mustWork=TRUE)
load_functions<-function(file,names,env=.GlobalEnv){
 found<-character()
 for(e in parse(file.path(root,'sources',file)))if(is.call(e)&&as.character(e[[1]])%in%c('<-','=')&&is.symbol(e[[2]])&&as.character(e[[2]])%in%names){stopifnot(is.call(e[[3]]),identical(e[[3]][[1]],as.name('function')));eval(e,envir=env);found<-c(found,as.character(e[[2]]))}
 stopifnot(setequal(found,names),!anyDuplicated(found))
}
load_functions('sics_ic_core.R',c('new_ols','new_sics','new_segment_rss','new_delete','new_two_ic'))
load_functions('lrs_core.R',c('lrs_candidates','lrs_select_scores'))
load_functions('parameters.R',c('acc_parameters','acc_memo','acc_predict'))
load_functions('balanced.R',c('bc_parts','bc_fold'))
load_functions('stages.R',c('prefix42','domains42','folds42'))
load_functions('effective.R',c('penalty_floor42','penalty_domains42'))
load_functions('v34.R',c('fold30','screen30','grid30','pick30','stage30','segment_fit32','predict32','regime_cv32','select30','final32','auditstage2_32','auditselection30'))
load_functions('r06.R','reference_cv')
# Read the literal frozen R06 grid, not the historical v34 default grid.
for(e in parse(file.path(root,'sources/r06.R')))if(is.call(e)&&identical(e[[1]],as.name('<-'))&&identical(e[[2]],as.name('candidates_new')))eval(e,envir=.GlobalEnv)
stopifnot(identical(candidates_new,c(1.75,1.8,1.85,1.9,1.95,2,2.05,2.1,2.15,2.2,2.25,2.3)))
regime_cv32<-reference_cv
# Only update the audit's old grid assertion; all selection code stays original.
replace_expr<-function(x,old,new){if(identical(x,old))return(new);if(is.call(x))for(i in seq_along(x))if(!identical(x[[i]],quote(expr=)))x[i]<-list(replace_expr(x[[i]],old,new));x}
body(auditselection30)<-replace_expr(body(auditselection30),quote(seq(.25,3,.25)),quote(candidates_new))
load_functions('generator.R',c('codex_assert','codex_config','codex_gaussian_correlated','codex_generate'))
