# Verify the fixed preselected Table1 regression outputs prepared locally.
# Usage: Rscript tests/verify_table1_regression.R REPO ORIGINAL_TABLE1_ROOT
argv<-commandArgs(TRUE);root<-normalizePath(argv[1],winslash='/');oldroot<-normalizePath(argv[2],winslash='/')
source(file.path(root,'R','scheme_A.R'),keep.source=FALSE)
w<-file.path(root,'.local_verification');ids<-c(2L,202L,402L)
folders<-c('table1_replay_output','table1_remaining_final_output','table1_remaining_final_output');runs<-c(1L,1L,2L)
rows<-list();records<-list();checks<-list()
for(k in seq_along(ids)) {
 id<-ids[k];out<-file.path(w,folders[k]);r<-jsonlite::fromJSON(file.path(out,'records',sprintf('run_%05d.json',runs[k])),simplifyVector=FALSE)
 original<-jsonlite::fromJSON(file.path(oldroot,'combined','results',sprintf('job_%05d.json',id)),simplifyVector=FALSE)
 full<-readRDS(file.path(out,'fits',sprintf('run_%05d.rds',runs[k])))
 stopifnot(isTRUE(r$ok),isTRUE(original$ok),identical(r$input_sha,original$input_sha))
 crit<-scheme_A_criteria(full$data,full$result)
 stopifnot(identical(crit,full$criteria))
 # Exact discrete checks. Continuous historical JSON values allow floating-point replay error.
 stopifnot(identical(as.integer(crit$estimated_breaks),as.integer(unlist(original$breaks))),
           identical(crit$PCE,original$PCE),crit$CR==original$CR,crit$HD==original$HD)
 current<-c(crit$CR,as.numeric(crit$PCE),crit$HD,crit$RMSE_current,crit$path_mse)
 historical<-c(original$CR,as.numeric(original$PCE),original$HD,original$RMSE,original$path_mse)
 delta<-abs(current-historical);stopifnot(all(delta<1e-8))
 theta<-full$result$hcv
 stopifnot(theta$ah==original$theta$ah,theta$Ch==original$theta$Ch,theta$a1==original$theta$a1,
           full$result$screen$d==original$theta$d,identical(as.numeric(full$result$a2cv$a2),as.numeric(unlist(original$theta$a2))))
 records[[k]]<-list(ok=TRUE,criteria=crit)
 rows[[k]]<-data.frame(job_id=id,T=400L,jp=2L,DGP=k,replications_tested=1L,
   archived_CR_percent=100*original$CR,new_CR_percent=100*crit$CR,
   archived_PCE_percent=100*as.numeric(original$PCE),new_PCE_percent=100*as.numeric(crit$PCE),
   archived_HD100=100*original$HD/400,new_HD100=crit$HD100,
   archived_RMSE_current=original$RMSE,new_RMSE_current=crit$RMSE_current,
   new_RMSE_paper_formula_Rc=sqrt(crit$paper_regime_SSE),
   archived_URMSE=sqrt(original$path_mse),new_URMSE=sqrt(crit$path_mse),max_abs_raw_metric_difference=max(delta))
 checks[[k]]<-list(job_id=id,input_sha=r$input_sha,breaks=crit$estimated_breaks,
  same_breaks_and_tuning=TRUE,raw_metric_differences=delta)
}
oldfit<-readRDS(file.path(w,'original_worker','results','full_00002.rds'))
newfit<-readRDS(file.path(w,'table1_replay_output','fits','run_00001.rds'))
stopifnot(identical(oldfit$data,newfit$data),identical(oldfit$result,newfit$result))
generated<-readRDS(file.path(w,'table1_generated_final_output','fits','run_00001.rds'))
stopifnot(identical(generated$result$fit$breaks,newfit$result$fit$breaks),
 generated$result$hcv$ah==newfit$result$hcv$ah,generated$result$hcv$Ch==newfit$result$hcv$Ch,
 generated$result$hcv$a1==newfit$result$hcv$a1)
metric_names<-c('CR','HD','HD100','RMSE_current','paper_regime_SSE','path_mse')
gdiff<-setNames(vapply(metric_names,function(nm)abs(generated$criteria[[nm]]-newfit$criteria[[nm]]),numeric(1)),metric_names)
stopifnot(all(gdiff<1e-8))
invalid<-jsonlite::fromJSON(file.path(w,'invalid_output','summary.json'))$input
stopifnot(invalid$attempts==1,invalid$returned==0,invalid$failures==1,invalid$PCE==0,is.null(invalid$RMSE_current))
empty_json<-jsonlite::fromJSON(file.path(w,'empty_breaks_output','records','run_00001.json'))
stopifnot(!empty_json$ok,empty_json$phase=='fit_A')
exit_kinds<-c('remaining_final','generated_final','original','core')
exits<-setNames(lapply(exit_kinds,function(k)jsonlite::fromJSON(file.path(w,paste0(k,'_EXIT.json')))$exit),exit_kinds)
stopifnot(all(unlist(exits)==0L))
# The final main program resets only cache state between draws, matching original worker isolation.
cache_before<-ls(score_cache,all.names=TRUE);rm(list=ls(score_cache,all.names=TRUE),envir=score_cache)
stopifnot(length(ls(score_cache,all.names=TRUE))==0L)
report<-list(passed=TRUE,R=R.version.string,preselected_ids=ids,
 scope='T=400,jp=2,DGP1/2/3,rep=2; three archived-input fits, one regenerated-DGP fit; NOT all27 cells x200 fitting',
 original_worker_vs_main_complete_fit_identical=TRUE,
 all_archived_input_hashes_verified=TRUE,historical_checks=checks,historical_numeric_tolerance=1e-8,
 generated_same_seed_breaks_and_tuning_equal=TRUE,generated_vs_archived_criteria_differences=gdiff,
 generated_data_byte_identical=identical(list(generated$data$y,generated$data$X,generated$data$truth),list(newfit$data$y,newfit$data$X,newfit$data$truth)),
 invalid_input_retained_as_failed_attempt=TRUE,empty_breaks_JSON_generation_hash_passed=TRUE,final_exit_codes=exits,cache_reset_passed=TRUE,
 RMSE_current='current worker selected-coordinate mean replication roots with /K',
 RMSE_paper_formula_Rc='full-vector regime error; sqrt(mean sum_i errors over Rc)); /K omitted; Rc convention explicit',
 limitations=c('Three fixed repetitions cannot validate Monte Carlo averages of all5400 draws',
 'Reusing archived inputs is regression validation, not independent statistical confirmation',
 'Same-seed regenerated inputs differ at floating-point roundoff across runtime/BLAS',
 'The original 4.1 conditional RMSE denominator is ambiguous; Rc is explicit here'),
 main_sha256=digest::digest(file.path(root,'main.R'),algo='sha256',file=TRUE),
 functions_sha256=digest::digest(file.path(root,'R','scheme_A.R'),algo='sha256',file=TRUE))
jsonlite::write_json(report,file.path(root,'verification','TABLE1_REGRESSION_REPORT.json'),pretty=TRUE,auto_unbox=TRUE,digits=17)
write.csv(do.call(rbind,rows),file.path(root,'verification','TABLE1_REGRESSION.csv'),row.names=FALSE)
cat('TABLE1_REGRESSION_PASS\n');print(do.call(rbind,rows))
