argv<-commandArgs(TRUE);root<-normalizePath(argv[1],winslash='/');original_root<-normalizePath(argv[2],winslash='/')
source(file.path(root,'R','scheme_A.R'),keep.source=FALSE)
gen<-new.env(parent=globalenv());sys.source(file.path(original_root,'A_frozen_20261103','generator.R'),gen,keep.source=FALSE)
for(nm in c('codex_assert','codex_config','codex_gaussian_correlated','codex_generate')) {
 stopifnot(identical(formals(get(nm)),formals(get(nm,gen))),identical(body(get(nm)),body(get(nm,gen))))
}
jobs<-scheme_A_table1_jobs();oldjobs<-jsonlite::fromJSON(file.path(original_root,'Major15_TABLE1_JOINT_handoff_20261103','package','JOBS.json'))
stopifnot(identical(jobs,oldjobs));checked<-integer()
for(id in seq(1L,5400L,by=200L)) {
 job<-jobs[id,];T<-job$T;pz<-as.integer(floor((job$jp+1)*T^.45)+1L);rf<-as.integer(floor((job$jp+3)*log(T))+1L);K<-job$dgp+2L
 truth_breaks<-as.integer(floor(T*(1:(K-1))/K))+1L
 dat<-gen$codex_generate(gen$codex_config(T=T,pz=pz,pw=pz,rF=rf,breaks=truth_breaks),job$seed)
 target<-floor(2*pz/5)+1L;seg<-findInterval(1:T,dat$breaks)+1L;before<-rep(c(-.5,1),length.out=K)[seg];after<-rep(c(.5,1),length.out=K)[seg]
 stopifnot(identical(as.numeric(dat$truth[,target]),before));dat$y<-dat$y+dat$X[,target]*(after-before);dat$truth[,target]<-after
 modern<-scheme_A_generate(scheme_A_table1_config(job),job$seed,TRUE)
 stopifnot(identical(dat,modern));scheme_A_validate_data(modern);checked<-c(checked,id)
}
# Hand-computed cases deliberately expose omitted-coordinate RMSE and empty HD.
truth<-rbind(matrix(c(1,1),50,2,byrow=TRUE),matrix(c(2,2),50,2,byrow=TRUE))
dat<-list(y=rep(0,100),X=matrix(0,100,2),truth=truth,breaks=51L,support=1:2)
r1<-list(path=list(selected=1L),fit=list(breaks=51L,regimes=list(list(selected=1L,fit=list(beta=1)),list(selected=1L,fit=list(beta=2)))))
r2<-list(path=list(selected=1L),fit=list(breaks=integer(),regimes=list(list(selected=1L,fit=list(beta=1)))))
c1<-scheme_A_criteria(dat,r1);c2<-scheme_A_criteria(dat,r2)
stopifnot(c1$CR==.5,c1$PCE,c1$HD==0,c1$RMSE_current==0,c1$paper_regime_SSE==5,c1$path_mse==2.5,
 !c2$PCE,is.infinite(c2$HD),is.na(c2$RMSE_current),c2$path_mse==3)
s<-scheme_A_summarize(list(list(ok=TRUE,criteria=c1),list(ok=TRUE,criteria=c2),list(ok=FALSE,criteria=list(PCE=FALSE))))
stopifnot(s$attempts==3,s$returned==2,s$failures==1,s$CR==.5,s$PCE==1/3,is.infinite(s$HD),s$HD_inf==1,
 s$HD_finite_n==1,s$RMSE_current==0,s$RMSE_paper_formula_Rc==sqrt(5),s$URMSE==sqrt(2.75),s$RMSE_current_denominator==1)
bad<-dat;bad$truth[10,1]<-99;stopifnot(inherits(try(scheme_A_validate_data(bad),silent=TRUE),'try-error'))
zero<-dat;zero$breaks<-integer();zero$truth<-matrix(c(1,1),100,2,byrow=TRUE)
stopifnot(scheme_A_criteria(zero,r2)$HD==0)
failed<-scheme_A_run(bad);stopifnot(!failed$ok,failed$phase=='validate')
# Generation vs archived input: exact identity is checked, never assumed across R/BLAS runtimes.
comparisons<-list()
for(id in c(2L,202L,402L)) {
 j<-jobs[id,];a<-readRDS(file.path(root,'.local_verification','table1_inputs',sprintf('input_%05d.rds',id)))
 b<-scheme_A_generate(scheme_A_table1_config(j),j$seed,TRUE)
 comparisons[[as.character(id)]]<-list(id=id,archived_sha=digest::digest(list(a$y,a$X,a$truth),algo='sha256'),
   regenerated_sha=digest::digest(list(b$y,b$X,b$truth),algo='sha256'),
   exact_data=identical(list(a$y,a$X,a$truth),list(b$y,b$X,b$truth)),max_abs_y=max(abs(a$y-b$y)),max_abs_X=max(abs(a$X-b$X)),max_abs_truth=max(abs(a$truth-b$truth)))
}
jsonlite::write_json(list(passed=TRUE,original_generator_functions_identical=TRUE,jobs_5400_identical=TRUE,
 generation_27_cells_identical_same_runtime=checked,criteria_hand_cases_passed=TRUE,
 no_break_extension_passed=TRUE,invalid_truth_failure_retained=TRUE,archived_vs_regenerated=comparisons),
 file.path(root,'verification','DRIVER_STATIC_REPORT.json'),pretty=TRUE,auto_unbox=TRUE,digits=17)
# Full, explicit example uses the same seed as the fixed replay regression.
j<-jobs[2,];example<-list(experiments=list(list(label='T400_jp2_DGP1',dgp=scheme_A_table1_config(j),seeds=list(j$seed),table1_positive_half=TRUE)))
jsonlite::write_json(example,file.path(root,'examples','table1_cell1.json'),pretty=TRUE,auto_unbox=TRUE,digits=17)
cat('DRIVER_STATIC_PASS: 27 DGP cells, 5400 jobs, criteria and failure semantics\n')
