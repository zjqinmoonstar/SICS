Sys.setlocale("LC_CTYPE","English_United States.utf8")
here<-dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1]),winslash="/"))
source(file.path(here,"frozen_functions.R"));source(file.path(here,"base_engine.R"));source(file.path(here,"engine.R"))
out<-file.path(here,"../../results/Major04_blockdev2_20260921")
selection<-codex_read_record(file.path(out,"selection.rds"))
confirm_data<-function(seed) {
 a<-codex_generate(codex_config(id="baseline",pz=40L,pw=40L,rF=6L,d=16L),seed)
 b<-codex_generate(codex_config(id="equal_sign_reversal",pz=40L,pw=40L,rF=6L,d=16L,scenario="sign_reversal",breaks=201L),seed)
 short<-blockdev2_data(seed,amplitudes=selection$amplitude)
 dat<-list(design1=a,design2=b,design3=short[[1]],design4=short[[2]])
 stopifnot(all(vapply(dat,function(d)identical(d$X,a$X),logical(1))))
 dat
}
rules<-setNames(list(selection$rule),selection$method)
hashes<-vapply(c("frozen_functions.R","base_engine.R","engine.R","confirm.R","PROTOCOL.md"),function(n)digest::digest(file=file.path(here,n),algo="sha256"),character(1))
mode<-commandArgs(trailingOnly=TRUE)[1]
if(mode=="preflight") {
 dat<-confirm_data(2026080003L);scores<-blockdev2_scores(dat,rules)
 errors<-vapply(seq_along(dat),function(j)max(abs(codex_sics(dat[[j]]$y,dat[[j]]$X,16L)$deletion-scores$pooled[,j])),numeric(1))
 stopifnot(max(errors)<1e-12)
 # Independent single-response reconstruction of every selected-rule window.
 grid<-blockdev2_grid(selection$rule)
 for(j in seq_along(dat)) {
  loss<-vapply(1:nrow(grid),function(g) {
   at<-grid[g,"start"]:(grid[g,"start"]+grid[g,"width"]-1L)
   codex_sics(dat[[j]]$y[at],dat[[j]]$X[at,,drop=FALSE],16L)$deletion
  },numeric(80))
  direct<-apply(loss,1,function(v)mean(sort(v,decreasing=TRUE)[1:selection$rule$k]))
  stopifnot(max(abs(direct-scores[[selection$method]][,j]))<1e-12)
 }
 codex_write_record(file.path(out,"confirmation_preflight.rds"),list(hashes=hashes,selection=selection,seed=2026080003L,maximum_pooled_difference=max(errors),session=capture.output(sessionInfo())))
 cat("CONFIRMATION PREFLIGHT PASS; no confirmation seeds accessed\n")
} else if(mode=="confirm") {
 pre<-codex_read_record(file.path(out,"confirmation_preflight.rds"));stopifnot(identical(pre$hashes,hashes),identical(pre$selection,selection))
 manifest<-list(hashes=hashes,selection=selection,n=1000L,seeds=selection$confirmation_seeds,session=capture.output(sessionInfo()),started_utc=codex_time_utc())
 dest<-file.path(out,"confirmation_manifest.rds")
 if(file.exists(dest))stopifnot(identical(codex_read_record(dest)$hashes,hashes)) else codex_write_record(dest,manifest)
 for(batch in 1:50) {
  reps<-((batch-1L)*20L+1L):(batch*20L);path<-file.path(out,sprintf("confirmation_batch_%02d.rds",batch))
  if(file.exists(path)) {
   old<-codex_read_record(path);stopifnot(identical(old$hashes,hashes),identical(old$replications,reps))
  } else codex_write_record(path,list(hashes=hashes,replications=reps,records=lapply(reps,function(r)blockdev2_replication(2026100000L+r,r,confirm_data,rules))))
  cat("CONFIRMATION committed",max(reps),"/ 1000 replications\n");flush.console()
 }
 cat("CONFIRMATION COMPLETE\n")
} else if(mode!="load")stop("Unknown mode")
