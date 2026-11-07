#!/usr/bin/env Rscript
# Main program: complete DGP -> frozen Scheme A -> replication criteria -> summary.
argv <- commandArgs(TRUE)
filearg <- grep('^--file=',commandArgs(FALSE),value=TRUE)
root <- dirname(normalizePath(sub('^--file=','',filearg[1]),winslash='/',mustWork=TRUE))
source(file.path(root,'R','scheme_A.R'),keep.source=FALSE)
opts <- list(); i<-1L
while(i<=length(argv)) {
  key<-argv[i]
  if(key=='--save-fits'){opts$save_fits<-TRUE;i<-i+1L;next}
  if(!key%in%c('--config','--input','--table1-ids','--out')||i==length(argv))stop('Usage: Rscript main.R (--config CONFIG.json | --input DATA.rds | --table1-ids 1,2) --out NEW_DIRECTORY [--save-fits]')
  opts[[sub('^--','',key)]]<-argv[i+1L];i<-i+2L
}
stopifnot(sum(c(!is.null(opts$config),!is.null(opts$input),!is.null(opts[['table1-ids']])))==1L,
          !is.null(opts$out),nzchar(opts$out),!dir.exists(opts$out),!file.exists(opts$out))
if(!is.null(opts$config)) {
  config_path<-normalizePath(opts$config,winslash='/',mustWork=TRUE)
  spec<-jsonlite::fromJSON(config_path,simplifyVector=FALSE)
  experiments<-spec$experiments
  stopifnot(is.list(experiments),length(experiments)>0L)
  config_base<-dirname(config_path)
} else if(!is.null(opts$input)) {
  experiments<-list(list(label='input',input_rds=normalizePath(opts$input,winslash='/',mustWork=TRUE)))
  config_base<-getwd()
} else {
  ids<-as.integer(strsplit(opts[['table1-ids']],',',fixed=TRUE)[[1]])
  jobs<-scheme_A_table1_jobs();stopifnot(length(ids)>0L,!anyNA(ids),!anyDuplicated(ids),all(ids%in%jobs$id))
  experiments<-lapply(ids,function(id){j<-jobs[jobs$id==id,];list(label=sprintf('T%d_jp%d_DGP%d',j$T,j$jp,j$dgp),
    dgp=scheme_A_table1_config(j),seeds=j$seed,table1_positive_half=TRUE,table1_job=as.list(j))})
  config_base<-getwd()
}
# Input manifest may group multiple seeds of one DGP. No mixing across labels.
stopifnot(all(vapply(experiments,function(e)is.character(e$label)&&length(e$label)==1L&&nzchar(e$label),logical(1))))
for(e in experiments) {
  stopifnot(xor(!is.null(e$input_rds),!is.null(e$dgp)))
  if(!is.null(e$dgp)) {
    seeds<-as.numeric(unlist(e$seeds));stopifnot(length(seeds)>0L,all(is.finite(seeds)),
      all(seeds==as.integer(seeds)),!anyDuplicated(seeds))
  }
}
# A repeated label must describe the same DGP; archived input groups require their
# explicit label and are grouped only as requested in the input manifest.
labels<-vapply(experiments,`[[`,character(1),'label')
for(label in unique(labels)) {
  group<-experiments[labels==label]
  signatures<-vapply(group,function(e)digest::digest(list(e$dgp,e$table1_positive_half),algo='sha256'),character(1))
  stopifnot(length(unique(signatures))==1L)
}
out<-opts$out;stopifnot(dir.create(out,recursive=TRUE));dir.create(file.path(out,'records'))
if(isTRUE(opts$save_fits))dir.create(file.path(out,'fits'))
jsonlite::write_json(list(experiments=experiments,R=R.version.string,session=capture.output(sessionInfo())),
  file.path(out,'RUN_CONFIG.json'),pretty=TRUE,auto_unbox=TRUE,digits=17)
records<-list();run_id<-0L
for(e in experiments) {
  seeds<-if(!is.null(e$dgp))as.numeric(unlist(e$seeds))else NA_real_
  for(seed in seeds) {
    run_id<-run_id+1L
    # Original workers start with a fresh cache for every draw.
    rm(list=ls(score_cache,all.names=TRUE),envir=score_cache)
    ans<-tryCatch({
      if(!is.null(e$dgp)) {
        dgp<-lapply(e$dgp,function(x)if(is.list(x))unlist(x)else x)
        # Preserve an explicitly empty JSON breakpoint array as integer(0).
        if('breaks'%in%names(e$dgp))dgp$breaks<-as.integer(unlist(e$dgp$breaks))
        cfg<-do.call(codex_config,dgp)
        dat<-scheme_A_generate(cfg,seed,isTRUE(e$table1_positive_half))
      } else {
        path<-e$input_rds
        if(!grepl('^([A-Za-z]:|/|\\\\)',path))path<-file.path(config_base,path)
        dat<-readRDS(path)
      }
      if(!is.null(e$expected_input_sha))stopifnot(identical(digest::digest(list(dat$y,dat$X,dat$truth),algo='sha256'),e$expected_input_sha))
      scheme_A_run(dat)
    },error=function(err)list(ok=FALSE,phase='input/generation',error=conditionMessage(err),criteria=list(PCE=FALSE)))
    if(isTRUE(ans$ok)&&isTRUE(opts$save_fits))saveRDS(list(data=dat,result=ans$result,criteria=ans$criteria),file.path(out,'fits',sprintf('run_%05d.rds',run_id)))
    ans$result<-NULL;ans$run_id<-run_id;ans$label<-e$label;ans$seed<-seed
    if(!is.null(e$table1_job))ans$table1_job<-e$table1_job
    records[[run_id]]<-ans
    jsonlite::write_json(scheme_A_json_safe(ans),file.path(out,'records',sprintf('run_%05d.json',run_id)),pretty=TRUE,auto_unbox=TRUE,digits=17,na='null')
    cat('run',run_id,e$label,if(isTRUE(ans$ok))'OK'else paste('FAILED',ans$error),'\n')
  }
}
summaries<-lapply(unique(labels),function(label)scheme_A_summarize(records[vapply(records,function(r)r$label==label,logical(1))]))
names(summaries)<-unique(labels)
jsonlite::write_json(scheme_A_json_safe(summaries),file.path(out,'summary.json'),pretty=TRUE,auto_unbox=TRUE,digits=17,na='null')
jsonlite::write_json(scheme_A_json_safe(records),file.path(out,'per_replication.json'),pretty=TRUE,auto_unbox=TRUE,digits=17,na='null')
# CSV keeps Inf as Inf and undefined values as NA. Every attempted draw remains.
rows<-lapply(seq_along(summaries),function(i)c(list(label=names(summaries)[i]),summaries[[i]]))
write.csv(do.call(rbind,lapply(rows,as.data.frame)),file.path(out,'criteria.csv'),row.names=FALSE,na='NA')
cat('Saved criteria and denominators:',normalizePath(out,winslash='/'),'\n')
cat('Failures:',sum(!vapply(records,function(r)isTRUE(r$ok),logical(1))),'of',length(records),'attempts\n')
