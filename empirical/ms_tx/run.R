# Fresh MS/TX selection and intercept prediction on the prepared FRED calendar.
# From repo root: Rscript --vanilla empirical/ms_tx/run.R PANEL OUTPUT [JOB_IDS] [METHODS]
args<-commandArgs(TRUE);stopifnot(length(args)%in%c(2L,3L,4L))
root<-normalizePath('empirical/ms_tx')
source(file.path(root,'calendar_core.R'));source(file.path(root,'tx_calendar_core.R'))
source(file.path(root,'identifiable_ols.R'))
data<-read_calendar(args[1])
origins<-seq(as.Date('1990-01-01'),as.Date('2023-12-01'),by='month');stopifnot(length(origins)==408L)
ids<-if(length(args)>=3L)as.integer(strsplit(args[3],',',fixed=TRUE)[[1]])else seq_len(1224L)
methods<-if(length(args)>=4L)strsplit(args[4],',',fixed=TRUE)[[1]]else c('MS','TX')
stopifnot(length(ids)>0L,all(ids%in%seq_len(1224L)),!anyDuplicated(ids),length(methods)>0L,all(methods%in%c('MS','TX')),!anyDuplicated(methods))
run<-function(i,method){
 h<-(i-1L)%/%408L+1L;j<-(i-1L)%%408L+1L;origin<-origins[j]
 target<-seq(origin,by='month',length.out=h)[h]
 seed<-as.integer((if(method=='TX')2026111100 else 2026121100)+1000L*h+j+h-2L)
 p<-make_pairs(data,as.character(target),h);assert_information_set(p)
 INTERCEPT<<-FALSE
 a<-if(method=='MS')run_ms(p,seed)else run_tx(p,seed,NULL)
 if(!identical(a$status,'computed'))stop(method,' failed at ',origin,', h=',h,': ',a$status)
 ix<-if(method=='TX')a$regime$indices else seq_along(p$y)
 INTERCEPT<<-TRUE
 f<-post_ols(p$x[ix,,drop=FALSE],p$y[ix],p$xp,a$support)
 data.frame(method=method,rolling_origin=as.character(origin),h=h,target=as.character(target),
            actual=p$actual,prediction=f$prediction,seed=seed,support_size=length(a$support),
            breaks=if(method=='TX')paste(a$agl$breaks,collapse=';')else '')
}
out<-do.call(rbind,lapply(methods,function(m)do.call(rbind,lapply(ids,function(i){
 a<-run(i,m);cat('completed',m,i,'\n');flush.console();a
}))))
dir.create(dirname(args[2]),recursive=TRUE,showWarnings=FALSE)
write.csv(out,args[2],row.names=FALSE)
