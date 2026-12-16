# Fresh fit of all reported Ours forecasts, starting from the prepared FRED calendar.
# From repo root: Rscript --vanilla empirical/ours/eta075/run.R PANEL OUTPUT [JOB_IDS]
args<-commandArgs(TRUE)
stopifnot(length(args)%in%c(2L,3L))
root<-normalizePath('empirical/ours')
snap<-file.path(root,'base');base<-file.path(snap,'ours_drop17_branch')
INCLUDE_INTERCEPT<-FALSE
source(file.path(snap,'calendar_core.R'));source(file.path(base,'drop17_pairs.R'))
source(file.path(base,'ours_adapter.R'));source(file.path(root,'no_ic1','joint_core_noIC1.R'))
source(file.path(root,'forecast.R'))
data<-read_calendar(args[1])
origins<-seq(as.Date('1990-01-01'),as.Date('2023-12-01'),by='month')
# Number of forecast origins in the reporting period; no minimum regime length is imposed here.
n_origins<-length(origins)
n_jobs<-3L*n_origins
ids<-if(length(args)==3L)as.integer(strsplit(args[3],',',fixed=TRUE)[[1]])else seq_len(n_jobs)
stopifnot(length(ids)>0L,all(ids%in%seq_len(n_jobs)),!anyDuplicated(ids))
run<-function(i){
 h<-(i-1L)%/%n_origins+1L;j<-(i-1L)%%n_origins+1L;origin<-origins[j]
 target<-seq(origin,by='month',length.out=h)[h]
 # Historical seeds used the month index of the target, relative to Jan 1990.
 seed<-as.integer(2026410000+10000L*h+j+h-2L)
 p<-make_ours_drop17_pairs(data,as.character(target),h);assert_information_set(p)
 RNGkind('Mersenne-Twister','Inversion','Rejection');set.seed(seed)
 d<-screen30(p$y,p$x);theta<-select_joint(p$y,p$x,d)
 path<-make_path(p$y,p$x,d$d,theta$ah,theta$Ch)
 rho<-theta$a1*sqrt(length(p$y))/10
 ratios<-ratio_count(path_rss(p$y,p$x,path),rho)$ratios
 q<-max(c(0L,which(ratios<=.75)))
 bp<-sort(head(path$order,q));w<-latest_regime(p,bp)
 # The historical final fit reset the job seed after selecting the break prefix.
 set.seed(seed)
 pre<-list(breaks=bp,screen=path$selected,actual=list());cv<-reference_cv(p$y,p$x,pre)
 fit<-final32(p$y,p$x,list(prefix=pre,stage3=cv));z<-tail(fit$regimes,1)[[1]]
 stopifnot(identical(as.integer(fit$breaks),as.integer(bp)),z$fit$intercept==0)
 prediction<-forecast(p$x[w$rows,z$selected,drop=FALSE],p$y[w$rows],p$xp[z$selected])$prediction
 data.frame(method='Ours',rolling_origin=as.character(origin),h=h,target=as.character(target),
            actual=p$actual,prediction=prediction,i=i,seed=seed,d=d$d,K=length(path$order),q=q,
            ah=theta$ah,Ch=theta$Ch,a1=theta$a1,a2=tail(cv$a2,1),support_size=length(z$selected))
}
out<-do.call(rbind,lapply(ids,function(i){a<-run(i);cat('completed Ours',i,'\n');flush.console();a}))
dir.create(dirname(args[2]),recursive=TRUE,showWarnings=FALSE)
write.csv(out,args[2],row.names=FALSE)
