args<-commandArgs(TRUE);base<-args[1];source(file.path(base,'joint_core.R'))
id<-as.integer(args[2]);jobs<-fromJSON(file.path(base,'JOBS.json'));job<-jobs[jobs$id==id,];stopifnot(nrow(job)==1L,job$comment==10L)
freeze<-fromJSON(file.path(base,'FREEZE.json'));for(nm in names(freeze))stopifnot(digest::digest(file=file.path(base,nm),algo='sha256')==freeze[[nm]])
dest<-file.path(base,'results',sprintf('job_%05d.json',id));stopifnot(!file.exists(dest));phase<-'input';started<-Sys.time();partial<-NULL
ans<-tryCatch(withCallingHandlers({
 dat<-readRDS(file.path(base,'inputs',sprintf('input_%05d.rds',id)));expected<-fromJSON(file.path(base,'EXPECTED_INPUT_SHA.json'))
 sha<-digest::digest(list(dat$y,dat$X,dat$truth),algo='sha256');stopifnot(sha==expected[[as.character(id)]])
 n<-length(dat$y);p<-ncol(dat$X);K<-length(dat$breaks)+1L
 stopifnot(n==600L,p==40L,dat$seed==job$seed,dat$configuration$endogeneity==job$rho,identical(as.integer(dat$breaks),c(201L,401L)),length(dat$support)==12L)
 stopifnot(identical(as.numeric(dat$truth[,9]),c(rep(.5,200L),rep(1,200L),rep(.5,200L))))
 phase<-'joint1SE';z<-fit_A(dat);fit<-z$fit;bp<-fit$breaks;pt<-c(1L,bp,n+1L);truthpt<-c(1L,dat$breaks,n+1L)
 path<-matrix(0,n,p);inc<-matrix(FALSE,n,p)
 for(k in seq_along(fit$regimes)){r<-fit$regimes[[k]];ix<-pt[k]:(pt[k+1]-1L);if(length(r$selected)){path[ix,r$selected]<-matrix(r$fit$beta,length(ix),length(r$selected),byrow=TRUE);inc[ix,r$selected]<-TRUE}}
 mse<-mean(rowSums((path-dat$truth)^2));correct<-length(bp)==length(dat$breaks)
 err<-if(correct)vapply(seq_along(fit$regimes),function(k){r<-fit$regimes[[k]];sum((r$fit$beta-dat$truth[truthpt[k],r$selected])^2)},numeric(1))else numeric()
 hd<-if(length(bp)){dd<-abs(outer(bp,dat$breaks,'-'));max(apply(dd,1,min),apply(dd,2,min))}else Inf
 union<-sort(unique(unlist(lapply(fit$regimes,`[[`,'selected'))));truth<-dat$truth!=0;fp<-rowSums(inc&!truth);fn<-rowSums(!inc&truth)
 phase<-'output';saveRDS(list(job=job,data=dat,result=z),file.path(base,'results',sprintf('full_%05d.rds',id)),compress=TRUE)
 h<-z$hcv
 list(ok=TRUE,job=job,input_sha=sha,independent_IC1_verified=TRUE,screen=z$path$selected,truth_support=dat$support,truth_breaks=dat$breaks,truth_beta=dat$truth[truthpt[-length(truthpt)],,drop=FALSE],breaks=bp,before=z$before,IC1=z$IC1,regimes=fit$regimes,CR=length(intersect(z$path$selected,dat$support))/length(dat$support),PCE=correct,HD=if(is.finite(hd))hd else NULL,HD100=if(is.finite(hd))100*hd/n else NULL,HD_infinite=!is.finite(hd),RMSE=if(correct)sqrt(sum(err)/K)else NULL,path_mse=mse,full_path_rmse=sqrt(mse),final_union_ssp=all(dat$support%in%union),final_union_size=length(union),final_esr_time=mean(rowSums(inc!=truth)==0),final_fp=mean(fp),final_fdp=mean(fp/pmax(1,rowSums(inc))),final_fn=mean(fn),theta=list(d=z$screen$d,ah=h$ah,Ch=h$Ch,a1=h$a1,a2=z$a2cv$a2),rho=z$rho,ratio=z$ratio,scan=z$path$order,candidate_fold_errors=sum(nzchar(h$errors)))
},error=function(e){partial<<-lapply(sys.frames(),function(fr){ns<-intersect(c('phase','L','Q','errors','grid','screens','ds','hc','d','a2cv','SSE','counts','details','prefix','bp','bp0','rss'),ls(fr,all.names=TRUE));v<-lapply(ns,function(k)get(k,fr,inherits=FALSE));names(v)<-ns;v})}),error=function(e){saveRDS(list(error=conditionMessage(e),partial=partial),file.path(base,'results',sprintf('failure_%05d.rds',id)));list(ok=FALSE,job=job,phase=phase,error=conditionMessage(e),input_sha=if(exists('sha'))sha else NULL)})
ans$elapsed<-as.numeric(difftime(Sys.time(),started,units='secs'));write_json(ans,paste0(dest,'.tmp'),digits=17,pretty=TRUE,auto_unbox=TRUE,na='null');stopifnot(file.rename(paste0(dest,'.tmp'),dest));cat(id,ans$ok,ans$elapsed,'\n')
