args<-commandArgs(TRUE);base<-args[1];source(file.path(base,'joint_core.R'))
id<-as.integer(args[2]);jobs<-fromJSON(file.path(base,'JOBS.json'));job<-jobs[jobs$id==id,];stopifnot(nrow(job)==1L)
dest<-file.path(base,'results',sprintf('job_%05d.json',id));stopifnot(!file.exists(dest));phase<-'input';started<-Sys.time()
ans<-tryCatch({
 dat<-readRDS(file.path(base,'inputs',sprintf('input_%05d.rds',id)));expected<-fromJSON(file.path(base,'EXPECTED_INPUT_SHA.json'))
 sha<-digest::digest(list(dat$y,dat$X,dat$truth),algo='sha256');stopifnot(sha==expected[[as.character(id)]])
 n<-length(dat$y);p<-ncol(dat$X);K<-job$dgp+2L;pz<-floor((job$jp+1)*job$T^.45)+1L
 stopifnot(n==job$T,p==2L*pz,identical(as.integer(dat$breaks),as.integer(floor(n*(1:(K-1))/K)+1L)))
 target<-floor(2*pz/5)+1L;stopifnot(identical(as.numeric(dat$truth[,target]),rep(c(.5,1),length.out=K)[findInterval(1:n,dat$breaks)+1L]))
 phase<-'joint1SE';z<-fit_A(dat);fit<-z$fit;bp<-fit$breaks;pt<-c(1L,bp,n+1L);truthpt<-c(1L,dat$breaks,n+1L)
 path<-matrix(0,n,p)
 for(k in seq_along(fit$regimes)){r<-fit$regimes[[k]];if(length(r$selected))path[pt[k]:(pt[k+1]-1L),r$selected]<-matrix(r$fit$beta,pt[k+1]-pt[k],length(r$selected),byrow=TRUE)}
 mse<-mean(rowSums((path-dat$truth)^2));correct<-length(bp)==length(dat$breaks)
 err<-if(correct)vapply(seq_along(fit$regimes),function(k){r<-fit$regimes[[k]];sum((r$fit$beta-dat$truth[truthpt[k],r$selected])^2)},numeric(1))else numeric()
 hd<-if(length(bp)){dd<-abs(outer(bp,dat$breaks,'-'));max(apply(dd,1,min),apply(dd,2,min))}else Inf
 phase<-'output';saveRDS(list(job=job,data=dat,result=z),file.path(base,'results',sprintf('full_%05d.rds',id)),compress=TRUE)
 h<-z$hcv;cv<-list(d=z$screen,joint=list(grid=h$grid,loss=h$loss,fold_q=h$fold_q,errors=h$errors,selected=h$selected,min_loss_index=h$min_loss_index,tolerance=h$tolerance,training_d=h$training_d),a2=lapply(z$a2cv$details,function(q)list(loss=q$loss,selected=q$choice$selected)))
 write_json(cv,file.path(base,'results',sprintf('cv_%05d.json',id)),digits=17,auto_unbox=TRUE,na='null')
 list(ok=TRUE,job=job,input_sha=sha,independent_IC1_verified=TRUE,screen=z$path$selected,truth_support=dat$support,truth_breaks=dat$breaks,truth_beta=dat$truth[truthpt[-length(truthpt)],,drop=FALSE],breaks=bp,before=z$before,IC1=z$IC1,regimes=fit$regimes,CR=length(intersect(z$path$selected,dat$support))/length(dat$support),PCE=correct,HD=if(is.finite(hd))hd else NULL,HD_infinite=!is.finite(hd),RMSE=if(correct)sqrt(sum(err)/K)else NULL,path_mse=mse,theta=list(d=z$screen$d,ah=h$ah,Ch=h$Ch,a1=h$a1,a2=z$a2cv$a2),rho=z$rho,ratio=z$ratio,scan=z$path$order,candidate_fold_errors=sum(nzchar(h$errors)))
},error=function(e){list(ok=FALSE,job=job,phase=phase,error=conditionMessage(e),input_sha=if(exists('sha'))sha else NULL)})
ans$elapsed<-as.numeric(difftime(Sys.time(),started,units='secs'));write_json(ans,paste0(dest,'.tmp'),digits=17,auto_unbox=TRUE,na='null');stopifnot(file.rename(paste0(dest,'.tmp'),dest));cat(id,ans$ok,ans$elapsed,'\n')
