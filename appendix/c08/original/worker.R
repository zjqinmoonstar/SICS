args<-commandArgs(TRUE);base<-args[1];source(file.path(base,'joint_core.R'))
stopifnot(length(args)%in%3:4);inputs<-args[3];out<-if(length(args)==4L)args[4]else file.path(base,'results');dir.create(out,recursive=TRUE,showWarnings=FALSE);jobid<-as.integer(args[2]);jobs<-fromJSON(file.path(base,'..','normalized','JOBS.json'));job<-jobs[jobs$id==jobid,];stopifnot(nrow(job)==1)
dest<-file.path(out,sprintf('job_%05d.json',jobid));stopifnot(!file.exists(dest));started<-Sys.time();phase<-'input'
ans<-tryCatch({
 input<-readRDS(file.path(inputs,sprintf('full_%05d.rds',jobid)));dat<-input$data
 stopifnot(length(dat$y)==500L,ncol(dat$X)==60L,identical(dat$breaks,c(167L,334L)))
 input_sha<-digest::digest(list(y=dat$y,X=dat$X,truth=dat$truth),algo='sha256')
 expected<-fromJSON(file.path(base,'..','normalized','EXPECTED_INPUT_SHA.json'));if(is.null(input$sha)){stopifnot(input_sha==expected[[as.character(jobid)]])}else{stopifnot(input$sha==input_sha,input$id==jobid)};phase<-'joint_CV_exploration';z<-fit_A(dat);fit<-z$fit;n<-length(dat$y);p<-ncol(dat$X);pt<-c(1L,fit$breaks,n+1L)
 path<-matrix(0,n,p)
 for(k in seq_along(fit$regimes)){r<-fit$regimes[[k]];b<-numeric(p);b[r$selected]<-r$fit$beta;path[pt[k]:(pt[k+1]-1L),]<-matrix(b,pt[k+1]-pt[k],p,byrow=TRUE)}
 mse<-mean(rowSums((path-dat$truth)^2));hd<-if(length(fit$breaks))max(apply(abs(outer(fit$breaks,dat$breaks,'-')),1,min),apply(abs(outer(fit$breaks,dat$breaks,'-')),2,min))else Inf
 phase<-'save';saveRDS(list(job=job,data=dat,result=z),file.path(out,sprintf('full_%05d.rds',jobid)),compress=TRUE)
 cv<-list(d=list(candidates=z$screen$candidates,scores=z$screen$scores,selected=z$screen$selected),h=list(grid=z$hcv$grid,loss=z$hcv$loss,scores=z$hcv$scores,selected=z$hcv$selected),a1=z$a1cv,a2=lapply(z$a2cv$details,function(q)list(loss=q$loss,selected=q$choice$selected)))
 write_json(cv,file.path(out,sprintf('cv_%05d.json',jobid)),digits=17,auto_unbox=TRUE,na='null')
 list(ok=TRUE,job=job,reference_match=identical(input_sha,expected[[as.character(jobid)]]),input_sha=input_sha,pair_checks=TRUE,breaks=fit$breaks,before=z$before,IC1=z$IC1,regimes=fit$regimes,truth_beta=dat$truth[c(1,167,334),],truth_breaks=dat$breaks,PCE=length(fit$breaks)==2L,HD=if(is.finite(hd))hd else NULL,HD_infinite=!is.finite(hd),path_mse=mse,theta=list(d=z$screen$d,ah=z$hcv$ah,Ch=z$hcv$Ch,a1=z$a1cv$a1,a2=z$a2cv$a2),rho=z$rho,ratios=z$ratio,scan=z$path$order)
},error=function(e){if(exists('dat'))saveRDS(list(job=job,data=dat,phase=phase,error=conditionMessage(e)),file.path(out,sprintf('failed_%05d.rds',jobid)));list(ok=FALSE,job=job,phase=phase,error=conditionMessage(e))})
ans$elapsed<-as.numeric(difftime(Sys.time(),started,units='secs'));write_json(ans,paste0(dest,'.tmp'),digits=17,auto_unbox=TRUE,na='null');stopifnot(file.rename(paste0(dest,'.tmp'),dest));cat(jobid,ans$ok,ans$elapsed,'\n')
