args<-commandArgs(TRUE);base<-args[1];rep<-as.integer(args[2]);library(jsonlite);library(digest)
Sys.setenv(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
out<-file.path(base,'results');dir.create(out,showWarnings=FALSE);dest<-file.path(out,sprintf('%03d.json',rep));stopifnot(!file.exists(dest))
manifest<-fromJSON(file.path(base,'INPUTS.json'),simplifyVector=FALSE);j<-manifest[[rep]];phase<-'input';started<-Sys.time()
ans<-tryCatch({
 for(n in names(h<-fromJSON(file.path(base,'CODE_HASHES.json'))))stopifnot(digest(file=file.path(base,n),algo='sha256')==h[[n]])
 p<-file.path(base,'inputs',sprintf('%03d.rds',rep));stopifnot(digest(file=p,algo='sha256')==j$file_sha256)
 dat<-readRDS(p)[[j$source_field]];stopifnot(digest(dat,algo='sha256')==j$payload_sha256,dat$rep==rep,length(dat$y)==600,ncol(dat$X)==72,identical(as.integer(dat$breaks),c(201L,401L)),identical(as.integer(which(colSums(abs(dat$truth))>0)),c(2L,7L,13L,19L,37L,41L)))
 source(file.path(base,'ratio_only_core.R'));arms<-list();saved<-list()
 for(arm in c('ratio','no_ratio')){
  phase<-arm;RATIO_ENABLED<-arm=='ratio';score_cache<-new.env(parent=emptyenv())
  d<-screen30(dat$y,dat$X);cv<-select_joint(dat$y,dat$X,d)
  pth<-make_path(dat$y,dat$X,d$d,cv$ah,cv$Ch);rss<-path_rss(dat$y,dat$X,pth)
  rc<-if(RATIO_ENABLED)ratio_count(rss,cv$a1*sqrt(600))else list(q=length(pth$order),ratios=numeric())
  fit<-prefix_fit(dat$y,dat$X,pth,rc$q)
  # Independent retained-count and one-SE selection audit, no truth-based selection.
  dd<-rss[-length(rss)]-rss[-1];rho<-cv$a1*sqrt(600)
  rr<-(dd[-1]+rho)/(dd[-length(dd)]+rho);ix<-which(rr<=.5)+1L
  qcheck<-if(RATIO_ENABLED){if(length(ix))max(ix)-1L else length(dd)}else length(pth$order)
  stopifnot(rc$q==qcheck,identical(as.integer(fit$breaks),as.integer(sort(head(pth$order,qcheck)))))
  good<-which(rowSums(is.finite(cv$loss))==ncol(cv$loss));scores<-rowMeans(cv$loss);g<-cv$grid
  best<-good[order(scores[good],g$ah[good],g$Ch[good],g$a1[good])[1]];se<-sd(cv$loss[best,])/sqrt(ncol(cv$loss));eligible<-good[scores[good]<=scores[best]+se]
  choice<-eligible[order(rowMeans(cv$fold_q)[eligible],scores[eligible],g$ah[eligible],g$Ch[eligible],g$a1[eligible])[1]];stopifnot(choice==cv$selected)
  for(k in seq_along(fit$regimes)){pts<-c(1L,fit$breaks,601L);ii<-pts[k]:(pts[k+1]-1L);XX<-cbind(1,dat$X[ii,pth$selected,drop=FALSE]);q<-qr(XX);stopifnot(q$rank==ncol(XX));stopifnot(abs(sum(qr.resid(q,dat$y[ii])^2)-fit$regimes[[k]]$fit$rss)<1e-6+1e-8*fit$regimes[[k]]$fit$rss)}
  arms[[arm]]<-list(m=length(fit$breaks),PCE=length(fit$breaks)==length(dat$breaks),breaks=fit$breaks,d=d$d,ah=cv$ah,Ch=cv$Ch,a1=if(RATIO_ENABLED)cv$a1 else NULL,candidates=length(pth$order),IC1=FALSE,IC2=FALSE,audit_pass=TRUE)
  saved[[arm]]<-list(cv=cv,path=pth,rss=rss,ratio=rc,fit=fit)
 }
 full<-file.path(out,sprintf('%03d.rds',rep));saveRDS(list(rep=rep,input_sha=j$file_sha256,result=saved,summary=arms),paste0(full,'.tmp'));stopifnot(file.rename(paste0(full,'.tmp'),full))
 list(ok=TRUE,rep=rep,arms=arms,input_sha=j$file_sha256,full_sha=digest(file=full,algo='sha256'))
},error=function(e)list(ok=FALSE,rep=rep,phase=phase,error=conditionMessage(e)))
ans$seconds<-as.numeric(difftime(Sys.time(),started,units='secs'));write_json(ans,paste0(dest,'.tmp'),pretty=TRUE,auto_unbox=TRUE,digits=17);stopifnot(file.rename(paste0(dest,'.tmp'),dest));if(!ans$ok)quit(status=1)
