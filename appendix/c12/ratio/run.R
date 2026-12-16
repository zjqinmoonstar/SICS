a<-commandArgs(TRUE)
stopifnot(length(a)%in%2:3,grepl("^[0-9]+$",a[1]))
rep<-as.integer(a[1]);stopifnot(rep%in%1:200)
me<-sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE))
base<-dirname(normalizePath(me,mustWork=TRUE))
out<-a[2];dir.create(out,recursive=TRUE,showWarnings=FALSE)
dest<-file.path(out,sprintf("%03d.json",rep));stopifnot(!file.exists(dest))
Sys.setenv(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1")
source(file.path(base,"design_s.R"))
design<-if(length(a)==3L)a[3] else "blocks"
stopifnot(design%in%c("blocks","paper"))
dat<-if(design=="paper")design_s(rep) else design_blocks(rep)
stopifnot(dat$rep==rep,length(dat$y)==600,ncol(dat$X)==72,identical(as.integer(dat$breaks),c(201L,401L)),identical(as.integer(which(colSums(abs(dat$truth))>0)),if(design=="paper")c(2L,7L,13L,19L,61L,65L) else c(2L,7L,13L,19L,37L,41L)))
source(file.path(base,"ratio_only_core.R"));arms<-list()
 for(arm in c('ratio','no_ratio')){
  RATIO_ENABLED<-arm=='ratio';score_cache<-new.env(parent=emptyenv())
  d<-screen30(dat$y,dat$X);cv<-select_joint(dat$y,dat$X,d)
  pth<-make_path(dat$y,dat$X,d$d,cv$ah,cv$Ch);rss<-path_rss(dat$y,dat$X,pth)
  rc<-if(RATIO_ENABLED)ratio_count(rss,cv$a1*sqrt(600))else list(q=length(pth$order),ratios=numeric())
  fit<-prefix_fit(dat$y,dat$X,pth,rc$q)
  dd<-rss[-length(rss)]-rss[-1];rho<-cv$a1*sqrt(600)
  rr<-(dd[-1]+rho)/(dd[-length(dd)]+rho);ix<-which(rr<=.5)+1L
  qcheck<-if(RATIO_ENABLED){if(length(ix))max(ix)-1L else length(dd)}else length(pth$order)
  stopifnot(rc$q==qcheck,identical(as.integer(fit$breaks),as.integer(sort(head(pth$order,qcheck)))))
  good<-which(rowSums(is.finite(cv$loss))==ncol(cv$loss));scores<-rowMeans(cv$loss);g<-cv$grid
  best<-good[order(scores[good],g$ah[good],g$Ch[good],g$a1[good])[1]];se<-sd(cv$loss[best,])/sqrt(ncol(cv$loss));eligible<-good[scores[good]<=scores[best]+se]
  choice<-eligible[order(rowMeans(cv$fold_q)[eligible],scores[eligible],g$ah[eligible],g$Ch[eligible],g$a1[eligible])[1]];stopifnot(choice==cv$selected)
  for(k in seq_along(fit$regimes)){pts<-c(1L,fit$breaks,601L);ii<-pts[k]:(pts[k+1]-1L);XX<-cbind(1,dat$X[ii,pth$selected,drop=FALSE]);q<-qr(XX);stopifnot(q$rank==ncol(XX));stopifnot(abs(sum(qr.resid(q,dat$y[ii])^2)-fit$regimes[[k]]$fit$rss)<1e-6+1e-8*fit$regimes[[k]]$fit$rss)}
  arms[[arm]]<-list(m=length(fit$breaks),PCE=length(fit$breaks)==length(dat$breaks),breaks=fit$breaks,d=d$d,ah=cv$ah,Ch=cv$Ch,a1=if(RATIO_ENABLED)cv$a1 else NULL,candidates=length(pth$order),IC1=FALSE,IC2=FALSE,audit_pass=TRUE)
 }
ans<-list(ok=TRUE,rep=rep,design=design,arms=arms)
jsonlite::write_json(ans,paste0(dest,".tmp"),pretty=TRUE,auto_unbox=TRUE,digits=17)
stopifnot(file.rename(paste0(dest,".tmp"),dest))
