invisible(Sys.setlocale("LC_CTYPE","English_United States.utf8"))
here<-"SICS/review_code/development/Major06_dgrid_20261010"
out<-"SICS/review_code/results/Major06_dgrid_20261010"
source(file.path(here,"frozen_functions.R"))
sel<-list(T=500L,d=12L);ds<-as.integer(floor(c(2,3,4)*log(sel$T)))
worker<-as.integer(commandArgs(TRUE)[1]);rho<-c(0,.5,.9,.95)[worker]
hashes<-vapply(c("frozen_functions.R","confirm.R"),function(f)digest::digest(file=file.path(if(f=="selection.rds")out else here,f),algo="sha256"),character(1))
for(kind in c("Background","Surrogate")) {
 id<-paste(kind,rho,sep="_")
 cfg<-codex_config(T=sel$T,pz=40L,pw=40L,rF=6L,d=sel$d,
 scenario=if(kind=="Surrogate")"surrogate" else "baseline",
 rho=if(kind=="Background")rho else 0,surrogate_rho=if(kind=="Surrogate")rho else 0)
 for(batch in 1:10) {
  dest<-file.path(out,sprintf("confirm_%s_batch%02d.rds",id,batch))
  if(file.exists(dest)){stopifnot(identical(readRDS(dest)$hashes,hashes));next}
  records<-lapply(((batch-1)*20+1):(batch*20),function(r) {
   dat<-codex_generate(cfg,2026190000L+r)
   points<-c(1L,cfg$breaks,cfg$T+1L)
   expected<-c(1,.5,1)[findInterval(1:cfg$T,points)]
   stopifnot(identical(dat$truth[,9],expected),length(dat$support)==12)
   cc<-vapply(1:80,function(i)stats::cancor(dat$X[,-i,drop=FALSE],matrix(dat$y,ncol=1))$cor[1]^2,numeric(1))
   selected<-sort(order(cc,1:80)[seq_len(sel$d)])
   audit<-codex_sics(dat$y,dat$X,sel$d);err<-max(abs(cc-audit$cc))
   stopifnot(err<1e-9,identical(selected,audit$selected))
   choices<-lapply(ds,function(d)sort(order(cc,1:80)[seq_len(d)]))
   for(j in seq_along(ds))stopifnot(identical(choices[[j]],codex_sics(dat$y,dat$X,ds[j])$selected))
   list(seed=dat$seed,cc=cc,selected=choices,target=vapply(choices,function(s)as.integer(9L%in%s),integer(1)),
    max_difference=err,target_path=unique(dat$truth[,9]),
    data_hash=digest::digest(list(dat$X,dat$y,dat$truth),algo="sha256"))
  })
  saveRDS(list(configuration=cfg,selection=sel,hashes=hashes,records=records),dest)
  cat(id,batch*20,"/200\n");flush.console()
 }
}
cat("CONFIRMATION COMPLETE",worker,"\n")
