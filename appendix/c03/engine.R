blockdev2_amplitudes <- c(1,1.1,1.2)
blockdev2_rules <- list(
  original_block=list(width=200L,step=100L,k=1L),
  w160_top2=list(width=160L,step=40L,k=2L),
  w140_dense_top3=list(width=140L,step=20L,k=3L),
  w160_dense_top2=list(width=160L,step=20L,k=2L),
  w160_dense_top3=list(width=160L,step=20L,k=3L),
  w160_dense_top4=list(width=160L,step=20L,k=4L),
  w180_dense_top3=list(width=180L,step=20L,k=3L))
blockdev2_data <- function(seed,amplitudes=blockdev2_amplitudes) {
  ans <- list()
  for(width in c(80L,120L)) {
    original <- codex_generate(blockdev_cfg(width),seed)
    for(amplitude in amplitudes) {
      dat <- original
      if(amplitude!=1) {
        dat$y <- original$y+(amplitude-1)*original$truth[,9]*original$X[,9]
        dat$truth[,9] <- amplitude*original$truth[,9]
      }
      ans[[paste(width,amplitude,sep="_")]] <- dat
    }
  }
  stopifnot(all(vapply(ans,function(d)identical(d$X,ans[[1]]$X),logical(1))))
  ans
}
blockdev2_grid <- function(rule) cbind(start=unique(c(seq.int(1L,401L-rule$width,by=rule$step),401L-rule$width)),width=rule$width)
blockdev2_scores <- function(data,rules=blockdev2_rules) {
  X <- data[[1]]$X;Y <- do.call(cbind,lapply(data,function(d)d$y))
  grids <- lapply(rules,blockdev2_grid);windows <- unique(do.call(rbind,grids));cache <- list()
  for(j in 1:nrow(windows)) {
    st<-windows[j,"start"];w<-windows[j,"width"];at<-st:(st+w-1L)
    cache[[paste(st,w,sep="_")]]<-blockdev_loss(X[at,,drop=FALSE],Y[at,,drop=FALSE])
  }
  scores <- list(pooled=blockdev_loss(X,Y))
  for(method in names(rules)) {
    g<-grids[[method]];k<-rules[[method]]$k
    arr<-simplify2array(lapply(1:nrow(g),function(j)cache[[paste(g[j,"start"],g[j,"width"],sep="_")]]))
    scores[[method]]<-apply(arr,c(1,2),function(x)mean(sort(x,decreasing=TRUE)[1:k]))
  }
  scores
}
blockdev2_replication <- function(seed,replication,data_function=blockdev2_data,rules=blockdev2_rules) {
  tryCatch({
    dat<-data_function(seed);scores<-blockdev2_scores(dat,rules)
    selected<-lapply(scores,function(mat)apply(mat,2,function(x)sort(order(-x,1:80)[1:16])))
    rows<-list();n<-0L
    for(j in seq_along(dat))for(method in names(selected)) {
      keep<-selected[[method]][,j];n<-n+1L
      rows[[n]]<-data.frame(replication=replication,seed=seed,case=names(dat)[j],method=method,
        target=as.integer(9L%in%keep),ssp=as.integer(all(dat[[j]]$support%in%keep)))
    }
    list(status="complete",replication=replication,seed=seed,
      data_hash=vapply(dat,function(d)digest::digest(list(X=d$X,y=d$y,truth=d$truth),algo="sha256"),character(1)),
      scores=scores,selected=selected,rows=do.call(rbind,rows))
  },error=function(e)list(status="failed",replication=replication,seed=seed,error=conditionMessage(e)))
}
