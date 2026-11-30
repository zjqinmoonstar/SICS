blockdev_variants <- c("original","stable_first","stable_equal","stable_first_amp125")
blockdev_methods <- c("pooled","original_block","w120_max","w120_top2","w160_max","w160_top2","w200_max","w200_top2")
blockdev_cfg <- function(width) codex_config(id=paste0("short_",width),pz=40L,pw=40L,rF=6L,d=16L,
  scenario="short_regime",breaks=c(201L-width%/%2L,201L+width%/%2L))
blockdev_data <- function(seed,variants=blockdev_variants) {
  ans <- list()
  for(width in c(80L,120L)) {
    original <- codex_generate(blockdev_cfg(width),seed)
    for(variant in variants) {
      dat <- original
      if(variant!="original") {
        path <- original$truth
        path[,c(17L,25L,33L)] <- matrix(if(variant=="stable_equal")c(1,1,1) else c(-.5,.5,1),400,3,byrow=TRUE)
        path[,41:48] <- .75
        if(variant=="stable_first_amp125")path[,9] <- 1.25*path[,9]
        dat$y <- original$y-rowSums(original$X*original$truth)+rowSums(original$X*path)
        dat$truth <- path
      }
      stopifnot(identical(dat$support,c(9L,17L,25L,33L,41:48)),max(abs(dat$truth[,41:80]%*%dat$Q))<1e-7)
      ans[[paste(width,variant,sep="_")]] <- dat
    }
  }
  stopifnot(all(vapply(ans,function(d)identical(d$X,ans[[1]]$X),logical(1))))
  ans
}
blockdev_grids <- function() {
  grids <- list(original_block=cbind(start=c(1L,101L,201L),width=200L))
  for(w in c(120L,160L,200L))grids[[paste0("w",w)]] <- cbind(start=unique(c(seq.int(1L,401L-w,by=w%/%4L),401L-w)),width=w)
  grids
}
blockdev_loss <- function(X,Y,tolerance=1e-10) {
  xc <- sweep(X,2,colMeans(X),"-")
  scales <- sqrt(colSums(xc^2));stopifnot(all(scales>.Machine$double.eps))
  xs <- sweep(xc,2,scales,"/")
  sv <- svd(xs,nu=ncol(X),nv=ncol(X))
  stopifnot(min(sv$d)>tolerance*max(sv$d))
  yc <- sweep(Y,2,colMeans(Y),"-"); tss <- colSums(yc^2)
  b <- sv$v%*%sweep(crossprod(sv$u,yc),1,sv$d,"/")
  invdiag <- rowSums(sweep(sv$v,2,sv$d,"/")^2)
  sweep(sweep(b^2,1,invdiag,"/"),2,tss,"/")
}
blockdev_scores <- function(data) {
  X <- data[[1]]$X; Y <- do.call(cbind,lapply(data,function(d)d$y))
  grids <- blockdev_grids(); windows <- unique(do.call(rbind,grids))
  cached <- list()
  for(j in 1:nrow(windows)) {
    st <- windows[j,"start"];w <- windows[j,"width"];at <- st:(st+w-1L)
    cached[[paste(st,w,sep="_")]] <- blockdev_loss(X[at,,drop=FALSE],Y[at,,drop=FALSE])
  }
  scores <- list(pooled=blockdev_loss(X,Y))
  for(g in names(grids)) {
    window <- grids[[g]]
    arr <- simplify2array(lapply(1:nrow(window),function(j)cached[[paste(window[j,"start"],window[j,"width"],sep="_")]]))
    mx <- apply(arr,c(1,2),max)
    if(g=="original_block")scores[[g]] <- mx else {
      scores[[paste0(g,"_max")]] <- mx
      scores[[paste0(g,"_top2")]] <- apply(arr,c(1,2),function(x)mean(sort(x,decreasing=TRUE)[1:2]))
    }
  }
  scores[blockdev_methods]
}
blockdev_replication <- function(seed,replication) {
  tryCatch({
    dat <- blockdev_data(seed);scores <- blockdev_scores(dat)
    selected <- lapply(scores,function(mat)apply(mat,2,function(x)sort(order(-x,seq_along(x))[1:16])))
    rows <- list();n <- 0L
    for(j in seq_along(dat))for(method in names(selected)) {
      keep <- selected[[method]][,j];n <- n+1L
      rows[[n]] <- data.frame(replication=replication,seed=seed,case=names(dat)[j],method=method,
        target=as.integer(9L%in%keep),ssp=as.integer(all(dat[[j]]$support%in%keep)))
    }
    list(status="complete",replication=replication,seed=seed,
      data_hash=vapply(dat,function(d)digest::digest(list(X=d$X,y=d$y,truth=d$truth),algo="sha256"),character(1)),
      scores=scores,selected=selected,rows=do.call(rbind,rows))
  },error=function(e)list(status="failed",replication=replication,seed=seed,error=conditionMessage(e)))
}
