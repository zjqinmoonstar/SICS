blockdev2_rule <- list(width=160L,step=20L,k=4L)
blockdev2_data <- function(seed) {
  a <- codex_generate(codex_config(id="baseline",pz=40L,pw=40L,rF=6L,d=16L),seed)
  b <- codex_generate(codex_config(id="equal_sign_reversal",pz=40L,pw=40L,rF=6L,d=16L,
                                  scenario="sign_reversal",breaks=201L),seed)
  short <- codex_generate(codex_config(id="short_80",pz=40L,pw=40L,rF=6L,d=16L,
                                      scenario="short_regime",breaks=c(161L,241L)),seed)
  short$y <- short$y+(1.1-1)*short$truth[,9]*short$X[,9]
  short$truth[,9] <- 1.1*short$truth[,9]
  stopifnot(identical(a$X,b$X),identical(a$X,short$X))
  list(design1=a,design2=b,design3=short)
}
blockdev2_grid <- function(rule=blockdev2_rule)
  cbind(start=seq.int(1L,401L-rule$width,by=rule$step),width=rule$width)
blockdev2_scores <- function(data) {
  X <- data[[1L]]$X; Y <- do.call(cbind,lapply(data,function(d)d$y))
  grid <- blockdev2_grid()
  arr <- simplify2array(lapply(seq_len(nrow(grid)),function(j) {
    at <- grid[j,"start"]+seq_len(grid[j,"width"])-1L
    blockdev_loss(X[at,,drop=FALSE],Y[at,,drop=FALSE])
  }))
  list(pooled=blockdev_loss(X,Y),
       block=apply(arr,c(1,2),function(x)mean(sort(x,decreasing=TRUE)[1:4])))
}
blockdev2_replication <- function(seed,replication) {
  dat <- blockdev2_data(seed); scores <- blockdev2_scores(dat)
  selected <- lapply(scores,function(mat)apply(mat,2,function(x)sort(order(-x,1:80)[1:16])))
  do.call(rbind,lapply(seq_along(dat),function(j)
    do.call(rbind,lapply(names(selected),function(method)
      data.frame(replication=replication,seed=seed,design=names(dat)[j],method=method,
                 target=as.integer(9L%in%selected[[method]][,j]))))))
}
