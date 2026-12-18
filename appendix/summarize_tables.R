args <- commandArgs(TRUE)
stopifnot(length(args)==2L)
root <- args[2]
table_id <- as.integer(args[1])
stopifnot(table_id %in% c(9L,16L,17L))
if(table_id==9L){
  dims <- c(160,380,390,398,402,410,450,500)
  grid <- expand.grid(p=dims,replication=1:200)
  files <- sprintf("ridge_%d_%03d.csv",grid$p,grid$replication)
} else {
  grid <- expand.grid(design=seq_len(if(table_id==16L) 7L else 14L),replication=1:200)
  files <- sprintf("table%d_%02d_%03d.csv",table_id,grid$design,grid$replication)
}
records <- lapply(seq_along(files),function(k){
  x <- read.csv(file.path(root,files[k]))
  stopifnot(all(x$replication==grid$replication[k]))
  if(table_id==9L){
    stopifnot(nrow(x)==5L,all(x$p==grid$p[k]),identical(sort(x$lambda),c(.0001,.001,.01,.1,1)))
  } else {
    stopifnot(nrow(x)==1L,x$table_id==table_id,x$design==grid$design[k])
  }
  x
})
all_rows <- do.call(rbind,records)
if(table_id==9L){
  print(100*xtabs(CR~lambda+p,all_rows)/200)
} else {
  out <- lapply(sort(unique(all_rows$design)),function(d){
    x <- all_rows[all_rows$design==d,]
    stopifnot(nrow(x)==200L,!anyDuplicated(x$seed),all(x$PCE %in% 0:1))
    hd <- x$HD100[is.finite(x$HD100)]
    row <- data.frame(design=d,PCE=100*mean(x$PCE),HD100=if(length(hd))mean(hd) else NA_real_)
    if(table_id==17L){
      row$CR <- 100*mean(x$CR)
      se <- x$SSE[x$PCE==1]
      row$RMSE <- if(length(se))sqrt(mean(se)) else NA_real_
    }
    row
  })
  print(do.call(rbind,out),row.names=FALSE)
}
