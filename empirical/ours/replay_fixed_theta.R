args <- commandArgs(TRUE)
stopifnot(length(args)>=1L, length(args)<=3L)
root <- normalizePath('empirical/ours')
snap <- file.path(root,'base')
base <- file.path(snap,'ours_drop17_branch')
old <- file.path(root,'no_ic1')
INCLUDE_INTERCEPT <- FALSE
source(file.path(snap,'calendar_core.R')); source(file.path(base,'drop17_pairs.R'))
source(file.path(base,'ours_adapter.R')); source(file.path(old,'joint_core_noIC1.R'))
d <- read_calendar(args[1])
ex <- read.csv(file.path(root,'fixed_theta_eta075.csv'))
defs <- Filter(function(x)is.call(x)&&identical(x[[1]],as.name('<-'))&&identical(x[[2]],as.name('forecast')),as.list(parse(file.path(old,'run.R'))))
stopifnot(length(defs)==1L); eval(defs[[1]])
ids <- if(length(args)>1L) strsplit(args[2],',',fixed=TRUE)[[1]] else as.character(ex$i)
ex <- ex[match(as.integer(ids),ex$i),,drop=FALSE]
stopifnot(all(!is.na(ex$i)))
checks <- lapply(seq_len(nrow(ex)),function(i){
 e <- ex[i,]; pp <- make_ours_drop17_pairs(d,e$target,e$h)
 RNGkind('Mersenne-Twister','Inversion','Rejection'); set.seed(as.integer(e$seed))
 assert_information_set(pp)
 stopifnot(abs(pp$actual-e$actual)<1e-10)
 dscreen <- screen30(pp$y,pp$x)
 path <- make_path(pp$y,pp$x,dscreen$d,e$ah,e$Ch)
 rho <- e$a1*sqrt(length(pp$y))/10
 stopifnot(isTRUE(all.equal(rho,e$rho,tolerance=1e-12)))
 rss <- path_rss(pp$y,pp$x,path)
 ratios <- ratio_count(rss,rho)$ratios
 q <- max(c(0L,which(ratios<=.75)))
 stopifnot(length(path$order)==e$K,q==e$q)
 if(length(ratios)) stopifnot(isTRUE(all.equal(min(ratios),e$min_ratio,tolerance=1e-7)))
 bp <- sort(head(path$order,q)); w <- latest_regime(pp,bp)
 pre <- list(breaks=bp,screen=path$selected,actual=list()); cv <- reference_cv(pp$y,pp$x,pre)
 fit <- final32(pp$y,pp$x,list(prefix=pre,stage3=cv)); z <- tail(fit$regimes,1)[[1]]
 stopifnot(w$months==e$latest_months,length(z$selected)==e$support_size,z$fit$intercept==0,
           isTRUE(all.equal(tail(cv$a2,1),e$a2,tolerance=1e-12)))
 pred <- forecast(pp$x[w$rows,z$selected,drop=FALSE],pp$y[w$rows],pp$xp[z$selected])$prediction
 gap <- abs(pred-e$prediction)
 stopifnot(gap<1e-9)
 data.frame(id=e$i,origin=e$origin,h=e$h,n=length(pp$y),d=dscreen$d,K=e$K,q=q,prediction=pred,expected=e$prediction,abs_gap=gap)
})
ans <- do.call(rbind,checks)
print(ans)
if(length(args)==3L) write.csv(ans,args[3],row.names=FALSE)
