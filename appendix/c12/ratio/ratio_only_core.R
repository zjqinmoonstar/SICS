source(file.path(base,'A_core.R'))
select_joint<-function(y,X,full_screen){
 n<-length(y);outer<-c(fold30(n,5L),fold30(n,10L))
 # Each outer training sample selects d using only its own nested screen30 folds.
 screens<-lapply(outer,function(f)screen30(y[f$train],X[f$train,,drop=FALSE]))
 ds<-vapply(screens,function(s)s$d,integer(1));sizes<-vapply(outer,function(f)length(f$train),integer(1))
 ahs<-seq(5,12,.5);Chs<-seq(1.5,2,.1);a1s<-if(RATIO_ENABLED)seq(2.5,13,1.5)else 0
 # Preserve the frozen A inner-size legality restriction, and also require legality
 # for the genuinely training-only screening dimensions used in this experiment.
 legacy_sizes<-c(n,sizes,unlist(lapply(outer,function(f)vapply(fold30(length(f$train),5L),function(g)length(g$train),integer(1)))))
 legal<-vapply(ahs,function(a)all(floor(a*legacy_sizes^.2)>full_screen$d+1L & 2*floor(a*legacy_sizes^.2)<=legacy_sizes) && all(floor(a*sizes^.2)>ds+1L),logical(1))
 ahs<-ahs[legal];if(!length(ahs))stop('NO_COMMON_LEGAL_JOINT_GRID')
 hg<-expand.grid(ah=ahs,Ch=Chs);grid<-expand.grid(hindex=seq_len(nrow(hg)),a1=a1s);grid$ah<-hg$ah[grid$hindex];grid$Ch<-hg$Ch[grid$hindex]
 L<-matrix(Inf,nrow(grid),length(outer));Q<-matrix(NA_integer_,nrow(grid),length(outer));errors<-matrix('',nrow(grid),length(outer))
 for(k in seq_along(outer)){
  f<-outer[[k]];stopifnot(!length(intersect(f$train,f$validation)),identical(sort(c(f$train,f$validation)),seq_len(n)))
  yy<-y[f$train];xx<-X[f$train,,drop=FALSE]
  for(hj in seq_len(nrow(hg))){
   pp<-tryCatch(make_path(yy,xx,ds[k],hg$ah[hj],hg$Ch[hj]),error=function(e)e)
   ids<-which(grid$hindex==hj)
   if(inherits(pp,'error')){errors[ids,k]<-conditionMessage(pp);next}
   rss<-path_rss(yy,xx,pp);z<-xx[,pp$selected,drop=FALSE];memo<-new.env(parent=emptyenv())
   rr<-function(bp){key<-paste0('bp:',paste(sort(bp),collapse=','));if(!exists(key,memo,inherits=FALSE))assign(key,new_segment_rss(yy,z,bp),memo);get(key,memo)}
   for(j in ids)tryCatch({
    rho<-grid$a1[j]*sqrt(length(yy));rc<-if(RATIO_ENABLED)ratio_count(rss,rho)else list(q=length(pp$order));bp<-sort(head(pp$order,rc$q));ic<-list(kept=bp)
    pts<-c(1L,ic$kept,length(yy)+1L);regs<-lapply(seq_len(length(pts)-1L),function(s){ix<-pts[s]:(pts[s+1L]-1L);fit<-new_ols(yy[ix],z[ix,,drop=FALSE]);if(!fit$ok)stop('JOINT_POST_IC1_OLS_FAILED');list(selected=pp$selected,fit=fit)})
    fit<-list(breaks=ic$kept,regimes=regs);prediction<-acc_predict(fit,X[f$validation,,drop=FALSE],f$train,f$validation);loss<-mean((y[f$validation]-prediction)^2);stopifnot(is.finite(loss))
    L[j,k]<-loss;Q[j,k]<-length(ic$kept)
   },error=function(e){errors[j,k]<<-conditionMessage(e)})
  }
 }
 good<-which(rowSums(is.finite(L))==length(outer));if(!length(good))stop('NO_VALID_JOINT_CANDIDATE')
 scores<-rowMeans(L);best<-good[order(scores[good],grid$ah[good],grid$Ch[good],grid$a1[good])[1]]
 tolerance<-sd(L[best,])/sqrt(ncol(L));eligible<-good[scores[good]<=scores[best]+tolerance];complexity<-rowMeans(Q)
 j<-eligible[order(complexity[eligible],scores[eligible],grid$ah[eligible],grid$Ch[eligible],grid$a1[eligible])[1]]
 list(ah=grid$ah[j],Ch=grid$Ch[j],a1=grid$a1[j],grid=grid,scores=scores,loss=L,fold_q=Q,complexity=complexity,errors=errors,selected=j,min_loss_index=best,tolerance=tolerance,eligible=eligible,outer=outer,training_screens=screens,training_d=ds)
}

new_delete<-function(...)stop("FORBIDDEN_IC1")
reference_cv<-function(...)stop("FORBIDDEN_IC2_CV")
final32<-function(...)stop("FORBIDDEN_IC2")
