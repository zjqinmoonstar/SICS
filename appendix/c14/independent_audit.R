# Verification helpers. No functions execute on source().
assert_close<-function(x,y)stopifnot(length(x)==length(y),all(is.finite(x)),all(is.finite(y)),all(abs(x-y)<=1e-7+1e-8*abs(y)))
same_int<-function(x,y)stopifnot(identical(as.integer(x),as.integer(y)))
qr_parts<-function(y,X,cols,bp){
 pts<-c(1L,sort(bp),length(y)+1L)
 lapply(seq_len(length(pts)-1L),function(s){ix<-pts[s]:(pts[s+1L]-1L);xx<-cbind(1,X[ix,cols,drop=FALSE]);q<-qr(xx,tol=1e-10);stopifnot(q$rank==ncol(xx));list(rss=sum(qr.resid(q,y[ix])^2),coef=qr.coef(q,y[ix]),ix=ix)})
}
qr_rss<-function(y,X,cols,bp)sum(vapply(qr_parts(y,X,cols,bp),`[[`,numeric(1),'rss'))
qr_delete<-function(initial,objective){
 cur<-initial;path<-list(list(kept=cur,ic=objective(cur)))
 while(length(cur)){
  val<-vapply(seq_along(cur),function(i)objective(cur[-i]),numeric(1));i<-which.min(val)
  if(val[i]>objective(cur))break
  cur<-cur[-i];path[[length(path)+1L]]<-list(kept=cur,ic=objective(cur))
 }
 list(kept=cur,path=path)
}
audit_delete<-function(ref,actual){
 same_int(ref$kept,actual$kept);stopifnot(length(ref$path)==length(actual$path))
 for(i in seq_along(ref$path)){same_int(ref$path[[i]]$kept,actual$path[[i]]$kept);assert_close(ref$path[[i]]$ic,actual$path[[i]]$ic)}
}
ratio_q_independent<-function(rss,rho){
 delta<--diff(rss);stopifnot(all(is.finite(delta)),all(delta>=-1e-6))
 low<-which((delta[-1]+rho)/(delta[-length(delta)]+rho)<=.5)
 if(length(low))max(low)else length(delta)
}
audit_joint<-function(e,dat,a){
 hc<-a$hcv;L<-hc$loss;g<-hc$grid;stopifnot(ncol(L)==10L)
 good<-which(rowSums(is.finite(L))==10L);means<-rowMeans(L)
 best<-good[order(means[good],g$ah[good],g$Ch[good],g$a1[good])[1L]]
 tol<-sd(L[best,])/sqrt(10);eligible<-good[means[good]<=means[best]+tol];qbar<-rowMeans(hc$fold_q)
 chosen<-eligible[order(qbar[eligible],means[eligible],g$ah[eligible],g$Ch[eligible],g$a1[eligible])[1L]]
 stopifnot(chosen==hc$selected,best==hc$min_loss_index);assert_close(tol,hc$tolerance);same_int(eligible,hc$eligible)
 full_screen<-e$screen30(dat$y,dat$X);stopifnot(full_screen$d==a$screen$d)
 checks<-0L
 for(k in seq_along(hc$outer)){
  f<-hc$outer[[k]];stopifnot(!length(intersect(f$train,f$validation)),identical(sort(c(f$train,f$validation)),seq_len(length(dat$y))))
  yy<-dat$y[f$train];xx<-dat$X[f$train,,drop=FALSE];sc<-e$screen30(yy,xx)
  stopifnot(sc$d==hc$training_d[k]);same_int(sc$selected,hc$training_screens[[k]]$selected)
  for(j in unique(c(chosen,best))){
   p<-e$make_path(yy,xx,sc$d,g$ah[j],g$Ch[j]);rss<-vapply(0:length(p$order),function(q)qr_rss(yy,xx,p$selected,sort(head(p$order,q))),numeric(1))
   assert_close(rss,e$path_rss(yy,xx,p));rho<-g$a1[j]*sqrt(length(yy))
   q<-ratio_q_independent(rss,rho)
   obj<-function(bp)qr_rss(yy,xx,p$selected,bp)+length(bp)*rho
   ref<-qr_delete(sort(head(p$order,q)),obj);bp<-ref$kept;parts<-qr_parts(yy,xx,p$selected,bp)
   boundaries<-if(length(bp))vapply(bp,function(b)mean(f$train[c(b-1L,b)]),numeric(1))else numeric()
   regime<-findInterval(f$validation,boundaries)+1L
   pred<-vapply(seq_along(f$validation),function(i)sum(c(1,dat$X[f$validation[i],p$selected])*parts[[regime[i]]]$coef),numeric(1))
   assert_close(mean((dat$y[f$validation]-pred)^2),L[j,k]);stopifnot(length(bp)==hc$fold_q[j,k]);checks<-checks+1L
  }
 }
 list(all_grid_selection_arithmetic=TRUE,independently_replayed_selected_and_minloss_fold_cases=checks,all_grid_loss_matrix_replayed=FALSE)
}
audit_final<-function(e,dat,a){
 p<-a$path;n<-length(dat$y);cols<-p$selected
 rss<-vapply(0:length(p$order),function(q)qr_rss(dat$y,dat$X,cols,sort(head(p$order,q))),numeric(1));assert_close(rss,a$rss)
 rho<-a$a1cv$a1*sqrt(n);assert_close(rho,a$rho)
 q<-ratio_q_independent(rss,rho)
 before<-sort(head(p$order,q));same_int(before,a$before)
 ref<-qr_delete(before,function(bp)qr_rss(dat$y,dat$X,cols,bp)+length(bp)*rho)
 audit_delete(ref,a$IC1);same_int(ref$kept,a$fit$breaks)
 for(k in seq_along(a$a2cv$details)){
  cv<-a$a2cv$details[[k]];L<-cv$loss;good<-which(rowSums(is.finite(L))==ncol(L));rms<-sqrt(rowMeans(L^2));mn<-rowMeans(L)
  selected<-good[order(rms[good],mn[good],good)[1L]];stopifnot(selected==cv$choice$selected,a$a2cv$a2[k]==a$a2cv$candidates[selected])
  calc<-sweep(cv$sse,2,cv$counts,'/');stopifnot(identical(is.finite(calc),is.finite(L)));assert_close(calc[is.finite(calc)],L[is.finite(L)])
 }
 pts<-c(1L,a$fit$breaks,n+1L)
 for(k in seq_along(a$fit$regimes)){
  ix<-pts[k]:(pts[k+1L]-1L);reg<-a$fit$regimes[[k]];pen<-a$a2cv$a2[k]*sqrt(length(ix));assert_close(pen,reg$penalty)
  objective<-function(sel)qr_rss(dat$y[ix],dat$X[ix,,drop=FALSE],sel,integer())+length(sel)*pen
  d<-qr_delete(cols,objective);audit_delete(d,list(kept=reg$selected,path=reg$path))
  qrfit<-qr_parts(dat$y[ix],dat$X[ix,,drop=FALSE],reg$selected,integer())[[1L]]
  assert_close(qrfit$coef,c(reg$fit$intercept,reg$fit$beta))
 }
 list(full_ratio_RSS_IC1_path=TRUE,conditional_a2_arithmetic=TRUE,full_IC2_paths_OLS=TRUE,all_a2_loss_matrix_replayed=FALSE)
}
fit_metrics<-function(dat,fit){
 n<-length(dat$y);p<-ncol(dat$X);B<-matrix(0,n,p);intercepts<-numeric(n);pts<-c(1L,fit$breaks,n+1L)
 for(k in seq_along(fit$regimes)){
  reg<-fit$regimes[[k]];ix<-pts[k]:(pts[k+1L]-1L);part<-qr_parts(dat$y[ix],dat$X[ix,,drop=FALSE],reg$selected,integer())[[1L]]
  assert_close(part$coef,c(reg$fit$intercept,reg$fit$beta))
  intercepts[ix]<-part$coef[1L];if(length(reg$selected))B[ix,reg$selected]<-matrix(part$coef[-1L],length(ix),length(reg$selected),byrow=TRUE)
 }
 truth<-as.integer(dat$breaks);est<-as.integer(fit$breaks)
 hd<-if(!length(est)&&!length(truth))0 else if(!length(est)||!length(truth))Inf else {D<-abs(outer(est,truth,'-'));max(apply(D,1,min),apply(D,2,min))}
 active<-B!=0;target<-dat$truth!=0;fp<-rowSums(active&!target);fn<-rowSums(target&!active)
 actual_intercept<-if(is.null(dat$intercept))numeric(n)else dat$intercept
 ee<-sort(est);tt<-sort(truth);i<-1L;j<-1L;tp<-0L
 while(i<=length(ee)&&j<=length(tt)){if(abs(ee[i]-tt[j])<=20L){tp<-tp+1L;i<-i+1L;j<-j+1L}else if(ee[i]<tt[j])i<-i+1L else j<-j+1L}
 list(PCE=length(est)==length(truth),HD_infinite=is.infinite(hd),HD100=if(is.finite(hd))100*hd/n else NULL,full_MSE=mean(rowSums((B-dat$truth)^2)),intercept_MSE=mean((intercepts-actual_intercept)^2),mean_prediction_MSE=mean((intercepts+rowSums(dat$X*B)-actual_intercept-rowSums(dat$X*dat$truth))^2),FP=mean(fp),FN=mean(fn),FDP=mean(fp/pmax(1,rowSums(active))),ESR=mean(rowSums(active!=target)==0),union_SSP=all(which(colSums(target)>0)%in%which(colSums(active)>0)),MSS_time_mean=mean(rowSums(active)),MSS_union=length(which(colSums(active)>0)),screen_CR=if(is.null(fit$screen))NULL else mean(which(colSums(target)>0)%in%fit$screen),TP20=tp,FP20=length(est)-tp,FN20=length(truth)-tp,any_false_positive=length(est)>tp)
}
