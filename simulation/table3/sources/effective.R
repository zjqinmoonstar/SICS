# Registered candidate floor; applies to full sample and every training domain.
penalty_floor42<-function(n)2.5*sqrt(n)
penalty_domains42<-function(grid,n,p,d,folds=NULL){
 fs<-if(is.null(folds))folds42(n)else folds
 sizes<-c(n,vapply(fs,function(f)length(f$train),integer(1)))
 keep<-Reduce(`&`,lapply(sizes,function(nn){w<-grid$a1*nn^grid$beta1;is.finite(w)&w>=penalty_floor42(nn)}))
 if(!any(keep))stop('NO_CANDIDATES_ABOVE_PENALTY_FLOOR')
 domains42(grid[keep,,drop=FALSE],n,p,d,fs)
}
# CV selection only. Original prefix42/acc_fit/IC objectives and metrics are untouched.
effective_signature<-function(plan)do.call(paste,c(lapply(plan$domains,function(g)paste(g$d,g$h,g$M,sprintf('%a',g$omega1),sprintf('%a',g$a2),sep=':')),sep='|'))
full_signature<-function(t)paste(t$d,t$h,t$M,sprintf('%a',t$omega1),sep=':')
break_hd<-function(a,b){if(!length(a)&&!length(b))return(0);if(!length(a)||!length(b))return(1);max(max(vapply(a,function(x)min(abs(x-b)),numeric(1))),max(vapply(b,function(x)min(abs(x-a)),numeric(1))))}
select_break_cv<-function(L,B,weights=rep(1,5),full_M=rep(1,nrow(L))){
 stopifnot(length(full_M)==nrow(L),all(is.finite(full_M)),all(full_M>=1),all(full_M==floor(full_M)))
 stopifnot(is.matrix(L),ncol(L)==5L,length(weights)==5L,all(is.finite(weights)),all(weights>0),!any(L[is.finite(L)]<0))
 valid<-which(rowSums(is.finite(L))==5L);if(!length(valid))stop('ALL_CV_CANDIDATES_INVALID')
 w<-weights/sum(weights);score<-vapply(valid,function(j)sum(L[j,]*w),numeric(1));ok<-is.finite(score);valid<-valid[ok];score<-score[ok];if(!length(valid))stop('ALL_CV_SCORES_NONFINITE')
 j<-valid[order(score,full_M[valid],valid)[1L]]
 list(selected_index=j,eligible=valid,scores=score,weights=weights,full_M=full_M)
}
block_folds42<-function(n,width){
 width<-as.integer(width);stopifnot(length(width)==1L,width%in%c(1L,2L,4L,5L,10L,20L),n%%(5L*width)==0L)
 ids<-((seq_len(n)-1L)%/%width)%%5L
 fs<-lapply(0:4,function(k){v<-which(ids==k);list(train=setdiff(seq_len(n),v),validation=v)})
 stopifnot(identical(sort(unlist(lapply(fs,`[[`,'validation'))),seq_len(n)),all(vapply(fs,function(f)!length(intersect(f$train,f$validation))&&length(f$validation)==n/5,logical(1))))
 fs
}
cv_break42<-function(y,X,grid,d,cores=5L,previous=NULL,block_width=5L){
 plan<-penalty_domains42(grid,length(y),ncol(X),d,block_folds42(length(y),block_width));sig<-effective_signature(plan);J<-nrow(plan$grid);data_sha<-digest(list(y=y,X=X),algo='sha256');matched<-rep(NA_integer_,J)
 if(!is.null(previous)){
  stopifnot(identical(previous$selector_version,'pooled_exacttie_lowerM_v14'),identical(previous$block_width,as.integer(block_width)),identical(previous$data_sha,data_sha),identical(previous$plan$folds,plan$folds))
  matched<-match(sig,effective_signature(previous$plan))
 }
 runfold<-function(k){
  f<-plan$folds[[k]];cache<-new.env(parent=emptyenv());loss<-rep(Inf,J);err<-rep('',J);stats<-vector('list',J);breaks<-vector('list',J)
  for(j in seq_len(J)){
   if(!is.na(matched[j])){q<-matched[j];loss[j]<-previous$fold_details[[k]]$loss[q];err[j]<-previous$fold_details[[k]]$errors[q];stats[j]<-previous$fold_details[[k]]$statistics[q];breaks[j]<-previous$fold_details[[k]]$breaks[q];next}
   tryCatch({t<-plan$domains[[k+1]][j,];fit<-prefix42(y[f$train],X[f$train,,drop=FALSE],t,cache);sq<-(y[f$validation]-acc_predict(fit,X[f$validation,,drop=FALSE],f$train,f$validation))^2;part<-bc_fold(fit,sq,f$train,f$validation);if(!is.finite(part$loss))stop('nonfinite_fold_loss');loss[j]<-sum(part$sse)/sum(part$counts);stats[[j]]<-part;breaks[[j]]<-as.numeric(f$train[fit$breaks])/length(y)},error=function(e){err[j]<<-conditionMessage(e)})
  }
  list(loss=loss,errors=err,statistics=stats,breaks=breaks)
 }
 ans<-parallel::mclapply(1:5,runfold,mc.cores=cores,mc.set.seed=FALSE);stopifnot(!any(vapply(ans,inherits,logical(1),'try-error')))
 L<-do.call(cbind,lapply(ans,'[[','loss'));choice<-select_break_cv(L,lapply(ans,'[[','breaks'),vapply(plan$folds,function(f)length(f$validation),integer(1)),plan$domains[[1]]$M);j<-choice$selected_index
 list(theta=plan$domains[[1]][j,],selected_row=plan$grid[j,],selected_index=j,fold_loss=L,fold_details=ans,eligible=choice$eligible,scores=choice$scores,plan=plan,choice=choice,selector_version='pooled_exacttie_lowerM_v14',block_width=as.integer(block_width),data_sha=data_sha,reused_candidates=sum(!is.na(matched)),new_candidates=sum(is.na(matched)),criterion='block-interleaved5fold minimum pooled prediction SSE/count;exact ties smallerfullsampleM thenindex;no estimatedcount preference;no truth')
}
audit_break_choice<-function(cv){
 for(k in 1:6){nn<-if(k==1L)sum(vapply(cv$plan$folds,function(f)length(f$validation),integer(1)))else length(cv$plan$folds[[k-1L]]$train);q<-cv$plan$domains[[k]];stopifnot(all(is.finite(q$omega1)),all(q$omega1>=2.5*sqrt(nn)),all(q$a1>0))}
 J<-nrow(cv$fold_loss);L<-matrix(Inf,J,5);totals<-rep(Inf,J)
 for(j in seq_len(J)){
  good<-TRUE;ss<-0;nn<-0
  for(k in 1:5){q<-cv$fold_details[[k]]$statistics[[j]]
   if(is.null(q)||any(q$counts<=0)||!all(is.finite(q$sse))){good<-FALSE;next}
   L[j,k]<-sum(q$sse)/sum(q$counts);ss<-ss+sum(q$sse);nn<-nn+sum(q$counts)
  }
  if(good&&is.finite(ss)&&nn>0)totals[j]<-ss/nn
 }
 stopifnot(isTRUE(all.equal(L,cv$fold_loss,tolerance=1e-12)))
 ids<-which(is.finite(totals));pick<-ids[order(totals[ids],cv$plan$domains[[1]]$M[ids],ids)[1L]]
 stopifnot(pick==cv$selected_index,isTRUE(all.equal(totals[cv$eligible],cv$scores,tolerance=1e-12)))
 TRUE
}
load_verified42<-function(path,sha){stopifnot(toupper(digest(file=path,algo='sha256'))==toupper(sha));x<-read42(path);stopifnot(identical(x$original_source_hashes,wb_hashes()));x}
