read_calendar <- function(path) {
 d<-read.csv(path,check.names=FALSE); d$raw_month<-as.character(d$raw_month)
 features<-setdiff(names(d),c('raw_month','month_id','TARGET_Y'))
 list(dates=d$raw_month,month=as.integer(d$month_id),x=as.matrix(d[,features,drop=FALSE]),y=d$TARGET_Y,names=features)
}
make_pairs <- function(data,target,h) {
 target_index<-match(target,data$dates);stopifnot(length(target_index)==1L,!is.na(target_index),h%in%1:3)
 t0<-data$month[target_index];test_index<-match(t0-h,data$month)

 y_cutoff<-t0-h;x_cutoff<-t0-2L*h
 stopifnot(!is.na(test_index),!anyDuplicated(data$month),all(diff(data$month)>0L))
 candidate<-which(data$month<=x_cutoff);response_index<-match(data$month[candidate]+h,data$month)
 keep<-!is.na(response_index)&complete.cases(data$x[candidate,,drop=FALSE])&is.finite(data$y[response_index])
 ix<-candidate[keep];iy<-response_index[keep]
 stopifnot(length(ix)>=10L,all(data$month[iy]-data$month[ix]==h),all(data$month[iy]<=y_cutoff),all(data$month[ix]<=x_cutoff))
 pair<-list(x=data$x[ix,,drop=FALSE],y=data$y[iy],xp=data$x[test_index,,drop=TRUE],actual=data$y[target_index],
      x_dates=data$dates[ix],y_dates=data$dates[iy],x_month=data$month[ix],y_month=data$month[iy],
      target=target,target_month=t0,test_feature=data$dates[test_index],test_missing=!all(is.finite(data$x[test_index,])),
      training_pairs=length(ix),dictionary=data$names,h=h,
      train_response_cutoff=data$dates[match(y_cutoff,data$month)],train_response_cutoff_month=y_cutoff,
      train_feature_cutoff=data$dates[match(x_cutoff,data$month)],train_feature_cutoff_month=x_cutoff,
      test_feature_month=data$month[test_index])
 assert_information_set(pair);pair
}
assert_information_set <- function(pair) {
 stopifnot(
  pair$train_response_cutoff_month==pair$target_month-pair$h,
  pair$train_feature_cutoff_month==pair$target_month-2L*pair$h,
  pair$test_feature_month==pair$target_month-pair$h,
  all(pair$y_month<=pair$train_response_cutoff_month),all(pair$x_month<=pair$train_feature_cutoff_month),
  all(pair$y_month-pair$x_month==pair$h),nrow(pair$x)==length(pair$y),
  pair$training_pairs==length(pair$y),length(pair$y_dates)==length(pair$y),length(pair$x_dates)==length(pair$y),
  all(is.finite(pair$x)),all(is.finite(pair$y)))
 invisible(TRUE)
}

ols <- function(y,X) {
 n<-length(y);p<-ncol(X)
 if(nrow(X)!=n || n<=p+1L || any(!is.finite(c(y,X))))return(list(ok=FALSE,rss=Inf))
 if(!p)return(list(ok=TRUE,rss=sum(y^2),beta=numeric()))
 sc<-sqrt(colSums(X^2))
 if(any(sc==0))return(list(ok=FALSE,rss=Inf))
 z<-sweep(X,2,sc,'/')
 q<-qr(z,tol=n*.Machine$double.eps,LAPACK=FALSE)
 if(q$rank<p)return(list(ok=FALSE,rss=Inf))
 list(ok=TRUE,rss=sum(qr.resid(q,y)^2),beta=drop(qr.coef(q,y))/sc)
}

sics <- function(y,X,d) {
 X<-as.matrix(X);n<-length(y);p<-ncol(X)
 stopifnot(nrow(X)==n,p<n,d>=1,d<=p,d==as.integer(d),all(is.finite(c(y,X))))
 yc<-y-mean(y);xc<-sweep(X,2,colMeans(X),'-');sc<-sqrt(colSums(xc^2))
 if(sum(yc^2)==0 || any(sc==0))stop('SICS degenerate sample')
 z<-sweep(xc,2,sc,'/');s<-svd(z)

 b<-drop(s$v%*%(crossprod(s$u,yc)/s$d));iv<-rowSums(sweep(s$v,2,s$d,'/')^2)
 gain<-b^2/iv;rss<-sum((yc-z%*%b)^2)
 list(selected=order(-gain,seq_len(p))[seq_len(d)],cc=1-(rss+gain)/sum(yc^2))
}

folds<-function(n,w){
 id<-((seq_len(n)-1L)%/%w)%%5L
 lapply(0:4,function(k){v<-which(id==k);list(train=setdiff(seq_len(n),v),validation=v)})
}

screen_size<-function(y,X){
 n<-length(y);p<-ncol(X);ds<-intersect(seq.int(ceiling(2.5*log(n)),floor(5*log(n))),seq_len(p-1L));if(!length(ds))stop('EMPTY_SCREEN_GRID')
 ranks<-function(a)sics(y[a],X[a,,drop=FALSE],p)$selected
 scores<-rowMeans(sapply(c(1L,5L,10L),function(w){
  a<-which(((seq_len(n)-1L)%/%w)%%2L==0L)
  s<-ranks(a);t<-ranks(setdiff(seq_len(n),a))
  vapply(ds,function(k)(sum(s[1:k]%in%t[1:k])-k*k/p)/(k-k*k/p),numeric(1))
 }))
 list(d=ds[order(-scores,ds)[1L]])
}

local_scores <- function(y,X,h) {
 n<-length(y)
 centers<-seq.int(h+1L,n+1L-h)
 scores<-numeric(length(centers))
 for(j in seq_along(centers)){
  b<-centers[j];ix<-seq.int(b-h,b+h-1L)
  z<-X[ix,,drop=FALSE]
  sc<-sqrt(colSums(z^2))
  if(any(sc==0))return(NULL)
  z<-z/rep(sc,each=nrow(z))
  q<-qr(z,tol=nrow(z)*.Machine$double.eps,LAPACK=FALSE)
  if(q$rank<ncol(z))return(NULL)
  scores[j]<-sum(qr.resid(q,y[ix])^2)
 }
 list(centers=centers,scores=scores)
}

search_dates <- function(scan,n,h,Ch,final) {
 radius<-(as.integer(round(10*Ch))*h)%/%10L
 limit<-if(final)floor(.5*log(n)^1.5)else min(10L,floor(log(n)^1.5))
 t<-scan$centers
 available<-t>=1L+radius & t<=n-radius
 chosen<-integer()
 for(k in seq_len(limit)){
  ix<-which(available)
  if(!length(ix))break
  b<-t[ix[which.max(scan$scores[ix])]]
  chosen<-c(chosen,b)
  available[t>=b-radius & t<b+radius]<-FALSE
 }
 chosen
}

segment_cache <- function(y,X) {
 memo<-new.env(parent=emptyenv())
 function(left,right){
  key<-paste(left,right,sep=':')
  fit<-memo[[key]]
  if(is.null(fit)){
   ix<-seq.int(left,right-1L)
   fit<-ols(y[ix],X[ix,,drop=FALSE])
   memo[[key]]<-fit
  }
  fit
 }
}

rss_path <- function(dates,n,segment) {
 vapply(0:length(dates),function(k){
  cuts<-c(1L,sort(dates[seq_len(k)]),n+1L)
  sum(vapply(seq_len(k+1L),function(j)segment(cuts[j],cuts[j+1L])$rss,numeric(1)))
 },numeric(1))
}

ratio_count <- function(rss,rho,eta) {
 gains<--diff(rss)
 stopifnot(all(is.finite(gains)),all(gains>=-1e-6),length(rho)==length(eta))
 q<-integer(length(eta))
 if(length(gains)<2L)return(q)
 for(j in seq_len(length(gains)-1L)){
  ok<-(gains[j+1L]+rho)/(gains[j]+rho)<=eta
  q[ok]<-j
 }
 q
}

fold_loss <- function(bp,segment,tr,va,X,y) {
 cuts<-c(1L,bp,length(tr)+1L)
 boundary<-(tr[bp-1L]+tr[bp])/2
 group<-findInterval(va,boundary)+1L
 pred<-numeric(length(va))
 for(j in unique(group)){
  fit<-segment(cuts[j],cuts[j+1L])
  if(!fit$ok)return(Inf)
  pos<-which(group==j)
  pred[pos]<-vapply(pos,function(i)sum(X[va[i],]*fit$beta),numeric(1))
 }
 mean((y[va]-pred)^2)
}

select_1se <- function(grid,L,Q) {
 good<-which(rowSums(is.finite(L))==ncol(L))
 if(!length(good))stop('NO_VALID_JOINT_CANDIDATE')
 scores<-rowMeans(L);complexity<-rowMeans(Q)
 best<-good[order(scores[good],grid$ah[good],grid$Ch[good],grid$a1[good],grid$eta[good])[1L]]
 bound<-scores[best]+sd(L[best,])/sqrt(ncol(L))
 ix<-good[scores[good]<=bound]
 j<-ix[order(complexity[ix],scores[ix],grid$ah[ix],grid$Ch[ix],grid$a1[ix],grid$eta[ix])[1L]]
 grid[j,,drop=FALSE]
}

select_joint <- function(y,X,d) {
 n<-length(y)
 scale<-sqrt(n)*var(y)
 stopifnot(is.finite(scale),scale>0)
 outer<-c(folds(n,5L),folds(n,10L))
 ds<-vapply(outer,function(f)screen_size(y[f$train],X[f$train,,drop=FALSE])$d,integer(1))
 sizes<-vapply(outer,function(f)length(f$train),integer(1))
 ahs<-seq(7,13,.5)
 legal<-vapply(ahs,function(a){
  h<-floor(a*c(n,sizes)^.2)
  all(h>c(d,ds)+1L & 2*h<=c(n,sizes))
 },logical(1))
 if(!any(legal))stop('NO_COMMON_LEGAL_JOINT_GRID')
 grid<-expand.grid(ah=ahs[legal],Ch=c(1.2,1.7),a1=((1:7)/100)*scale,eta=(71:80)/100)
 L<-matrix(Inf,nrow(grid),length(outer))
 Q<-matrix(NA_integer_,nrow(grid),length(outer))
 for(k in seq_along(outer)){
  tr<-outer[[k]]$train;va<-outer[[k]]$validation
  yy<-y[tr];nt<-length(tr)
  selected<-sort(sics(yy,X[tr,,drop=FALSE],ds[k])$selected)
  xx<-X[,selected,drop=FALSE];z<-xx[tr,,drop=FALSE]
  segment<-segment_cache(yy,z)
  window<-as.integer(floor(grid$ah*nt^.2))
  rho<-grid$a1*sqrt(nt)/10
  for(h in unique(window)){
   scan<-local_scores(yy,z,h)
   if(is.null(scan))next
   for(Ch in unique(grid$Ch)){
    ix<-which(window==h & grid$Ch==Ch)
    dates<-search_dates(scan,nt,h,Ch,FALSE)
    rss<-rss_path(dates,nt,segment)
    if(any(!is.finite(rss)) || any(-diff(rss)< -1e-6))next
    q<-ratio_count(rss,rho[ix],grid$eta[ix])
    Q[ix,k]<-q
    for(m in unique(q)){
     bp<-sort(dates[seq_len(m)])
     L[ix[q==m],k]<-fold_loss(bp,segment,tr,va,xx,y)
    }
   }
  }
 }
 select_1se(grid,L,Q)
}

fit_breaks <- function(y,X,theta) {
 n<-length(y);h<-as.integer(floor(theta$ah*n^.2))
 scan<-local_scores(y,X,h)
 if(is.null(scan))stop('LOCAL_RANK_DEFICIENCY')
 dates<-search_dates(scan,n,h,theta$Ch,TRUE)
 rss<-rss_path(dates,n,segment_cache(y,X))
 q<-ratio_count(rss,theta$a1*sqrt(n)/10,theta$eta)
 sort(dates[seq_len(q)])
}

ic2_fits <- function(y,X,a2) {
 n<-length(y)
 pen<-a2*var(y)*sqrt(n)
 stopifnot(all(is.finite(pen)),all(pen>=0))
 kept<-seq_len(ncol(X))
 fit<-ols(y,X)
 if(!fit$ok)stop('IC2_OLS_FAILED')
 result<-vector('list',length(a2))
 active<-seq_along(a2)
 while(length(active)){
  p<-length(kept)
  if(p){
   subfits<-lapply(seq_len(p),function(j)ols(y,X[,kept[-j],drop=FALSE]))
   rss<-vapply(subfits,function(u)u$rss,numeric(1))
   j<-which.min(rss)
   stop_here<-rss[j]+(p-1L)*pen[active]>fit$rss+p*pen[active]
  }else stop_here<-rep(TRUE,length(active))
  for(i in active[stop_here])result[[i]]<-list(selected=kept,beta=fit$beta)
  active<-active[!stop_here]
  if(!length(active))break
  kept<-kept[-j];fit<-subfits[[j]]
 }
 result
}

fit_regime <- function(y,X) {
 a2<-(35:46)/20
 fs<-folds(length(y),1L)
 loss<-vapply(fs,function(f){
  tr<-f$train;va<-f$validation
  models<-ic2_fits(y[tr],X[tr,,drop=FALSE],a2)
  vapply(models,function(r){
   pred<-drop(X[va,r$selected,drop=FALSE]%*%r$beta)
   mean((y[va]-pred)^2)
  },numeric(1))
 },numeric(length(a2)))
 rms<-apply(loss,1L,function(v){
  m<-max(v)
  if(m==0)0 else m*sqrt(mean((v/m)^2))
 })
 j<-order(rms,rowMeans(loss),a2)[1L]
 list(selected=ic2_fits(y,X,a2[j])[[1L]]$selected,a2=a2[j])
}

forecast_pairs<-function(data,target,h){
 pair<-make_pairs(data,target,h)
 removed<-c('GS1','GS5','T1YFFM','T5YFFM','CP3Mx','FEDFUNDS','COMPAPFFx','AAA','TB3MS','AAAFFM','TB3SMFFM','TB6MS','TB6SMFFM','GS10','BAA','T10YFFM','BAAFFM')
 stopifnot(length(pair$dictionary)==121L,length(removed)==17L,all(removed%in%pair$dictionary))
 keep<-which(!pair$dictionary%in%removed)
 pair$x<-pair$x[,keep,drop=FALSE];pair$xp<-pair$xp[keep];pair$dictionary<-pair$dictionary[keep]
 stopifnot(ncol(pair$x)==104L)
 pair
}

forecast<-function(x,y,xp){D<-cbind(1,x);dp<-c(1,xp);sc<-sqrt(colSums(D^2));sc[sc==0]<-1;N<-sweep(D,2,sc,'/');np<-dp/sc;s<-svd(N);rank<-sum(s$d>max(dim(N))*.Machine$double.eps*max(s$d));V<-s$v[,seq_len(rank),drop=FALSE];null<-sqrt(sum((np-as.vector(np%*%V%*%t(V)))^2))/max(1,sqrt(sum(np^2)));co<-as.vector(V%*%(crossprod(s$u[,seq_len(rank),drop=FALSE],y)/s$d[seq_len(rank)]));pred<-sum(np*co);q<-qr(N,LAPACK=TRUE);k<-q$pivot[seq_len(rank)];ref<-lm.fit(N[,k,drop=FALSE],y)$coefficients;gap<-abs(pred-sum(np[k]*ref));stopifnot(null<1e-10,gap<1e-9);list(prediction=pred,rank=rank,columns=ncol(D),qr_gap=gap,rowspace_gap=null,beta=co/sc)}

fit_origin <- function(p) {
 n<-length(p$y)
 d<-screen_size(p$y,p$x)$d
 theta<-select_joint(p$y,p$x,d)
 screen<-sort(sics(p$y,p$x,d)$selected)
 X<-p$x[,screen,drop=FALSE]
 bp<-fit_breaks(p$y,X,theta)
 cuts<-c(1L,bp,n+1L)
 regimes<-lapply(seq_len(length(cuts)-1L),function(j){
  rows<-seq.int(cuts[j],cuts[j+1L]-1L)
  fit_regime(p$y[rows],X[rows,,drop=FALSE])
 })
 last<-regimes[[length(regimes)]]
 sel<-screen[last$selected]
 ix<-seq.int(max(c(1L,bp)),n)
 yhat<-forecast(p$x[ix,sel,drop=FALSE],p$y[ix],p$xp[sel])$prediction
 list(prediction=yhat,theta=theta,breaks=bp,screen=screen,selected=sel,a2=last$a2)
}

run <- function(i) {
 h<-(i-1L)%/%length(origins)+1L
 origin<-origins[(i-1L)%%length(origins)+1L]
 target<-seq(origin,by='month',length.out=h)[h]
 p<-forecast_pairs(data,as.character(target),h)
 fit<-fit_origin(p)
 data.frame(method='Ours',rolling_origin=as.character(origin),h=h,target=as.character(target),
            actual=p$actual,prediction=fit$prediction)
}

args<-as.integer(commandArgs(TRUE))
origins<-seq(as.Date('1990-01-01'),as.Date('2023-12-01'),by='month')
stopifnot(length(args)==2L,1L<=args[1],args[1]<=args[2],args[2]<=length(origins))
ids<-as.vector(outer(seq.int(args[1],args[2]),length(origins)*(0:2),'+'))
data<-read_calendar(file("stdin"))
out<-do.call(rbind,lapply(ids,run))
write.table(out,stdout(),sep=",",row.names=FALSE)
