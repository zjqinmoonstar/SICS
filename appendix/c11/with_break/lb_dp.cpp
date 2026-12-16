// Exact fixed-k DP and numerical certification for LB (2016), eqs. 2.7--2.9.
// No old comparator code, adaptive tuning, truth, or validation-driven pruning.
// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

struct LBState {
  int n, K, L, minimum;
  std::vector<double> train, valid;
  std::vector<int> previous;
  LBState(int n_, int K_, int L_, int minimum_):n(n_),K(K_),L(L_),minimum(minimum_),
    train((n+1)*(K+1)*L,R_PosInf),valid(train.size(),R_PosInf),previous(train.size(),-1) {
    for(int l=0;l<L;++l) train[index(0,0,l)]=valid[index(0,0,l)]=0;
  }
  size_t index(int e,int k,int l) const { return e+(n+1)*(k+(K+1)*l); }
};

// [[Rcpp::export]]
SEXP lb_state_create_cpp(int n,int K,int L,int minimum) {
  if(n<1 || K<1 || L<1 || minimum<1 || K*minimum>n) Rcpp::stop("Invalid DP dimensions");
  return Rcpp::XPtr<LBState>(new LBState(n,K,L,minimum),true);
}

// Calls must be in increasing e, then increasing s. Validation never selects a state.
// Exact ties retain the earliest last-segment start, recursively at every state.
// [[Rcpp::export]]
void lb_state_update_cpp(SEXP pointer,int s,int e,
                         Rcpp::NumericVector rss,Rcpp::NumericVector validation_sse) {
  Rcpp::XPtr<LBState> z(pointer);
  if(s<1 || e>z->n || e-s+1<z->minimum || rss.size()!=z->L ||
     validation_sse.size()!=z->L) Rcpp::stop("Invalid DP interval");
  for(int l=0;l<z->L;++l) {
    if(!R_finite(rss[l]) || rss[l]<0 || !R_finite(validation_sse[l]) || validation_sse[l]<0)
      Rcpp::stop("Non-finite or negative interval loss");
    for(int k=1;k<=std::min(z->K,e/z->minimum);++k) {
      size_t prev=z->index(s-1,k-1,l), here=z->index(e,k,l);
      double candidate=z->train[prev]+rss[l];
      if(candidate<z->train[here]) {
        z->train[here]=candidate;
        z->valid[here]=z->valid[prev]+validation_sse[l];
        z->previous[here]=s-1;
      }
    }
  }
}

// [[Rcpp::export]]
Rcpp::List lb_state_finish_cpp(SEXP pointer) {
  Rcpp::XPtr<LBState> z(pointer);
  Rcpp::NumericMatrix train(z->K,z->L),valid(z->K,z->L);
  Rcpp::List ends(z->K*z->L);
  for(int l=0;l<z->L;++l) for(int k=1;k<=z->K;++k) {
    train(k-1,l)=z->train[z->index(z->n,k,l)];
    valid(k-1,l)=z->valid[z->index(z->n,k,l)];
    // Unrequested k may be unreachable after exact complete-partition pruning.
    // The R caller requires finiteness for every requested k before returning.
    if(!R_finite(train(k-1,l))) {ends[(k-1)+z->K*l]=R_NilValue;continue;}
    Rcpp::IntegerVector out(k); int e=z->n;
    for(int j=k;j>=1;--j) {
      out[j-1]=e;
      e=z->previous[z->index(e,j,l)];
      if(e<0) Rcpp::stop("Broken predecessor chain");
    }
    if(e!=0) Rcpp::stop("Partition does not start at first observation");
    ends[(k-1)+z->K*l]=out;
  }
  return Rcpp::List::create(Rcpp::_["rss"]=train,Rcpp::_["validation_sse"]=valid,
                           Rcpp::_["ends"]=ends);
}

// Audit every supplied Lasso solution using raw residuals and raw X.
// [[Rcpp::export]]
Rcpp::List lb_audit_cpp(const arma::vec& y,const arma::mat& X,const arma::mat& B,
                        const arma::vec& lambda,int N,double tolerance) {
  if(X.n_rows!=y.n_elem || X.n_cols!=B.n_rows || B.n_cols!=lambda.n_elem)
    Rcpp::stop("Invalid audit dimensions");
  arma::mat residual=arma::repmat(y,1,B.n_cols)-X*B;
  arma::mat gradient=-2*X.t()*residual;
  arma::vec rss(B.n_cols),kkt(B.n_cols),bound(B.n_cols),penalty(B.n_cols);
  double scale=2*arma::abs(X.t()*y).max();
  for(arma::uword l=0;l<B.n_cols;++l) {
    penalty[l]=lambda[l]*std::sqrt(N*static_cast<double>(y.n_elem));
    bound[l]=tolerance*std::max({1.0,penalty[l],scale}); kkt[l]=0;
    rss[l]=arma::dot(residual.col(l),residual.col(l));
    for(arma::uword j=0;j<B.n_rows;++j) {
      double v=B(j,l)==0 ? std::max(std::abs(gradient(j,l))-penalty[l],0.0) :
        std::abs(gradient(j,l)+penalty[l]*(B(j,l)>0 ? 1.0 : -1.0));
      kkt[l]=std::max(kkt[l],v);
    }
  }
  return Rcpp::List::create(Rcpp::_["rss"]=rss,Rcpp::_["kkt"]=kkt,
                           Rcpp::_["bound"]=bound,Rcpp::_["penalty"]=penalty);
}

// Numerical fallback ONLY: same Lasso objective, warm start, no OLS/debiasing.
// [[Rcpp::export]]
Rcpp::List lb_polish_cpp(const arma::vec& y,const arma::mat& X,arma::vec beta,
                         double lambda,int N,double tolerance=1e-8,int max_sweeps=100000) {
  // Numerical change of variables only: b=scale*beta, with penalty/scale.
  arma::vec scale=arma::sqrt(arma::sum(arma::square(X),0)).t();
  for(arma::uword j=0;j<scale.n_elem;++j) if(scale[j]==0) scale[j]=1;
  arma::mat xs=X;xs.each_row()/=scale.t();
  arma::mat G=xs.t()*xs;arma::vec h=xs.t()*y;
  double penalty=lambda*std::sqrt(N*static_cast<double>(y.n_elem));
  double bound=tolerance*std::max({1.0,penalty,2*arma::abs(X.t()*y).max()});
  arma::vec threshold=penalty/(2*scale),b=beta%scale;
  arma::vec gradient,residual,gb=G*b;
  double violation=R_PosInf;
  int newton_steps=0,exits=0,null_steps=0;
  double max_null_prediction_change=0;
  auto certify=[&]() {
    beta=b/scale;residual=y-X*beta;gradient=-2*X.t()*residual;violation=0;
    for(arma::uword j=0;j<beta.n_elem;++j) {
      double v=beta[j]==0 ? std::max(std::abs(gradient[j])-penalty,0.0) :
        std::abs(gradient[j]+penalty*(beta[j]>0 ? 1.0 : -1.0));
      violation=std::max(violation,v);
    }
    return violation<=bound;
  };
  for(int iter=1;iter<=max_sweeps;++iter) {
    bool face_reduced=false;
    // A rank-deficient signed face has a prediction-preserving null direction.
    // Descend its weighted L1 norm to an exact zero crossing, never threshold
    // a small coefficient. No variable is excluded from later coordinate entry.
    for(arma::uword reduction=0;reduction<b.n_elem;++reduction) {
      arma::uvec face=arma::find(b!=0);if(face.n_elem==0)break;
      arma::mat A=xs.cols(face),Qtest,Rtest;
      if(face.n_elem<=X.n_rows && arma::qr_econ(Qtest,Rtest,A) &&
         Rtest.n_rows==Rtest.n_cols && arma::rcond(Rtest)>1e-14)break;
      arma::mat U,V;arma::vec singular;
      if(!arma::svd(U,singular,V,A))break;
      double cutoff=std::numeric_limits<double>::epsilon()*std::max(A.n_rows,A.n_cols)*singular.max();
      arma::uword rank=arma::accu(singular>cutoff);
      if(rank>=face.n_elem || V.n_cols<=rank)break;
      arma::mat null_basis=V.cols(rank,V.n_cols-1);
      arma::vec weights=threshold.elem(face)%arma::sign(b.elem(face));
      arma::vec slopes=null_basis.t()*weights;
      arma::uword choice=arma::index_max(arma::abs(slopes));
      arma::vec direction=null_basis.col(choice);
      if(slopes[choice]>0)direction=-direction;
      direction/=arma::abs(direction).max();
      arma::vec current=b.elem(face);double step=R_PosInf;int hit=-1;
      for(arma::uword j=0;j<current.n_elem;++j)if(current[j]*direction[j]<0) {
        double crossing=-current[j]/direction[j];
        if(crossing<step) {step=crossing;hit=j;}
      }
      if(hit<0 || !std::isfinite(step))break;
      arma::vec proposed=b;proposed.elem(face)=current+step*direction;proposed[face[hit]]=0;
      arma::vec old_beta=b/scale,new_beta=proposed/scale;
      arma::vec old_prediction=X*old_beta,new_prediction=X*new_beta;
      double prediction_change=arma::abs(new_prediction-old_prediction).max();
      double old_obj=arma::accu(arma::square(y-old_prediction))+penalty*arma::accu(arma::abs(old_beta));
      double new_obj=arma::accu(arma::square(y-new_prediction))+penalty*arma::accu(arma::abs(new_beta));
      // This numerical preservation check is separate from (and never relaxes)
      // the unchanged final original-unit KKT certificate.
      if(new_obj>old_obj || prediction_change>1e-10*std::max(1.0,arma::abs(old_prediction).max()))break;
      b=proposed;gb=G*b;++null_steps;
      max_null_prediction_change=std::max(max_null_prediction_change,prediction_change);
      if(certify())return Rcpp::List::create(Rcpp::_["beta"]=beta,Rcpp::_["kkt"]=violation,
        Rcpp::_["bound"]=bound,Rcpp::_["sweeps"]=iter-1,Rcpp::_["newton_steps"]=newton_steps,
        Rcpp::_["face_exits"]=exits,Rcpp::_["null_steps"]=null_steps,
        Rcpp::_["max_null_prediction_change"]=max_null_prediction_change);
    }
    // Penalized signed-face Newton solve by QR, never an OLS refit.
    // Stop a direction at the first zero crossing; no support is protected.
    arma::uvec active=arma::find(b!=0);
    if(active.n_elem>0 && active.n_elem<=X.n_rows) {
      arma::mat A=xs.cols(active),Q,R;arma::vec correction,target;
      if(arma::qr_econ(Q,R,A) && R.n_rows==R.n_cols && arma::rcond(R)>1e-14) {
        arma::vec signed_threshold=threshold.elem(active)%arma::sign(b.elem(active));
        bool solved=arma::solve(correction,arma::trimatl(R.t()),signed_threshold,arma::solve_opts::fast+arma::solve_opts::no_approx);
        if(solved) solved=arma::solve(target,arma::trimatu(R),Q.t()*y-correction,arma::solve_opts::fast+arma::solve_opts::no_approx);
        if(solved && target.is_finite()) {
          arma::vec current=b.elem(active),direction=target-current;
          double step=1.0;int hit=-1;
          for(arma::uword j=0;j<current.n_elem;++j) if(current[j]*target[j]<=0 && direction[j]!=0) {
            double crossing=-current[j]/direction[j];
            if(crossing>=0 && crossing<=step) {step=crossing;hit=j;}
          }
          arma::vec proposed=b;proposed.elem(active)=current+step*direction;
          if(hit>=0) proposed[active[hit]]=0;
          arma::vec old_beta=b/scale,new_beta=proposed/scale;
          double old_obj=arma::accu(arma::square(y-X*old_beta))+penalty*arma::accu(arma::abs(old_beta));
          double new_obj=arma::accu(arma::square(y-X*new_beta))+penalty*arma::accu(arma::abs(new_beta));
          if(new_obj<=old_obj) {
            b=proposed;gb=G*b;++newton_steps;if(hit>=0){++exits;face_reduced=true;}
            if(certify()) return Rcpp::List::create(Rcpp::_["beta"]=beta,Rcpp::_["kkt"]=violation,
              Rcpp::_["bound"]=bound,Rcpp::_["sweeps"]=iter-1,Rcpp::_["newton_steps"]=newton_steps,Rcpp::_["face_exits"]=exits,
              Rcpp::_["null_steps"]=null_steps,Rcpp::_["max_null_prediction_change"]=max_null_prediction_change);
          }
        }
      }
    }
    if(face_reduced){if(iter%100==0)Rcpp::checkUserInterrupt();continue;}
    // Full coordinate sweep permits every inactive variable to enter.
    for(arma::uword j=0;j<b.n_elem;++j) {
      double old=b[j];
      if(G(j,j)==0) b[j]=0;
      else {
        double partial=h[j]-gb[j]+G(j,j)*old;
        b[j]=(partial>0 ? 1.0 : (partial<0 ? -1.0 : 0.0))*
          std::max(std::abs(partial)-threshold[j],0.0)/G(j,j);
      }
      if(b[j]!=old) gb+=G.col(j)*(b[j]-old);
    }
    // Recompute raw residual/KKT to prevent drift causing false certification.
    if(certify()) return Rcpp::List::create(Rcpp::_["beta"]=beta,Rcpp::_["kkt"]=violation,
      Rcpp::_["bound"]=bound,Rcpp::_["sweeps"]=iter,Rcpp::_["newton_steps"]=newton_steps,Rcpp::_["face_exits"]=exits,
      Rcpp::_["null_steps"]=null_steps,Rcpp::_["max_null_prediction_change"]=max_null_prediction_change);
    if(iter%100==0) { gb=G*b; Rcpp::checkUserInterrupt(); }
  }
  Rcpp::stop("LB Lasso failed KKT certification; no result emitted");
}
