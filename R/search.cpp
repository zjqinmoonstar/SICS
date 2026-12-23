#include <vector>
#include <cmath>
#include <algorithm>
#include <limits>
#include <map>
using namespace std;
extern "C" {
void dqrdc2_(double*,int*,int*,int*,double*,int*,double*,int*,double*);
void dqrrsd_(double*,int*,int*,double*,double*,int*,double*);
}
const double inf=numeric_limits<double>::infinity();
static double sqsum(const double* x,int n){long double a=0; for(int i=0;i<n;i++)a+=x[i]*x[i];return double(a);}
struct QR{
  vector<double> z,aux,work,resid,Y;
  vector<int> pivot;
  QR(int n,int p):z(n*(p+1)),aux(p+1),work(2*p+2),resid(n),Y(n),pivot(p+1){}
  double solve(int n,int p){
    if(p==0)return sqsum(Y.data(),n);
    double tol=max(n,p)*numeric_limits<double>::epsilon();int rank=0,one=1;
    for(int i=0;i<p;i++)pivot[i]=i+1;
    dqrdc2_(z.data(),&n,&n,&p,&tol,&rank,aux.data(),pivot.data(),work.data());
    if(rank<p)return inf;
    dqrrsd_(z.data(),&n,&rank,aux.data(),Y.data(),&one,resid.data());
    return sqsum(resid.data(),n);
  }
};
extern "C" void scan7exact(double* y,double* x,int*N,int*P,int*H,double* scores){
 int n=*N,p=*P,w=2*(*H);QR q(w,p);
 for(int start=0;start<=n-w;start++){
   for(int i=0;i<w;i++){q.Y[i]=y[start+i];q.z[i]=1.0/sqrt((double)w);}
   for(int j=0;j<p;j++){
     const double* src=x+n*j+start;
     double s=sqrt(sqsum(src,w));
     for(int i=0;i<w;i++)q.z[(j+1)*w+i]=src[i]/s;
   }
   scores[start]=q.solve(w,p+1);
 }
}
typedef vector<int> VI;
extern "C" void dpotrf_(const char*,int*,double*,int*,int*,size_t);
extern "C" void scan7(double* y,double* x,int*N,int*P,int*H,double* scores){
 int n=*N,p=*P,w=2*(*H),a=p+2;
 vector<double> g(a*a),u(a*a),v(a);
 auto row=[&](int t,double sign){
    v[0]=1.;for(int j=0;j<p;j++)v[j+1]=x[j*n+t];v[p+1]=y[t];
    for(int j=0;j<a;j++)for(int k=0;k<=j;k++)g[j*a+k]+=sign*v[j]*v[k];
 };
 for(int start=0;start<=n-w;start++){
    if(start%64==0){fill(g.begin(),g.end(),0.);for(int j=start;j<start+w;j++)row(j,1.);}
    else{row(start-1,-1.);row(start+w-1,1.);}
    u=g;int err=0;dpotrf_("U",&a,u.data(),&a,&err,1);
    if(err){scan7exact(y,x,N,P,H,scores);return;}
    scores[start]=u[a*a-1]*u[a*a-1];
 }
}
#include <unordered_map>
#include <array>
#include <numeric>
#include <stdexcept>
using VD=vector<double>;
struct Pair{double rss=inf, loss=-1;};
struct Model{
 int n,p,a,nv,N;
 const double *y,*x;
 VI tr,va,cut;VD tx,ty,gram,buf,tmp;
 unordered_map<int,Pair> cache;
 Model(int N,int p,const double*y,const double*x,int *train,int n,int *test,int nv):
 n(n),p(p),a(p+2),nv(nv),N(N),y(y),x(x),tr(train,train+n),va(test,test+nv),cut(n+1),tx(n*p),ty(n),gram((n+1)*a*a),buf(a*a),tmp(a){
  for(int i=0;i<n;i++){
    int k=tr[i]-1;ty[i]=y[k];tmp[0]=1;
    for(int j=0;j<p;j++)tmp[j+1]=tx[j*n+i]=x[j*N+k];
    tmp[p+1]=y[k];
    double *g=&gram[i*a*a],*h=g+a*a;
    for(int j=0;j<a;j++)for(int l=0;l<=j;l++)h[j*a+l]=g[j*a+l]+tmp[l]*tmp[j];
  }
  cut[0]=0;cut[n]=nv;
  for(int i=1;i<n;i++)cut[i]=lower_bound(va.begin(),va.end(),(tr[i-1]+tr[i]+1)/2)-va.begin();
  cache.reserve(2048);
 }
 Pair calc(int lo,int hi,bool val){
   int key=lo*(n+1)+hi;
   auto it=cache.find(key);
   if(it!=cache.end()&&(!val||it->second.loss>=0))return it->second;
   if(hi-lo<=p+1)return Pair();
   const double *g=&gram[lo*a*a],*h=&gram[hi*a*a];
   for(int j=0;j<a;j++)for(int l=0;l<=j;l++)buf[j*a+l]=h[j*a+l]-g[j*a+l];
   int err=0;dpotrf_("U",&a,buf.data(),&a,&err,1);
   if(err)return Pair();
   Pair out;out.rss=buf.back()*buf.back();
   if(val){
    for(int j=p;j>=0;--j){
     double num=buf[(p+1)*a+j];
     for(int k=j+1;k<=p;k++)num-=buf[k*a+j]*tmp[k];
     tmp[j]=num/buf[j*a+j];
    }
    long double sum=0;
    for(int ii=cut[lo];ii<cut[hi];ii++){
      int i=va[ii]-1;double v=tmp[0];
      for(int j=0;j<p;j++)v+=tmp[j+1]*x[j*N+i];
      sum+=(v-y[i])*(v-y[i]);
    }
    out.loss=double(sum);
   }
   cache[key]=out;return out;
 }
 double cost(const VI&bp,bool val=false){
  long double sum=0;int lo=0;
  for(int j=0;j<=(int)bp.size();j++){
   int hi=j==(int)bp.size()?n:bp[j]-1;
   Pair r=calc(lo,hi,val);if(!isfinite(r.rss))return inf;sum+=val?r.loss:r.rss;lo=hi;
  }
  return (double)sum;
 }
 VI choose(const VD&scores,int h,int c10,int cap){
  int rad=c10*h/10;VI ord;
  for(int j=0;j<cap;j++){
    int best=-1;double mx=-1;
    for(int b=max(h+1,1+rad);b<=min(n+1-h,n+1-rad-1);b++){
      double v=scores[b-h-1];if(!(v>mx))continue;
      bool ok=true;for(int k:ord)if(b>=k-rad && b<k+rad){ok=false;break;}
      if(ok){best=b;mx=v;}
    }
    if(best<0)break;ord.push_back(best);
  }
  return ord;
 }
};
struct Path{
 Model& m;
 VI ord;
 VD d;
 bool valid;
 struct Fit{VI bp;double loss=-1;};
 vector<Fit> greedy;
 vector<int> starts;
 Path(Model &m,const VI&o,int na):m(m),ord(o),valid(true),greedy((o.size()+1)*na),starts((o.size()+1)*na,-1){
   VI bp;
   double last=m.cost(bp);
   for(int b:o){
     bp.insert(lower_bound(bp.begin(),bp.end(),b),b);
     double v=m.cost(bp);d.push_back(last-v);
     if(!isfinite(v)||last-v < -1.e-6)valid=false;
     last=v;
   }
 }
 int count(double rho,double eta){
   for(int j=int(d.size())-1;j>0;--j)if((d[j]+rho)/(d[j-1]+rho)<=eta)return j;
   return 0;
 }
 const Fit& fit(int ia,int q,double penalty){
   int id=ia*(ord.size()+1)+q;
   if(starts[id]>=0)return greedy[id];
   VI bp(ord.begin(),ord.begin()+q);sort(bp.begin(),bp.end());
   double val=m.cost(bp)+penalty*bp.size();
   while(!bp.empty()){
    int js=-1;double best=inf;
    for(int j=0;j<(int)bp.size();++j){
      int b=bp[j];bp.erase(bp.begin()+j);
      double v=m.cost(bp)+penalty*bp.size();
      if(v<best){best=v;js=j;}
      bp.insert(bp.begin()+j,b);
    }
    if(js<0||best>val)break;
    bp.erase(bp.begin()+js);val=best;
   }
   starts[id]=q;
   auto &out=greedy[id];out.bp=bp;out.loss=m.nv?m.cost(bp,true)/m.nv:0;
   return out;
 }
};

extern "C" void calc_cv(double*y,double*x,int*N,int*P,int*train,int*n,int*test,int*nv,
 int*hs,int*cs,double*a1s,double*eta,int*sh,double*scale,int*chosen,int*size,int*actual,int*ncells,double*loss,int*counts,int*bpout){
  int nh=sh[0],nc=sh[1],na=sh[2],ne=sh[3],cap=sh[4],ng=nh*nc,ns=*size;
  Model m(*N,*P,y,x,train,*n,test,*nv);
  VD sc(*n+1); int prev=-1;
  vector<VI> which(ng);
  if(*nv){
   for(int i=0;i<*ncells;i++)which[(actual[i]-1)%ng].push_back(i);
  }else{
   for(int i=0;i<ns;i++)if(chosen[i]>0)which[(actual[chosen[i]-1]-1)%ng].push_back(i);
  }
  for(int h=0;h<nh;h++){
   bool needed=*nv>0; if(!needed)for(int c=0;c<nc;c++)if(!which[h+c*nh].empty())needed=true;
   if(!needed)continue;
   if(prev!=hs[h]){
    prev=hs[h];scan7(m.ty.data(),m.tx.data(),n,P,&prev,sc.data());
   }
   for(int c=0;c<nc;c++){
    int g=h+c*nh;
    if(which[g].empty())continue;
    VI ord=m.choose(sc,prev,cs[c],cap);Path path(m,ord,na);
    vector<Path::Fit> raw(ord.size()+1);
    auto selectfit=[&](int a,int k,double pen,bool rawonly)->const Path::Fit&{
      if(!rawonly)return path.fit(a,k,pen);
      auto &f=raw[k];if(f.loss<0){f.bp=VI(ord.begin(),ord.begin()+k);sort(f.bp.begin(),f.bp.end());f.loss=m.nv?m.cost(f.bp,true)/m.nv:0.;}return f;
    };
    if(*nv){
     for(int j:which[g]){
        int k0=(actual[j]-1)/ng,a=k0%na,e=k0/na;
        double pen=a1s[a]*sqrt(*n);
        if(!path.valid){loss[j]=inf;counts[j]=-1;continue;}
        bool rawonly=sh[5]!=0;int k=sh[5]==2 ? int(ord.size()) : path.count(pen*(*scale),eta[e]);
        auto &f=selectfit(a,k,pen,rawonly);
        loss[j]=f.loss;counts[j]=int(f.bp.size());
     }
    }else{
     for(int u:which[g]){
      int id=(actual[chosen[u]-1]-1)/ng,a=id%na,e=id/na;int *out=bpout+u*14;
      if(!path.valid){out[0]=-1;continue;}
      double pen=a1s[a]*sqrt(*n);
      bool rawonly=sh[5]!=0;int k=sh[5]==2 ? int(ord.size()) : path.count(pen*(*scale),eta[e]);
      auto &f=selectfit(a,k,pen,rawonly);
      out[0]=int(f.bp.size());out[1]=k;out[2]=int(ord.size());out[3]=prev;
      copy(f.bp.begin(),f.bp.end(),out+4);
     }
    }
   }
  }
}
extern "C" void select_cv(double*L,int*Q,int*sh,int*indices,int*ends,int*ns,int*actual,int*ncells,int*ids,double*bestloss,double*chosenloss,double*meanq){
 int nh=sh[0],nc=sh[1],na=sh[2],ng=*ncells;
 VD avg(ng,inf);VI total(ng);
 auto key=[&](int j){j=actual[j]-1;int h=j%nh;j/=nh;int c=j%nc;j/=nc;int a=j%na;j/=na;return ((h*nc+c)*na+a)*sh[3]+j;};
 for(int i=0;i<ng;i++){
   long double s=0;for(int f=0;f<10;f++){s+=L[i+ng*f];total[i]+=Q[i+ng*f];}
   avg[i]=double(s/10);
 }
 for(int t=0;t<*ns;t++){
   int lo=t?ends[t-1]:0,hi=ends[t],best=-1,pick=-1;
   auto better=[&](int i,int j){return j<0 || avg[i]<avg[j] || (avg[i]==avg[j] && key(i)<key(j));};
   for(int j=lo;j<hi;j++){int i=indices[j]-1;if(isfinite(avg[i]) && better(i,best))best=i;}
   if(best<0){ids[t]=0;continue;}
   double ss=0;for(int f=0;f<10;f++){double x=L[best+ng*f]-avg[best];ss+=x*x;}
   double tol=avg[best]+sqrt(ss/90.);
   for(int j=lo;j<hi;j++){
    int i=indices[j]-1;if(avg[i]>tol)continue;
    if(pick<0||total[i]<total[pick]||(total[i]==total[pick]&&better(i,pick)))pick=i;
   }
   ids[t]=pick+1;bestloss[t]=avg[best];chosenloss[t]=avg[pick];meanq[t]=total[pick]*0.1;
 }
}
