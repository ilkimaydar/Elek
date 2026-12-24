// rival.hpp - the strongest baseline we can put together from published ideas only:
//   (1) every limit is written as a scalar product between two halves of the composition (form of Khan et al. 2014),
//   (2) recursion over PAIRS of k-d-tree nodes: drop, count the product of the node sizes, or split (Moore et al. 2000).
// Halves: elements below and above the balance element, all partial compositions with their amounts, one row each. The balance element is our idea and is
// given to the rival for free: without it the larger half of a five-component library on the 1 at.% grid has 1.5e9 rows.
// Candidates, integers and the final test of a candidate are the same as in the other methods, so all counts must agree.
#pragma once
#include "cj.hpp"
namespace cj {
struct RivalParams{int threads=2;int leaf=32;int bound=3;f64 wPair=1.0;f64 limitS=1e18;}; // bound: 1 intervals of the plain sums, 2 scalar-product form, 3 both (the sharper one)
struct Rival{
  const Query&q;RivalParams P;int L,V;bool H,EN; vector<f64>vm; // vm: mean of each spread property over the pool
  struct Rows{vector<i32>e1,e2,n1,n2;}ord[2]; vector<i32>mxE,mnE;int W;
  Rival(const Query&q_,RivalParams p):q(q_),P(p){if(q_.tol){fprintf(stderr,"paired trees: no tolerance\n");exit(3);}L=q.lin.size();V=q.var.size();H=q.needH();EN=q.needE();if(q.rng.size()||q.topk){fprintf(stderr,"rival: range limits and best k not supported\n");exit(3);}
    W=q.N+1;mxE.assign(W*W,0);mnE=mxE;for(int a=0;a<W;a++){i32 x=0,y=INT_MAX;for(int b=a;b<W;b++){x=max(x,q.entT[b]);y=min(y,q.entT[b]);mxE[a*W+b]=x;mnE[a*W+b]=y;}}
    if(H){f64 h=0;for(i64 x:q.H)h=max(h,fabs((f64)x));if(h*6*q.N*q.N>2.0e9)Query::refuse("pair values too large for the rival");} for(auto&v:q.var){f64 m=0;for(i64 y:v.y)m+=y;vm.push_back(m/q.E);} }
  // one order of all partial compositions per side, shared by all balance elements: k-d tree with median splits on the widest coordinate, scaled by the width of the limit
  void order(Rows&T,int sz,bool left){ int mx=min(q.nmax,q.N-(q.m-1)*q.nmin),E=q.E; for(int a=0;a<E;a++){if(sz==1){for(int x=q.nmin;x<=mx;x++){T.e1.push_back(a);T.e2.push_back(-1);T.n1.push_back(x);T.n2.push_back(0);}}else for(int b=a+1;b<E;b++)for(int x=q.nmin;x<=mx;x++)for(int y=q.nmin;y<=mx&&x+y<=q.N-(q.m-2)*q.nmin;y++){T.e1.push_back(a);T.e2.push_back(b);T.n1.push_back(x);T.n2.push_back(y);}}
    int n=T.e1.size();vector<vector<f32>>ct;auto feat=[&](function<f64(int)>c,f64 width){vector<f32>v(n);f64 a=1e300,b=-1e300;for(int i=0;i<n;i++){f64 x=c(T.e1[i])*T.n1[i]+(T.e2[i]>=0?c(T.e2[i])*T.n2[i]:0);v[i]=x;a=min(a,x);b=max(b,x);}f64 w=width>0?max(width,0.02*(b-a)):0.5*(b-a);if(w<=0||b<=a)return;for(auto&x:v)x=(f32)((x-a)/w);ct.push_back(v);};
    feat([](int){return 1.0;},0); for(auto&l:q.lin){if(l.LO<=-INFV&&l.HI>=INFV)continue;bool two=l.LO>-INFV&&l.HI<INFV;f64 t=(two?0.5*(l.LO+l.HI):(l.LO>-INFV?l.LO:l.HI))/q.N;feat([&,t](int e){return (f64)l.c[e]-t;},two?l.HI-l.LO:0);}
    for(int v=0;v<V;v++){const Var&w=q.var[v];f64 mu=vm[v],k=(w.khi<INFV?w.khi:w.klo)*(w.rel==2?q.smax():1),sd=w.rel?sqrt(k)*mu*q.N:sqrt(k);feat([&,mu](int e){return w.y[e]-mu;},sd);feat([&,mu](int e){return (w.y[e]-mu)*(w.y[e]-mu);},max(1.0,sd*sd/q.N));}
    if(EN){vector<f32>v(n);for(int i=0;i<n;i++)v[i]=(f32)((q.entT[T.n1[i]]+(T.n2[i]?q.entT[T.n2[i]]:0))/0.6e8);ct.push_back(v);} if(q.omega){f64 mt=0;for(i64 x:q.T)mt+=x;mt/=E;feat([&,mt](int e){return (f64)q.T[e]-mt;},0.5*mt*q.N);}
    if(H){ f64 wq=q.pair?q.qHi-q.qLo:0;if(q.omega){f64 mt=0;for(i64 x:q.T)mt+=x;mt/=E;f64 z=2*q.omK*q.N*mt*0.8*log((f64)q.m)*1e8;wq=wq>0?min(wq,z):z;} f64 s=0;for(i64 x:q.H)s+=(f64)x*x;f64 hr=sqrt(s/(E*E)),nt=(f64)q.N/q.m; // typical pair value and amount
      if(left)for(int j=0;j<E;j++)feat([&,j](int e){return (f64)q.H[(size_t)e*E+j];},wq/(nt*P.wPair)); else for(int j=0;j<E;j++)feat([&,j](int e){return e==j?1.0:0.0;},wq/(2*nt*hr*P.wPair)); }
    vector<int>id(n);iota(id.begin(),id.end(),0);int LF=P.leaf;function<void(int,int)>rec=[&](int a,int b){int s=b-a;if(s<=LF)return;int st=max(1,s/2048),bd=0;f32 bw=-1;for(size_t d=0;d<ct.size();d++){const f32*c=ct[d].data();f32 x=1e30f,y=-1e30f;for(int i=a;i<b;i+=st){f32 v=c[id[i]];x=min(x,v);y=max(y,v);}if(y-x>bw){bw=y-x;bd=d;}}int h=(s/2+LF-1)/LF*LF;if(h>=s)h=s/2;const f32*c=ct[bd].data();nth_element(id.begin()+a,id.begin()+a+h,id.begin()+b,[c](int i,int j){return c[i]<c[j];});rec(a,a+h);rec(a+h,b);};rec(0,n);
    auto pm=[&](vector<i32>&v){vector<i32>w(n);for(int i=0;i<n;i++)w[i]=v[id[i]];v.swap(w);};pm(T.e1);pm(T.e2);pm(T.n1);pm(T.n2); }
  // coordinates of a node box: 0 amount, 1..L linear, then per spread limit s1, s2, lifted upper, lifted lower; entropy, own pair sum, temperature
  struct Half{int n=0,K=0,J=0;vector<i32>e1,e2,n1,n2,t,en,qo,tau;vector<vector<i32>>ln,s1;vector<vector<f64>>s2;vector<i32>g; vector<int>lo,hi,le,ri;vector<f64>bx;vector<f32>gx;};
  int cL(int f)const{return f;} int cV(int v,int k)const{return 1+L+4*v+k;} int cE()const{return 1+L+4*V;} int cQ()const{return cE()+1;} int cT()const{return cE()+2;} int KK()const{return cE()+3;}
  struct Con{f64 LO[24],HI[24],Y[4],kh[4],kl[4],ch[4],cl_[4];bool rel[4],hasH[4],hasL[4];f64 mg[4],T0;bool lam[4];int p;};
  void half(Half&h,const Rows&T,int p,bool left,const Con&c)const{ int E=q.E,N=q.N;h.J=E-1-p;vector<int>k;int n0=T.e1.size();for(int i=0;i<n0;i++){int a=T.e1[i],b=T.e2[i]<0?a:T.e2[i];if(left?b<p:a>p)k.push_back(i);}int n=h.n=k.size();h.K=KK();
    auto cp=[&](vector<i32>&d,const vector<i32>&s){d.resize(n);for(int i=0;i<n;i++)d[i]=s[k[i]];};cp(h.e1,T.e1);cp(h.e2,T.e2);cp(h.n1,T.n1);cp(h.n2,T.n2);h.t.resize(n);for(int i=0;i<n;i++)h.t[i]=h.n1[i]+h.n2[i];
    auto two=[&](function<f64(int)>f,auto&o){vector<f64>r(E+1,0);for(int e=0;e<E;e++)r[e]=f(e);o.resize(n);for(int i=0;i<n;i++)o[i]=r[h.e1[i]]*h.n1[i]+r[h.e2[i]<0?E:h.e2[i]]*h.n2[i];};
    h.ln.resize(L);for(int f=0;f<L;f++)two([&](int e){return (f64)(q.lin[f].c[e]-q.lin[f].c[p]);},h.ln[f]);h.s1.resize(V);h.s2.resize(V);for(int v=0;v<V;v++){auto&y=q.var[v].y;two([&](int e){return (f64)(y[e]-y[p]);},h.s1[v]);two([&](int e){f64 d=(f64)(y[e]-y[p]);return d*d;},h.s2[v]);}
    if(EN){h.en.resize(n);for(int i=0;i<n;i++)h.en[i]=q.entT[h.n1[i]]+(h.n2[i]?q.entT[h.n2[i]]:0);} if(q.omega)two([&](int e){return (f64)(q.T[e]-q.T[p]);},h.tau);
    if(H){auto hh=[&](int a,int b){return (i32)q.H[(size_t)a*E+b];};h.qo.resize(n);if(left)h.g.assign((size_t)n*h.J,0);for(int i=0;i<n;i++){int a=h.e1[i],b=h.e2[i],x=h.n1[i],y=h.n2[i];i32 ha=hh(a,p),r=ha*x*(N-x);if(b>=0){i32 hb=hh(b,p);r+=hb*y*(N-y)+(hh(a,b)-ha-hb)*x*y;}h.qo[i]=r;if(left){i32*g=&h.g[(size_t)i*h.J];for(int j=0;j<h.J;j++){int z=p+1+j;i32 hz=hh(z,p);g[j]=(hh(a,z)-ha-hz)*x+(b>=0?(hh(b,z)-hh(b,p)-hz)*y:0);}}}}
    int LF=P.leaf,nl=(n+LF-1)/LF;if(!n)return;h.lo.clear();function<int(int,int)>mk=[&](int a,int b)->int{int id=h.lo.size();h.lo.push_back(a*LF);h.hi.push_back(min(n,b*LF));h.le.push_back(-1);h.ri.push_back(-1);size_t K=h.K,J=h.J;h.bx.resize((id+1)*2*K);if(H)h.gx.resize((size_t)(id+1)*2*J);
      if(b-a>1){int md=(a+b+1)/2;int l=mk(a,md),r=mk(md,b);h.le[id]=l;h.ri[id]=r;f64*x=&h.bx[id*2*K];const f64*u=&h.bx[l*2*K],*w=&h.bx[r*2*K];for(size_t d=0;d<K;d++){x[d]=min(u[d],w[d]);x[K+d]=max(u[K+d],w[K+d]);}if(H){f32*y=&h.gx[(size_t)id*2*J];const f32*s=&h.gx[(size_t)l*2*J],*z=&h.gx[(size_t)r*2*J];for(size_t d=0;d<J;d++){y[d]=min(s[d],z[d]);y[J+d]=max(s[J+d],z[J+d]);}}return id;}
      f64*x=&h.bx[id*2*K];for(size_t d=0;d<K;d++){x[d]=1e300;x[K+d]=-1e300;}int A=a*LF,B=min(n,b*LF);auto put=[&](int d,f64 v){if(v<x[d])x[d]=v;if(v>x[K+d])x[K+d]=v;};
      for(int i=A;i<B;i++){put(0,h.t[i]);for(int f=0;f<L;f++)put(1+f,h.ln[f][i]);for(int v=0;v<V;v++){f64 s1=h.s1[v][i],s2=h.s2[v][i];put(cV(v,0),s1);put(cV(v,1),s2);if(c.hasH[v])put(cV(v,2),N*s2-(1+c.kh[v])*s1*s1-2*c.kh[v]*c.Y[v]*s1);if(c.hasL[v])put(cV(v,3),N*s2-(1+c.kl[v])*s1*s1-2*c.kl[v]*c.Y[v]*s1);}if(EN)put(cE(),h.en[i]);if(H)put(cQ(),h.qo[i]);if(q.omega)put(cT(),h.tau[i]);}
      if(H){f32*y=&h.gx[(size_t)id*2*J];for(size_t d=0;d<J;d++){y[d]=1e30f;y[J+d]=-1e30f;}if(left)for(int i=A;i<B;i++){const i32*g=&h.g[(size_t)i*J];for(size_t d=0;d<J;d++){f32 z=g[d];y[d]=min(y[d],z);y[J+d]=max(y[J+d],z);}}else{for(size_t d=0;d<J;d++){f32 a0=1e30f,b0=0;for(int i=A;i<B;i++){f32 z=h.e1[i]==p+1+(int)d?h.n1[i]:(h.e2[i]==p+1+(int)d?h.n2[i]:0);a0=min(a0,z);b0=max(b0,z);}y[d]=a0;y[J+d]=b0;}}}
      return id;};mk(0,nl); }
  u32 bE()const{return 1u<<(1+L+V);} u32 bP()const{return 1u<<(2+L+V);} u32 bO()const{return 1u<<(3+L+V);}
  u32 bG()const{return 1u<<(4+L+V);}
  struct Loc{f64 cnt=0,full=0,nodes=0,tested=0;}; atomic<bool>stop{false};f64 T_0=0;
  // node pair: returns false if no pair of rows can qualify; clears the bits of limits that all pairs meet
  bool node(const Half&A,const Half&B,int a,int b,u32&mask,const Con&c)const{ const int K=A.K,J=A.J;const f64*al=&A.bx[(size_t)a*2*K],*ah=al+K,*bl=&B.bx[(size_t)b*2*K],*bh=bl+K;
    for(int f=0;f<=L;f++)if(mask>>f&1){f64 l=al[f]+bl[f],h=ah[f]+bh[f];if(l>c.HI[f]||h<c.LO[f])return false;const f64 w_=f?(f64)q.lin[f-1].D:0;if(h<=c.HI[f]-w_&&l>=c.LO[f]+w_)mask&=~(1u<<f);}
    f64 e0=0,e1=0;if((mask&(bE()|bO()))||q.lam){int nh=min(q.nmax,q.N-(int)(al[0]+bl[0])),nl=max(q.nmin,q.N-(int)(ah[0]+bh[0]));if(nl>nh)return false;int z=cE();e0=max(0.0,al[z]+bl[z]+mnE[nl*W+nh]);e1=min(q.smax(),ah[z]+bh[z]+mxE[nl*W+nh]);}
    for(int v=0;v<V;v++)if(c.lam[v]&&(mask>>(1+L+v)&1)){const int o=cV(v,0);const Var&w=q.var[v];f64 s0=al[o]+bl[o],s1=ah[o]+bh[o],m0=al[o+1]+bl[o+1],m1=ah[o+1]+bh[o+1];bool all=true;auto lohi=[&](f64 k,f64&lo,f64&hi){auto G=[&](f64 x){return x*x+k*(x+c.Y[v])*(x+c.Y[v]);};f64 vx=min(max(-k*c.Y[v]/(1+k),s0),s1);lo=q.N*m0-max(G(s0),G(s1))-c.mg[v];hi=q.N*m1-G(vx)+c.mg[v];};f64 a,b1,a2,b2;
      if(c.hasH[v]){lohi(w.khi*(e1+q.dE)*(1+1e-12),a,b1);if(a>0)return false;lohi(w.khi*max(0.0,e0-q.dE)*(1-1e-12),a2,b2);if(!(b2<=0))all=false;}if(c.hasL[v]){lohi(w.klo*max(0.0,e0-q.dE)*(1-1e-12),a,b1);if(b1<0)return false;lohi(w.klo*(e1+q.dE)*(1+1e-12),a2,b2);if(!(a2>=0))all=false;}if(all)mask&=~(1u<<(1+L+v));}
    for(int v=0;v<V;v++)if(!c.lam[v]&&(mask>>(1+L+v)&1)){bool all=true;const int o=cV(v,0);f64 s0=al[o]+bl[o],s1=ah[o]+bh[o],m0=al[o+1]+bl[o+1],m1=ah[o+1]+bh[o+1];f64 a1=al[o]*bl[o],a2=al[o]*bh[o],a3=ah[o]*bl[o],a4=ah[o]*bh[o],pmin=min(min(a1,a2),min(a3,a4)),pmax=max(max(a1,a2),max(a3,a4));
      for(int s=0;s<2;s++){if(!(s?c.hasL[v]:c.hasH[v]))continue;f64 k=s?c.kl[v]:c.kh[v],C=s?c.cl_[v]:c.ch[v],lo=-1e300,hi=1e300;if(P.bound&2){lo=al[o+2+s]+bl[o+2+s]-2*(1+k)*pmax;hi=ah[o+2+s]+bh[o+2+s]-2*(1+k)*pmin;}
        if(P.bound&1){auto G=[&](f64 x){return (1+k)*x*x+2*k*c.Y[v]*x;};f64 vx=min(max(-k*c.Y[v]/(1+k),s0),s1);lo=max(lo,q.N*m0-max(G(s0),G(s1)));hi=min(hi,q.N*m1-G(vx));}
        lo-=c.mg[v];hi+=c.mg[v];if(!s){if(lo>C)return false;if(!(hi<=C))all=false;}else{if(hi<C)return false;if(!(lo>=C))all=false;}}
      if(all)mask&=~(1u<<(1+L+v));}
    if(mask&bE()){if(e1<(f64)q.entOut)return false;if(e0>=(f64)q.entIn)mask&=~bE();}
    if(mask&(bP()|bO())){int z=cQ();f32 x=0,y=0;const f32*g0=&A.gx[(size_t)a*2*J],*g1=g0+J,*n0=&B.gx[(size_t)b*2*J],*n1=n0+J;for(int j=0;j<J;j++){f32 u=g0[j]*n0[j],v=g0[j]*n1[j],w=g1[j]*n0[j],t=g1[j]*n1[j];x+=min(min(u,v),min(w,t));y+=max(max(u,v),max(w,t));}f64 mg=1+1e-5*(fabs((f64)x)+fabs((f64)y)),Q0=al[z]+bl[z]+x-mg,Q1=ah[z]+bh[z]+y+mg;
      if(mask&bP()){if(Q0>q.qHi||Q1<q.qLo)return false;if(Q1<=q.qHi&&Q0>=q.qLo)mask&=~bP();}
      if(mask&bO()){int t=cT();f64 T0=c.T0+al[t]+bl[t],T1=c.T0+ah[t]+bh[t];f64 mn=max(0.0,max(Q0,-Q1)),mx=max(fabs(Q0),fabs(Q1));if(q.omK*T1*(e1+q.dE)*(1+1e-12)<mn)return false;if(T0>=0&&e0>=q.dE&&q.omK*T0*(e0-q.dE)*(1-1e-12)>=mx)mask&=~bO();}}
    return true; }
  void leaf(const Half&A,const Half&B,int a,int b,u32 mask,const Con&c,Loc&lo)const{ int a0=A.lo[a],a1=A.hi[a],b0=B.lo[b],n=B.hi[b]-b0;lo.tested+=(f64)(a1-a0)*n;alignas(64) i32 m[256],am[256],Q[256];const int J=A.J;const f64 dE=q.dE;
    for(int i=a0;i<a1;i++){ for(int j=0;j<n;j++){m[j]=-1;am[j]=0;}auto any=[&]{i32 z=0;for(int j=0;j<n;j++)z|=m[j];return z!=0;};bool ok=true;
      for(int f=0;f<=L&&ok;f++)if(mask>>f&1){const i32*__restrict x=(f?B.ln[f-1].data():B.t.data())+b0;const i32 s=f?A.ln[f-1][i]:A.t[i];const i32 l=Engine::cl(ceil(c.LO[f]-s)),h=Engine::cl(floor(c.HI[f]-s));for(int j=0;j<n;j++)m[j]&=-(i32)((x[j]>=l)&(x[j]<=h));ok=any();if(const f64 w_=f?(f64)q.lin[f-1].D:0){const i32 jl=Engine::cl(ceil(c.LO[f]+w_-s)),jh=Engine::cl(floor(c.HI[f]-w_-s));for(int j=0;j<n;j++)am[j]|=1^(i32)((x[j]>=jl)&(x[j]<=jh));}} if(!ok)continue;
      alignas(64) i32 en[256];if((mask&(bE()|bO()))||q.lam){const i32*__restrict x=B.en.data()+b0;const i32*__restrict t=B.t.data()+b0;const i32 z=A.en[i],r=q.N-A.t[i];const i32*ET=q.entT.data();for(int j=0;j<n;j++){int u=r-t[j];en[j]=z+x[j]+(u>0?ET[u]:0);}if(mask&bE()){const i32 l=q.entOut,l2=q.entIn;for(int j=0;j<n;j++){m[j]&=-(i32)(en[j]>=l);am[j]|=(i32)(en[j]<l2);}if(!any())continue;}}
      for(int v=0;v<V&&ok;v++)if(mask>>(1+L+v)&1){const i32*__restrict x=B.s1[v].data()+b0;const f64*__restrict y=B.s2[v].data()+b0;const f64 S1=A.s1[v][i],S2=A.s2[v][i],N=q.N,Y=c.Y[v],kh=q.var[v].khi,kl=q.var[v].klo;if(q.var[v].rel==2)for(int j=0;j<n;j++){f64 s=S1+x[j],VV=N*(S2+y[j])-s*s,g=(Y+s)*(Y+s),h_=g*((f64)en[j]+dE),l_=g*((f64)en[j]-dE);const i32 pos=(VV<=kh*h_)&(VV>=kl*l_),sure=(VV<=kh*l_)&(VV>=kl*h_);m[j]&=-pos;am[j]|=pos&(sure^1);}else if(q.var[v].rel)for(int j=0;j<n;j++){f64 s=S1+x[j],VV=N*(S2+y[j])-s*s,g=(Y+s)*(Y+s);m[j]&=-(i32)((VV<=kh*g)&(VV>=kl*g));}else for(int j=0;j<n;j++){f64 s=S1+x[j],VV=N*(S2+y[j])-s*s;m[j]&=-(i32)((VV<=kh)&(VV>=kl));}ok=any();} if(!ok)continue;
      if(mask&(bP()|bO())){const i32*__restrict g=&A.g[(size_t)i*J]-(c.p+1);const i32*__restrict e1=B.e1.data()+b0;const i32*__restrict e2=B.e2.data()+b0;const i32*__restrict n1=B.n1.data()+b0;const i32*__restrict n2=B.n2.data()+b0;const i32*__restrict qo=B.qo.data()+b0;const i32 q0=A.qo[i];if(q.m==5)for(int j=0;j<n;j++)Q[j]=q0+qo[j]+n1[j]*g[e1[j]]+n2[j]*g[e2[j]];else for(int j=0;j<n;j++)Q[j]=q0+qo[j]+n1[j]*g[e1[j]];
        if(mask&bP()){const i32 l=Engine::cl(ceil(q.qLo)),h=Engine::cl(floor(q.qHi));for(int j=0;j<n;j++)m[j]&=-(i32)((Q[j]>=l)&(Q[j]<=h));} if(mask&bO()){const i32*__restrict x=B.tau.data()+b0;const f64 T0=c.T0+A.tau[i],Kq=q.omK;for(int j=0;j<n;j++){const f64 a=(T0+x[j])*Kq,r_=fabs((f64)Q[j]);const i32 pos=a*((f64)en[j]+dE)>=r_,sure=a*((f64)en[j]-dE)>=r_;m[j]&=-pos;am[j]|=pos&(sure^1);}}}
      if(mask&bG()){const auto&y=q.lin[q.gL].c;const i32*x=B.ln[q.gL].data()+b0;const i64 S0=(i64)q.N*y[c.p]+A.ln[q.gL][i];int u=c.p,w=c.p;auto up_=[&](int e,int&lo_,int&hi_){if(e>=0){if(y[e]<y[lo_])lo_=e;if(y[e]>y[hi_])hi_=e;}};up_(A.e1[i],u,w);up_(A.e2[i],u,w);for(int j=0;j<n;j++)if(m[j]){int a_=u,b_=w;up_(B.e1[b0+j],a_,b_);up_(B.e2[b0+j],a_,b_);const i64*g=&q.gW[2*((size_t)a_*q.E+b_)];const i64 S=S0+x[j];m[j]=-(i32)(S>=g[0]&&S<=g[1]);}}
      for(int j=0;j<n;j++)if(m[j]&&am[j]){int e_[9],n_[9],z=0;auto put=[&](int a,int b){if(a>=0){e_[z]=a;n_[z]=b;z++;}};put(A.e1[i],A.n1[i]);put(A.e2[i],A.n2[i]);put(B.e1[b0+j],B.n1[b0+j]);put(B.e2[b0+j],B.n2[b0+j]);put(c.p,q.N-A.t[i]-B.t[b0+j]);if(n_[z-1]>=q.nmin&&n_[z-1]<=q.nmax&&!passes(q,e_,n_))m[j]=0;}
      i32 k=0;for(int j=0;j<n;j++)k-=m[j];lo.cnt+=k; } }
  void rec(const Half&A,const Half&B,int a,int b,u32 mask,const Con&c,Loc&lo){ lo.nodes++;if(((u64)lo.nodes&0x3FFF)==0&&wall()-T_0>P.limitS)stop=true;if(stop.load(memory_order_relaxed))return;if(!node(A,B,a,b,mask,c))return;f64 ca=A.hi[a]-A.lo[a],cb=B.hi[b]-B.lo[b];if(!mask){lo.cnt+=ca*cb;lo.full+=ca*cb;return;}bool la=A.le[a]<0,lb=B.le[b]<0;
    if(la&&lb){leaf(A,B,a,b,mask,c,lo);return;} if(lb||(!la&&ca>=cb)){rec(A,B,A.le[a],b,mask,c,lo);rec(A,B,A.ri[a],b,mask,c,lo);}else{rec(A,B,a,B.le[b],mask,c,lo);rec(A,B,a,B.ri[b],mask,c,lo);} }
  Result run(){ Result R;T_0=wall();f64 c0=cpus();int sa,sc,sb;Engine::parts(q.m,sa,sc,sb);if(sc){fprintf(stderr,"rival: m<=5\n");exit(3);}if(P.leaf>256)P.leaf=256;order(ord[0],sa,true);order(ord[1],sb,false);f64 tb=wall()-T_0;Loc tot;
    u32 all=(1u<<(1+L+V))-1;if(q.ent)all|=bE();if(q.pair)all|=bP();if(q.omega)all|=bO();if(q.gL>=0)all|=bG();
    for(int p=sa;p<q.E-sb&&!stop;p++){ f64 t1=wall();Con c;c.p=p;c.T0=q.omega?(f64)q.N*q.T[p]:0;for(int f=0;f<=L;f++){f64 l=f?q.lin[f-1].LO:q.N-q.nmax,h=f?q.lin[f-1].HI:q.N-q.nmin,z=f?(f64)q.N*q.lin[f-1].c[p]:0;c.LO[f]=l<=-INFV?-INFV:l-z;c.HI[f]=h>=INFV?INFV:h-z;}
      for(int v=0;v<V;v++){const Var&w=q.var[v];c.Y[v]=(f64)q.N*w.y[p];c.rel[v]=w.rel;c.lam[v]=w.rel==2;c.hasH[v]=w.khi<INFV;c.hasL[v]=w.klo>-INFV;f64 a=w.rel?w.khi*(w.rel==2?q.smax():1):0,b=w.rel?w.klo*(w.rel==2?q.smax():1):0;if(!c.hasH[v])a=0;if(!c.hasL[v])b=0;c.kh[v]=a;c.kl[v]=b;c.ch[v]=w.rel?a*c.Y[v]*c.Y[v]:w.khi;c.cl_[v]=w.rel?b*c.Y[v]*c.Y[v]:w.klo;f64 d=0,y=0;for(i64 x:w.y){d=max(d,fabs((f64)(x-w.y[p])));y=max(y,fabs((f64)x));}f64 k=max(fabs(a),fabs(b)),N2=(f64)q.N*q.N;c.mg[v]=1e-13*(4*N2*d*d*(1+k)+4*k*N2*y*(d+y))+1e-6;}
      Half A,B;
      #pragma omp parallel sections num_threads(min(2,P.threads))
      {
        #pragma omp section
        half(A,ord[0],p,true,c);
        #pragma omp section
        half(B,ord[1],p,false,c);
      }
      tb+=wall()-t1;if(!A.n||!B.n)continue; struct Tk{int a,b;};vector<Tk>tk{{0,0}};size_t want=256*P.threads;while(tk.size()<want){vector<Tk>nx;bool ch=false;for(auto&t:tk){f64 ca=A.hi[t.a]-A.lo[t.a],cb=B.hi[t.b]-B.lo[t.b];bool la=A.le[t.a]<0,lb=B.le[t.b]<0;if(la&&lb){nx.push_back(t);continue;}u32 k=all;ch=true;tot.nodes++;if(!node(A,B,t.a,t.b,k,c))continue;if(!k){tot.cnt+=ca*cb;tot.full+=ca*cb;continue;}if(lb||(!la&&ca>=cb)){nx.push_back({A.le[t.a],t.b});nx.push_back({A.ri[t.a],t.b});}else{nx.push_back({t.a,B.le[t.b]});nx.push_back({t.a,B.ri[t.b]});}}tk.swap(nx);if(!ch)break;}
      #pragma omp parallel num_threads(P.threads)
      { Loc lo;
        #pragma omp for schedule(dynamic,1) nowait
        for(size_t i=0;i<tk.size();i++)rec(A,B,tk[i].a,tk[i].b,all,c,lo);
        #pragma omp critical
        {tot.cnt+=lo.cnt;tot.full+=lo.full;tot.nodes+=lo.nodes;tot.tested+=lo.tested;} } }
    R.count=tot.cnt;R.library=q.library();R.st["node_pairs"]=tot.nodes;R.st["candidates_evaluated"]=tot.tested;R.st["counted_in_blocks"]=tot.full;R.st["rows"]=ord[0].e1.size();R.st["finished"]=stop?0:1;R.wallBuild=tb;R.wallTotal=wall()-T_0;R.cpu=cpus()-c0;return R; }
};
} // namespace cj
