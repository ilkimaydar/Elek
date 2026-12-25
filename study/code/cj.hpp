// cj.hpp - exact selection, counting and top-k over a composition library that is defined by a rule and never stored.
//
// Library  : all sets of m distinct elements of a pool of E, integer amounts nmin<=n_i<=nmax, sum n_i = N (fractions n_i/N).
// Aggregates (exact integers): linear sums S=sum n_i c_i; V=N*sum n_i y_i^2-(sum n_i y_i)^2; entropy table sum; Q=sum_{i<j} H_ij n_i n_j; max-min.
// Method   : elements e1<e2<[c]<p<e4<e5. p is the balance element, n_p=N-(all others). Free amounts x=(n1,n2|n4,n5).
//            Every linear sum is N*c_p+sum x_i (c_i-c_p): additive over the left pair and the right pair, so the extremes over a product of two
//            sets of pairs are sums of extremes. One table of element pairs with amount boxes ("tiles") serves all balance elements.
#pragma once
#include <bits/stdc++.h>
#include <omp.h>
#include <time.h>
#include "simd.hpp"
#ifdef CJ_ERR
#include <quadmath.h>
#endif
namespace cj {
using namespace std;
typedef int64_t i64; typedef int32_t i32; typedef uint32_t u32; typedef uint64_t u64; typedef float f32; typedef double f64;
static const f64 INFV=1e18; static const int MF=24;
static inline f32 dn(f64 x){ f32 f=(f32)x; return f-fabsf(f)*2e-7f; } static inline f32 up(f64 x){ f32 f=(f32)x; return f+fabsf(f)*2e-7f; } // outward rounding with margin
static inline f64 wall(){timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;} static inline f64 cpus(){timespec t;clock_gettime(CLOCK_PROCESS_CPUTIME_ID,&t);return t.tv_sec+1e-9*t.tv_nsec;}
static inline u64 mix(u64 x){x^=x>>33;x*=0xff51afd7ed558ccdULL;x^=x>>33;x*=0xc4ceb9fe1a85ec53ULL;x^=x>>33;return x;}
static inline u64 hashc(const int*e,const int*n,int m){u64 h=0;for(int i=0;i<m;i++)h+=mix(((u64)e[i]<<20)|(u64)n[i]|(0x5bd1e995ULL<<32));return mix(h);} // order free

struct Lin{vector<i64>c;f64 LO,HI;i64 D=0;vector<i64>x;i64 xLO=0,xHI=0;}; /* c: 32-bit coefficients with the outer limits LO, HI; D: width in which their rounding matters; x, xLO, xHI: the exact limit */ struct Var{vector<i64>y;int rel;f64 klo,khi;long double kloL,khiL;
#ifdef CJ_ERR
__float128 kloQ=0,khiQ=0;
#endif
}; /* rel 0: limits on V; 1: on V/S^2; 2: on V/(S^2 S_e), the rule "entropy over squared mismatch" */ struct Rng{vector<i64>y;i64 lo,hi;};
struct Query{ int E=0,m=0,N=0,nmin=1,nmax=0; vector<Lin>lin; vector<Var>var; vector<Rng>rng; bool ent=false; i64 entLo=0; bool pair=false; f64 qLo=0,qHi=0; bool omega=false; vector<i64>T; f64 omK=0; vector<i64>H; i64 tol=0; vector<i32>entT; vector<long double>entL; long double entA=0,omKL=0;
#ifdef CJ_ERR
__float128 omKQ=0;
#endif
 f64 dE=0; f32 omM=1e-6f; i32 entOut=0,entIn=0; /* entL: 1e8 phi(n) in long double; a table sum below entOut fails for sure, from entIn on it passes for sure */ vector<i64>obj; int topk=0; bool lam=false; int gL=-1; long double gLo=0,gHi=0; vector<i64>gW; // gL: linear sum whose window depends on the smallest and the largest atom (packing parameter)
  f64 library()const{ vector<f64>d(N+1,0);d[0]=1;for(int k=0;k<m;k++){vector<f64>e(N+1,0);for(int t=0;t<=N;t++)if(d[t]>0)for(int n=nmin;n<=min(nmax,N-t);n++)e[t+n]+=d[t];d.swap(e);}f64 r=1;for(int i=1;i<=m;i++)r=r*(E-m+i)/i;return floor(r+0.5)*d[N]; }
  bool wide()const{for(auto&l:lin)if(l.D)return true;return false;} bool needH()const{return pair||omega;} bool needE()const{return ent||omega||lam;} f64 smax()const{return 1e8*log((f64)m)+m+1;}
  static long double solid(long double s,long double r){return 1-sqrtl(((s+r)*(s+r)-r*r)/((s+r)*(s+r)));} long double gammaOf(i64 S,i64 lo,i64 hi)const{const long double r=(long double)S/N;return solid(lo,r)/solid(hi,r);} bool passGam(i64 S,i64 lo,i64 hi)const{const long double g=gammaOf(S,lo,hi);return g>=gLo&&g<=gHi;}
  // gamma falls strictly with the mean radius for a fixed pair (smallest, largest), so the rule is a window on S: found by bisection over the integers
  void gammaWindows(){const auto&y=lin[gL].c;gW.assign((size_t)E*E*2,0);for(int a=0;a<E;a++)for(int b=0;b<E;b++)if(y[a]<=y[b]){i64 l=y[a]*N,h=y[b]*N,x=l,z=h+1;while(x<z){i64 c=(x+z)/2;if(gammaOf(c,y[a],y[b])<=gHi)z=c;else x=c+1;}i64 A=x;x=l;z=h+1;while(x<z){i64 c=(x+z)/2;if(gammaOf(c,y[a],y[b])<gLo)z=c;else x=c+1;}gW[2*(a*E+b)]=A;gW[2*(a*E+b)+1]=x-1;}}
  static Query read(const char*fn){ Query q; ifstream f(fn); if(!f){fprintf(stderr,"cannot open %s\n",fn);exit(2);} string k; auto vec=[&](vector<i64>&v){v.resize(q.E);for(auto&x:v)f>>x;};
    while(f>>k){ if(k=="lib")f>>q.E>>q.m>>q.N>>q.nmin>>q.nmax; else if(k=="lin"){Lin l;f>>l.LO>>l.HI;vec(l.c);q.lin.push_back(l);} else if(k=="var"){Var v;string a,b;f>>v.rel>>a>>b;v.klo=strtod(a.c_str(),0);v.khi=strtod(b.c_str(),0);v.kloL=strtold(a.c_str(),0);v.khiL=strtold(b.c_str(),0);
#ifdef CJ_ERR
v.kloQ=strtoflt128(a.c_str(),0);v.khiQ=strtoflt128(b.c_str(),0);
#endif
vec(v.y);q.var.push_back(v);if(v.rel==2)q.lam=true;} else if(k=="linx"){Lin&l=q.lin.back();f>>l.D>>l.xLO>>l.xHI;vec(l.x);} else if(k=="gam"){Lin l;l.LO=-INFV;l.HI=INFV;f>>q.gLo>>q.gHi;vec(l.c);q.gL=q.lin.size();q.lin.push_back(l);} else if(k=="rng"){Rng r;f>>r.lo>>r.hi;vec(r.y);q.rng.push_back(r);}
      else if(k=="ent"){q.ent=true;f>>q.entLo;if(q.entA==0)q.entA=q.entLo;} else if(k=="entx"){string a;f>>a;q.entA=strtold(a.c_str(),0);} else if(k=="H"){q.H.resize((size_t)q.E*q.E);for(auto&x:q.H)f>>x;} else if(k=="tol")f>>q.tol; else if(k=="pair"){q.pair=true;f>>q.qLo>>q.qHi;} else if(k=="omega"){string a;q.omega=true;f>>a;q.omK=strtod(a.c_str(),0);q.omKL=strtold(a.c_str(),0);
#ifdef CJ_ERR
q.omKQ=strtoflt128(a.c_str(),0);
#endif
vec(q.T);} else if(k=="topk"){f>>q.topk;vec(q.obj);} else{fprintf(stderr,"unknown key %s\n",k.c_str());exit(2);} }
    q.entT.assign(q.N+1,0); q.entL.assign(q.N+1,0); for(int n=1;n<q.N;n++){const long double x=(long double)n/q.N;q.entL[n]=-x*logl(x)*1e8L;q.entT[n]=(i32)llroundl(q.entL[n]);} q.dE=0.5*q.m+0.01; { const f64 lo=(f64)q.entT[max(0,q.N-(q.m-1)*q.nmin)]+(q.m-1.0)*q.entT[min(q.N,q.nmin)]; q.omM=(f32)(1e-6+2*q.dE/max(lo,1.0)); q.entOut=(i32)min((long double)2000000000,ceill(q.entA-q.dE)); q.entIn=(i32)min((long double)2000000000,ceill(q.entA+q.dE)); } q.check(); if(q.gL>=0)q.gammaWindows(); return q; }
  // Every integer path has a guard. 32-bit lanes hold only differences to the balance element (or to the smallest value of the pool); squared terms and
  // variances are integers below 2^53 in doubles, so they are exact; a query that would leave these ranges is refused, never answered wrongly.
  static void span(const vector<i64>&c,i64&a,i64&b){a=LLONG_MAX;b=LLONG_MIN;for(i64 x:c){a=min(a,x);b=max(b,x);}}
  static void refuse(const char*why){fprintf(stderr,"refused: %s; use a coarser unit for this property\n",why);exit(4);}
  void check()const{ if(var.size()>4||rng.size()>4)refuse("more than four limits on spreads or on ranges"); auto lin32=[&](const vector<i64>&c,const char*w){i64 a,b;span(c,a,b);if((f64)(b-a)*2.0*N>2.0e9||max(fabs((f64)a),fabs((f64)b))*N>4.0e15)refuse(w);}; for(auto&l:lin){lin32(l.c,"values of a linear limit too large");if(l.x.size()){long double z=0;for(i64 v:l.x)z=max(z,fabsl((long double)v));if(z*N>4.0e18L)refuse("exact values of a linear limit too large");}} if(topk)lin32(obj,"values of the objective too large"); if(omega)lin32(T,"melting temperatures too large");
    for(auto&v:var){lin32(v.y,"values of a spread limit too large");i64 a,b;span(v.y,a,b);if(v.rel==2&&a<=0)refuse("the entropy over mismatch rule needs positive values");f64 r=(f64)(b-a),m=v.rel?max(fabs((f64)a),fabs((f64)b)):0;if((f64)N*N*max(r*r,m*m)>4.0e15)refuse("squares of a spread limit exceed 2^53");}
    if(needH()){f64 h=0;for(i64 x:H)h=max(h,fabs((f64)x));if((h+fabs((f64)tol))*N*N/2>2.0e9)refuse("pair values too large");if(tol%2)refuse("the tolerance of the pair values must be an even number of units");} if(omega){i64 a,b;span(T,a,b);if((f64)b*N*log((f64)m)*1.0e8>8.0e17)refuse("melting temperatures too large for Omega");} } };
static inline bool passVar(const Var&v,f64 S,f64 V){f64 b=v.rel?S*S:1.0;return V>=v.klo*b&&V<=v.khi*b;}
// one candidate, plain integer arithmetic, logarithms in long double, no shared code with the engines below. This is the definition of an answer; all methods send their doubtful candidates here.
// gap: smallest relative distance |left/right - 1| that a limit with a logarithm had
static bool passes(const Query&q,const int*e,const int*n,f64*gap=nullptr){ int m=q.m; long double en=0;if(q.needE())for(int a=0;a<m;a++)en+=q.entL[n[a]]; auto near_=[&](long double l,long double r){if(gap&&r>0){const f64 g=(f64)fabsl(l/r-1);if(g<*gap)*gap=g;}};
  for(auto&l:q.lin){i64 s=0;if(l.x.size()){for(int a=0;a<m;a++)s+=l.x[e[a]]*n[a];if(s<l.xLO||s>l.xHI)return false;continue;}for(int a=0;a<m;a++)s+=l.c[e[a]]*n[a];if((f64)s<l.LO||(f64)s>l.HI)return false;}
  for(auto&v:q.var){i64 V=0,S=0;for(int a=0;a<m;a++){S+=v.y[e[a]]*n[a];for(int b=a+1;b<m;b++){i64 d=v.y[e[a]]-v.y[e[b]];V+=d*d*n[a]*n[b];}} if(v.rel<2){if(!passVar(v,(f64)S,(f64)V))return false;}else{const long double b=(long double)S*S*en,x=V;if(v.khi<INFV)near_(v.khiL*b,x);if(v.klo>-INFV)near_(v.kloL*b,x);if((v.khi<INFV&&x>v.khiL*b)||(v.klo>-INFV&&x<v.kloL*b))return false;}}
  if(q.gL>=0){const auto&y=q.lin[q.gL].c;i64 S=0,x=LLONG_MIN,z=LLONG_MAX;for(int a=0;a<m;a++){S+=y[e[a]]*n[a];x=max(x,y[e[a]]);z=min(z,y[e[a]]);}if(!q.passGam(S,z,x))return false;}
  for(auto&r:q.rng){i64 x=LLONG_MIN,y=LLONG_MAX;for(int a=0;a<m;a++){x=max(x,r.y[e[a]]);y=min(y,r.y[e[a]]);}if(x-y<r.lo||x-y>r.hi)return false;}
  if(q.ent){near_(en,q.entA);if(en<q.entA)return false;}
  if(q.needH()){i64 Q=0;for(int a=0;a<m;a++)for(int b=a+1;b<m;b++)Q+=q.H[(size_t)e[a]*q.E+e[b]]*n[a]*n[b];i64 tP=0;if(q.tol)for(int a=0;a<m;a++)for(int b=a+1;b<m;b++)tP+=q.tol*n[a]*n[b];if(q.pair&&((f64)(Q-tP)<q.qLo||(f64)(Q+tP)>q.qHi))return false;
    if(q.omega){i64 T=0;for(int a=0;a<m;a++)T+=q.T[e[a]]*n[a];const long double l=(long double)T*en*q.omKL,r=(long double)(Q<0?-Q:Q)+tP;near_(l,r);if(!(l>=r))return false;}} return true; }
struct Result{ vector<vector<int>>items; f64 count=0,library=0; u64 hash=0; vector<pair<f64,u64>>top; f64 wallTotal=0,wallBuild=0,cpu=0; map<string,f64>st; };
// ---------------------------------------------------------------- oracle
static void oracleRec(const Query&q,int i,int from,int left,int*e,int*n,Result&o){ if(i==q.m-1){if(left<q.nmin||left>q.nmax)return;n[i]=left;for(int x=from;x<q.E;x++){e[i]=x;o.library++;if(passes(q,e,n)){o.count++;o.hash+=hashc(e,n,q.m);if(q.topk){i64 s=0;for(int a=0;a<q.m;a++)s+=q.obj[e[a]]*n[a];o.top.push_back({-(f64)s,hashc(e,n,q.m)});if((int)o.top.size()>4*q.topk+1000){nth_element(o.top.begin(),o.top.begin()+q.topk,o.top.end());o.top.resize(q.topk);}}}}return;}
  int r=q.m-1-i;for(int x=from;x<q.E-r;x++)for(int a=q.nmin;a<=min(q.nmax,left-r*q.nmin);a++){e[i]=x;n[i]=a;oracleRec(q,i+1,x+1,left-a,e,n,o);} }
static Result oracle(const Query&q){Result o;int e[8],n[8];f64 t=wall(),c=cpus();oracleRec(q,0,0,q.N,e,n,o);if(q.topk){sort(o.top.begin(),o.top.end());if((int)o.top.size()>q.topk)o.top.resize(q.topk);}o.wallTotal=wall()-t;o.cpu=cpus()-c;return o;}

// ================================================================ engine: join of pair tiles (method C) and boxes per element set (method A)
struct Params{int g=8;int threads=2;bool list=false;int print=0;bool noPrune=false;bool plain=false;bool kernel=true;f64 setPts=30000;bool proved=false;}; // proved: margins with a proof for the pair sum, Omega and the entropy over squared mismatch (switch CJ_PROVED); plain: ablation, interval bounds without centring for variance and pair terms
struct Engine{
  const Query&q; Params P; int L,V,R,F_,fT,fO; // functionals: 0 amount, 1..L linear, then T (omega), objective, then s1,s2 per variance
  f32 hMag=0; vector<i32>mxE,mnE; int W; vector<f32>phi,dphi; vector<f64>phiD,dphiD,aphiD; // phi, dphi: entropy term and slope at n=k/2; phiD, dphiD: the same rounded from 19 digits to doubles, aphiD: the slope with the absolute value of both of its terms
  struct TileT{int n=0;vector<i32>e1,e2,l1,l2,s1,s2;}tab[3]; // tab[1]: single elements, tab[2]: pairs, in cell order
  bool fast=false; vector<i32>phT; // fast: every variance of the query fits 32 bits, so the leaf kernels may be used; phT: entropy table with 16 zeros in front
  bool anyD=false;
  Engine(const Query&q_,Params p):q(q_),P(p){anyD=q.wide();L=q.lin.size();V=q.var.size();R=q.rng.size();F_=1+L;fT=q.omega?F_++:-1;fO=q.topk?F_++:-1; W=q.N+1; if(q.needH()){f64 h=1;for(i64 z:q.H)h=max(h,fabs((f64)z));hMag=(f32)(6.0*h*q.N);} mxE.assign(W*W,0);mnE=mxE;phi.assign(2*W+2,0);dphi=phi;for(int k=1;k<2*W+2;k++){f64 x=0.5*k/q.N;phi[k]=(f32)(-x*log(x)*1e8);dphi[k]=(f32)(-(log(x)+1)/q.N*1e8);} 
#ifdef CJ_ERR
phiQ.assign(2*W+2,0);dphiQ=phiQ;for(int k=1;k<2*W+2;k++){const __float128 x=0.5Q*k/q.N,g=logq(x);phiQ[k]=-x*g*1e8Q;dphiQ[k]=-(g+1)/q.N*1e8Q;}
#endif
phiD.assign(2*W+2,0);dphiD=phiD;aphiD=phiD;for(int k=1;k<2*W+2;k++){const long double x=0.5L*k/q.N,g=logl(x);phiD[k]=(f64)(-x*g*1e8L);dphiD[k]=(f64)(-(g+1)/q.N*1e8L);aphiD[k]=(f64)((fabsl(g)+1)/q.N*1e8L);}if(q.needE())for(int a=0;a<W;a++){i32 x=0,y=INT_MAX;for(int b=a;b<W;b++){x=max(x,q.entT[b]);y=min(y,q.entT[b]);mxE[a*W+b]=x;mnE[a*W+b]=y;}} if(F_+2*V>MF||1+L+V+4>31){fprintf(stderr,"too many constraints\n");exit(4);}
    fast=true;for(auto&v:q.var){i64 a,b;Query::span(v.y,a,b);if((f64)(b-a)*(b-a)*q.N*q.N>2.0e9||max(fabs((f64)a),fabs((f64)b))*q.N>1.6e7)fast=false;}phT.assign(16,0);phT.insert(phT.end(),q.entT.begin(),q.entT.end());phT.resize(phT.size()+16,0); }
  int nf()const{return F_+2*V;}
  inline i64 wid(int f)const{return f>0&&f<=L?q.lin[f-1].D:0;} // width of a linear limit in which the rounding of its coefficients matters
  inline i64 raw(int f,int e)const{ if(f==0)return 0; if(f<=L)return q.lin[f-1].c[e]; if(f==fT)return q.T[e]; if(f==fO)return q.obj[e]; return q.var[(f-F_)/2].y[e]; }
  inline i64 rel(int f,int e,int p)const{ if(e<0)return 0; if(f==0)return 1; i64 d=raw(f,e)-raw(f,p); return (f>=F_&&((f-F_)&1))?d*d:d; }
  inline void win(int f,f64&lo,f64&hi)const{ if(f==0){lo=q.N-q.nmax;hi=q.N-q.nmin;}else if(f<=L){lo=q.lin[f-1].LO;hi=q.lin[f-1].HI;}else{lo=-INFV;hi=INFV;} }
  // bits of undecided constraints: 0..L linear, L+1+v variance, then entropy, pair, omega
  int bV(int v)const{return L+1+v;} int bE()const{return L+1+V;} int bP()const{return L+2+V;} int bO()const{return L+3+V;}
  u32 allBits()const{u32 b=(1u<<(L+1+V))-1;if(q.ent)b|=1u<<bE();if(q.pair)b|=1u<<bP();if(q.omega)b|=1u<<bO();return b;}
  static vector<pair<int,int>> blocks(int lo,int hi,int g){vector<pair<int,int>>b;int a=lo;while(a<=hi){int s=g;while(s>hi-a+1)s/=2;b.push_back({a,s});a+=s;}return b;}
  // ---- tile table in kd order; cells are shaped like the query window (Proposition on cell shape)
  void makeTiles(int sz){ TileT&T=tab[sz]; int mx=min(q.nmax,q.N-(q.m-1)*q.nmin); auto B=blocks(q.nmin,mx,P.g); for(int e1=0;e1<q.E;e1++){ if(sz==1){for(auto&b:B){T.e1.push_back(e1);T.e2.push_back(-1);T.l1.push_back(b.first);T.s1.push_back(b.second);T.l2.push_back(0);T.s2.push_back(1);}} else for(int e2=e1+1;e2<q.E;e2++)for(auto&b:B)for(auto&c:B){if(b.first+c.first>q.N-(q.m-2)*q.nmin)break;T.e1.push_back(e1);T.e2.push_back(e2);T.l1.push_back(b.first);T.s1.push_back(b.second);T.l2.push_back(c.first);T.s2.push_back(c.second);} }
    int n=T.n=T.e1.size(); vector<vector<f32>>ct; auto feat=[&](function<f64(int)>c,f64 norm){vector<f32>v(n);f64 a=1e300,b=-1e300;for(int i=0;i<n;i++){f64 x=c(T.e1[i])*(T.l1[i]+0.5*(T.s1[i]-1))+(T.e2[i]>=0?c(T.e2[i])*(T.l2[i]+0.5*(T.s2[i]-1)):0);v[i]=x;a=min(a,x);b=max(b,x);} f64 w=norm>0?max(norm,0.02*(b-a)):0.5*(b-a);if(w<=0)return;for(auto&x:v)x=(x-a)/w;ct.push_back(v);};
    feat([](int){return 1.0;},0);
    for(int f=1;f<=L;f++){f64 lo,hi;win(f,lo,hi);if(lo<=-INFV&&hi>=INFV)continue;bool two=lo>-INFV&&hi<INFV;f64 t=(two?0.5*(lo+hi):(lo>-INFV?lo:hi))/q.N;feat([&,f,t](int e){return (f64)raw(f,e)-t;},two?hi-lo:0);}
    for(int v=0;v<V;v++){const Var&w=q.var[v];f64 mu=0;for(i64 y:w.y)mu+=y;mu/=q.E;f64 k=w.khi<INFV?w.khi:w.klo;if(w.rel==2)k*=q.smax();f64 sd=w.rel?sqrt(k)*mu*q.N:sqrt(k);feat([&,mu](int e){return w.y[e]-mu;},sd);feat([&,mu](int e){return (w.y[e]-mu)*(w.y[e]-mu);},max(1.0,sd*sd/q.N));}
    if(fO>0)feat([&](int e){return (f64)raw(fO,e);},0);
    if(q.ent||q.lam){vector<f32>v(n);f32 a=1e30f,b=-1e30f;for(int i=0;i<n;i++){auto h=[&](int l,int s){return 0.5f*(mxE[l*W+l+s-1]+mnE[l*W+l+s-1]);};f32 x=h(T.l1[i],T.s1[i])+(T.e2[i]>=0?h(T.l2[i],T.s2[i]):0);v[i]=x;a=min(a,x);b=max(b,x);}if(b>a){for(auto&x:v)x=(x-a)/(0.5f*(b-a));ct.push_back(v);}}
    vector<int>id(n);iota(id.begin(),id.end(),0); function<void(int,int)>rec=[&](int a,int b){int s=b-a;if(s<=16)return;int bd=0;f32 bw=-1;for(size_t d=0;d<ct.size();d++){const f32*c=ct[d].data();f32 x=1e30f,y=-1e30f;for(int i=a;i<b;i++){f32 v=c[id[i]];x=min(x,v);y=max(y,v);}if(y-x>bw){bw=y-x;bd=d;}} int u=s>256?256:16;int h=(s/2+u-1)/u*u;if(h>=s)h=s/2;const f32*c=ct[bd].data();nth_element(id.begin()+a,id.begin()+a+h,id.begin()+b,[c](int i,int j){return c[i]<c[j];});rec(a,a+h);rec(a+h,b);}; if(!ct.empty())rec(0,n);
    auto pm=[&](vector<i32>&v){vector<i32>w(n);for(int i=0;i<n;i++)w[i]=v[id[i]];v.swap(w);};pm(T.e1);pm(T.e2);pm(T.l1);pm(T.l2);pm(T.s1);pm(T.s2); }
  // ---- one side of the join for one balance element: valid tiles in cell order with bounds on three levels (1, 16, 256 tiles)
  struct Lev{int n=0;vector<f32>lo[MF],hi[MF],el,eh;vector<f32>xl[4],xh[4],nl[4],nh[4];vector<i32>idx;vector<f64>cnt;};
  struct Side{int n=0;vector<i32>tid;Lev v[3];f64 mn[MF],mx[MF];};
  void bound(const TileT&T,const vector<i32>&id,int p,int f,vector<f32>&lo,vector<f32>&hi)const{ vector<f64>r(q.E+1,0);for(int e=0;e<q.E;e++)r[e]=(f64)rel(f,e,p);const f64*rr=r.data();int n=id.size(),E=q.E;const i32*I=id.data();for(int i=0;i<n;i++){int t=I[i];int a=T.e1[t],b=T.e2[t];f64 c1=rr[a],c2=rr[b<0?E:b];f64 u=c1*T.l1[t],v=u+c1*(T.s1[t]-1),w=c2*T.l2[t],z=w+c2*(T.s2[t]-1);lo[i]=dn((u<v?u:v)+(w<z?w:z));hi[i]=up((u>v?u:v)+(w>z?w:z));} }
  void buildSide(Side&S,int sz,int p,bool left,const Side*o)const{ // o: finished other side, used to drop tiles that cannot meet any partner
    const TileT&T=tab[sz]; S.tid.clear(); for(int t=0;t<T.n;t++){int a=T.e1[t],b=T.e2[t];if(left?((b<0?a:b)<p):(a>p))S.tid.push_back(t);} int K=nf();
    auto pass=[&](Lev&v){int n=S.tid.size(),m=(n+15)/16*16;v.n=n;for(int f=0;f<K;f++){v.lo[f].assign(m,INFINITY);v.hi[f].assign(m,-INFINITY);bound(T,S.tid,p,f,v.lo[f],v.hi[f]);}};
    pass(S.v[0]); if(o&&!P.noPrune){ int n=S.tid.size();vector<char>ok(n,1);for(int f=0;f<=L;f++){f64 lo,hi;win(f,lo,hi);f64 c=f?(f64)q.N*raw(f,p):0;f64 h=hi>=INFV?1e300:hi-c-o->mn[f],l=lo<=-INFV?-1e300:lo-c-o->mx[f];const f32*a=S.v[0].lo[f].data(),*b=S.v[0].hi[f].data();for(int i=0;i<n;i++)ok[i]&=!((f64)a[i]>h||(f64)b[i]<l);} int k=0;for(int i=0;i<n;i++)if(ok[i]){S.tid[k]=S.tid[i];for(int f=0;f<K;f++){S.v[0].lo[f][k]=S.v[0].lo[f][i];S.v[0].hi[f][k]=S.v[0].hi[f][i];}k++;} S.tid.resize(k);int m=(k+15)/16*16;for(int f=0;f<K;f++){S.v[0].lo[f].resize(m);S.v[0].hi[f].resize(m);for(int i=k;i<m;i++){S.v[0].lo[f][i]=INFINITY;S.v[0].hi[f][i]=-INFINITY;}}S.v[0].n=k; }
    int n=S.n=S.tid.size(); Lev&v0=S.v[0]; int m0=(n+15)/16*16; v0.idx.assign(m0,0);v0.cnt.assign(m0,0); for(int i=0;i<n;i++){int t=S.tid[i];v0.idx[i]=T.e2[t]<0?T.e1[t]:T.e2[t];v0.cnt[i]=(f64)T.s1[t]*T.s2[t];}
    const bool sE=q.ent||q.lam; if(sE){v0.el.assign(m0,1e30f);v0.eh.assign(m0,-1e30f);for(int i=0;i<n;i++){int t=S.tid[i];auto r=[&](const vector<i32>&M,int l,int s){return (f64)M[l*W+l+s-1];};v0.el[i]=dn(r(mnE,T.l1[t],T.s1[t])+r(mnE,T.l2[t],T.s2[t]));v0.eh[i]=up(r(mxE,T.l1[t],T.s1[t])+r(mxE,T.l2[t],T.s2[t]));}}
    for(int r=0;r<R;r++){auto A=[&](vector<f32>&x,f32 d){x.assign(m0,d);};A(v0.xl[r],1e30f);A(v0.xh[r],-1e30f);A(v0.nl[r],1e30f);A(v0.nh[r],-1e30f);for(int i=0;i<n;i++){int t=S.tid[i];f32 a=q.rng[r].y[T.e1[t]],b=T.e2[t]<0?a:(f32)q.rng[r].y[T.e2[t]];v0.xl[r][i]=v0.xh[r][i]=max(a,b);v0.nl[r][i]=v0.nh[r][i]=min(a,b);}}
    for(int l=1;l<3;l++){ Lev&a=S.v[l-1],&b=S.v[l];int k=(a.n+15)/16,m=(k+15)/16*16;b.n=k; auto agg=[&](vector<f32>&d,const vector<f32>&s,bool mn){d.assign(m,mn?INFINITY:-INFINITY);for(int i=0;i<k;i++){f32 x=s[16*i];for(int j=1;j<16;j++)x=mn?min(x,s[16*i+j]):max(x,s[16*i+j]);d[i]=x;}}; for(int f=0;f<K;f++){agg(b.lo[f],a.lo[f],true);agg(b.hi[f],a.hi[f],false);} if(sE){agg(b.el,a.el,true);agg(b.eh,a.eh,false);} for(int r=0;r<R;r++){agg(b.xl[r],a.xl[r],true);agg(b.xh[r],a.xh[r],false);agg(b.nl[r],a.nl[r],true);agg(b.nh[r],a.nh[r],false);}
      b.cnt.assign(m,0);b.idx.assign(m,0);for(int i=0;i<k;i++){f64 c=0;int x=1<<30;for(int j=16*i;j<min(a.n,16*i+16);j++){c+=a.cnt[j];x=min(x,a.idx[j]);}b.cnt[i]=c;b.idx[i]=x;} }
    for(int f=0;f<K;f++){f64 a=1e300,b=-1e300;const Lev&t=S.v[2];for(int i=0;i<t.n;i++){a=min(a,(f64)t.lo[f][i]);b=max(b,(f64)t.hi[f][i]);}S.mn[f]=a;S.mx[f]=b;} }
  struct Outer{int p=0,nf=0,c[3]={-1,-1,-1},nc[3]={0,0,0};}; // balance element p; components beyond five: fixed elements c[0]<c[1]<c[2]<p with their amounts
  struct OC{ Outer o; f64 LO[MF],HI[MF],sh[MF]; int Np; f64 Yv[4]; i32 ke,iq0; f64 keD; }; // windows after removing constants; entropy and pair sum of the fixed part
  inline i32 hh(int i,int j)const{return(i<0||j<0)?0:(i32)q.H[(size_t)i*q.E+j];}
  OC outer(const Outer&o)const{OC x;x.o=o;x.Np=q.N;x.ke=0;x.iq0=0;{long double z=0;for(int k=0;k<o.nf;k++)z+=q.entL[o.nc[k]];x.keD=(f64)z;}for(int k=0;k<o.nf;k++)x.Np-=o.nc[k];for(int f=0;f<nf();f++){f64 lo,hi;win(f,lo,hi);x.sh[f]=0;for(int k=0;k<o.nf;k++)x.sh[f]+=(f64)o.nc[k]*rel(f,o.c[k],o.p);f64 c=((f>0&&f<F_)?(f64)q.N*raw(f,o.p):0)+x.sh[f];x.LO[f]=lo<=-INFV?-INFV:lo-c;x.HI[f]=hi>=INFV?INFV:hi-c;}for(int v=0;v<V;v++)x.Yv[v]=(f64)q.N*q.var[v].y[o.p];
    for(int k=0;k<o.nf;k++){x.ke+=q.entT[o.nc[k]];if(q.needH()){x.iq0+=x.Np*o.nc[k]*hh(o.c[k],o.p);for(int l=k+1;l<o.nf;l++)x.iq0+=hh(o.c[k],o.c[l])*o.nc[k]*o.nc[l];}}return x;}
  // calls f for every choice of the amounts nc[k..] that leaves between nmin and nmax for each of the other five components
  template<class F>void amounts(Outer&o,int k,int left,const F&f)const{ if(k==o.nf){if(left>=5*q.nmin&&left<=5.0*q.nmax)f(o);return;}for(int n=q.nmin;n<=min(q.nmax,left-(5+o.nf-1-k)*q.nmin);n++){o.nc[k]=n;amounts(o,k+1,left-n,f);} }
  inline i32 ic(int e,const OC&c)const{ if(e<0)return 0;i32 h=hh(e,c.o.p),r=c.Np*h;for(int k=0;k<c.o.nf;k++)r+=c.o.nc[k]*(hh(e,c.o.c[k])-hh(c.o.c[k],c.o.p));return r; } // linear coefficient of a free amount in the pair sum
  struct Thr{f32 oh[MF],ol[MF],ih[MF],il[MF];f32 a1l[4],a1h[4],a2l[4],a2h[4];f32 xl[4],xh[4],nl[4],nh[4];f32 ohi,el,eh;int tl,th;};
  void thr(Thr&t,const Lev&A,int i,const OC&c)const{ for(int f=0;f<=L;f++){f64 al=A.lo[f][i],ah=A.hi[f][i];t.oh[f]=c.HI[f]>=INFV?INFINITY:up(c.HI[f]-al);t.ol[f]=c.LO[f]<=-INFV?-INFINITY:dn(c.LO[f]-ah);const f64 w=(f64)wid(f);t.ih[f]=c.HI[f]>=INFV?INFINITY:dn(c.HI[f]-w-ah);t.il[f]=c.LO[f]<=-INFV?-INFINITY:up(c.LO[f]+w-al);}
    if(q.ent||q.lam){const f64 k=c.ke;t.el=dn(A.el[i]+k);t.eh=up(A.eh[i]+k);t.tl=(int)lrintf(A.lo[0][i]);t.th=(int)lrintf(A.hi[0][i]);}
    for(int v=0;v<V;v++){int f=F_+2*v;t.a1l[v]=dn(A.lo[f][i]+c.sh[f]);t.a1h[v]=up(A.hi[f][i]+c.sh[f]);t.a2l[v]=dn(A.lo[f+1][i]+c.sh[f+1]);t.a2h[v]=up(A.hi[f+1][i]+c.sh[f+1]);}
    for(int r=0;r<R;r++){f32 x=q.rng[r].y[c.o.p],n=x;for(int k=0;k<c.o.nf;k++){const f32 y=q.rng[r].y[c.o.c[k]];x=max(x,y);n=min(n,y);}t.xl[r]=max(A.xl[r][i],x);t.xh[r]=max(A.xh[r][i],x);t.nl[r]=min(A.nl[r][i],n);t.nh[r]=min(A.nh[r][i],n);} if(fO>0)t.ohi=up((f64)A.hi[fO][i]+c.sh[fO]+(f64)q.N*raw(fO,c.o.p)); }
  // 16 cells of B against one cell of A: returns lanes that can hold an answer; dec = lanes for which every interval-testable constraint is satisfied by all pairs
  inline u32 test16(const Thr&t,const Lev&B,int j,const OC&c,u32&dec,f32 tau,bool linearOnly=false)const{ u32 dead=0,und=0;
    for(int f=0;f<=L;f++){F16 bl=ldf(&B.lo[f][j]),bh=ldf(&B.hi[f][j]);dead|=gt(bl,F(t.oh[f]))|lt(bh,F(t.ol[f]));if(dead==0xFFFF)return 0;und|=gt(bh,F(t.ih[f]))|lt(bl,F(t.il[f]));}
    if(linearOnly){dec=0;return ~dead&0xFFFF;}
    alignas(64) f32 pl[16],ph[16]; if(q.ent||q.lam){ for(int v=0;v<16;v++){pl[v]=ph[v]=0;if(dead>>v&1)continue;const int nh=min(q.nmax,c.Np-t.tl-(int)lrintf(B.lo[0][j+v])),nl=max(q.nmin,c.Np-t.th-(int)lrintf(B.hi[0][j+v]));if(nl>nh){dead|=1u<<v;continue;}pl[v]=(f32)mnE[nl*W+nh];ph[v]=(f32)mxE[nl*W+nh];}
      if(dead==0xFFFF)return 0; const F16 eL=(F(t.el)+ldf(&B.el[j])+ldf(pl))*F(1-1e-6f),eH=fmin16((F(t.eh)+ldf(&B.eh[j])+ldf(ph))*F(1+1e-6f),F((f32)(q.smax()*(1+1e-6))));stf(pl,eL);stf(ph,eH); if(q.ent){dead|=lt(eH,F(dn((f64)q.entA-q.dE)));und|=lt(eL,F(up((f64)q.entA+q.dE)));if((dead&0xFFFF)==0xFFFF)return 0;} }
    for(int v=0;v<V;v++){ const Var&w=q.var[v];int f=F_+2*v;const F16 N=F((f32)q.N),Y=F((f32)c.Yv[v]),e1=F(1+4e-6f),e2=F(1-4e-6f);F16 sl=F(t.a1l[v])+ldf(&B.lo[f][j]),sh=F(t.a1h[v])+ldf(&B.hi[f][j]),l2=N*(F(t.a2l[v])+ldf(&B.lo[f+1][j])),h2=N*(F(t.a2h[v])+ldf(&B.hi[f+1][j])),ul=Y+sl,uh=Y+sh;
      for(int s=0;s<2;s++){f64 K=s?w.klo:w.khi;if(s?K<=-INFV:K>=INFV)continue;if(w.rel==2){ // G(x) = x^2 + k (x + Y)^2 over [sl, sh], k per lane
          const F16 kL=F((f32)K)*fmax16(ldf(pl)-F((f32)q.dE),F(0)),kH=F((f32)K)*(ldf(ph)+F((f32)q.dE)); auto G2=[&](F16 k_,F16&mx_,F16&mn_){mx_=fmax16(sl*sl+k_*ul*ul,sh*sh+k_*uh*uh);alignas(64) f32 a_[16],b_[16],q_[16],r_[16];stf(a_,sl);stf(b_,sh);stf(q_,k_);const f32 y_=(f32)c.Yv[v];for(int i=0;i<16;i++){f32 z=-q_[i]*y_/(1+q_[i]);z=z<a_[i]?a_[i]:(z>b_[i]?b_[i]:z);r_[i]=z*z+q_[i]*(z+y_)*(z+y_);}mn_=ldf(r_);};
          F16 mxH,mnH,mxL,mnL;G2(kH,mxH,mnH);G2(kL,mxL,mnL);if(!s){dead|=gt(l2*e2,mxH*e1);und|=~le(h2*e1,mnL*e2);}else{dead|=lt(h2*e1,mnL*e2);und|=~ge(l2*e2,mxH*e1);}continue;}const F16 k=F(w.rel?(f32)K:0),ka=F(w.rel?0:(f32)K);F16 mg=fmax16(sl*sl+k*ul*ul,sh*sh+k*uh*uh)+ka;const f32 vx=w.rel?(f32)(-K*c.Yv[v]/(1+K)):0;F16 vv=fmin16(fmax16(F(vx),sl),sh),uv=Y+vv,mn=vv*vv+k*uv*uv+ka;
        if(!s){dead|=gt(l2*e2,mg*e1);und|=~le(h2*e1,mn*e2);}else{dead|=lt(h2*e1,mn*e2);und|=~ge(l2*e2,mg*e1);}} if((dead&0xFFFF)==0xFFFF)return 0; }
    for(int r=0;r<R;r++){F16 rl=fmax16(F(t.xl[r]),ldf(&B.xl[r][j]))-fmin16(F(t.nh[r]),ldf(&B.nh[r][j])),rh=fmax16(F(t.xh[r]),ldf(&B.xh[r][j]))-fmin16(F(t.nl[r]),ldf(&B.nl[r][j]));const F16 wl=F((f32)q.rng[r].lo),wh=F((f32)q.rng[r].hi);dead|=gt(rl,wh)|lt(rh,wl);und|=gt(rh,wh)|lt(rl,wl);}
    if(fO>0)dead|=le(F(t.ohi)+ldf(&B.hi[fO][j]),F(tau)); u32 a=~dead&0xFFFF;dec=a&~und;return a; }
  // ---------------- a pair of tiles: at most four free amounts; boxes are split into 16 children per step
  struct Heap{int k;mutex mu;vector<pair<f64,u64>>h;atomic<f32>tau{-INFINITY};void push(f64 s,u64 id){lock_guard<mutex>g(mu);if((int)h.size()==k&&!(s>-h.front().first))return;h.push_back({-s,id});push_heap(h.begin(),h.end());if((int)h.size()>k){pop_heap(h.begin(),h.end());h.pop_back();}if((int)h.size()==k)tau.store(nextafterf((f32)(-h.front().first),-INFINITY)-fabsf((f32)h.front().first)*2e-7f,memory_order_relaxed);}};
  struct Loc{vector<vector<int>>items;f64 cnt=0,cand=0,boxes=0,full=0,pt=0,gt=0,stt=0,ts=0,k4=0,pre=0,wh=0,rx=0,gap=1e9;u64 hash=0;}; // rx: candidates settled with long double logarithms, gap: closest of them to its limit (relative)
  // ---------------- a pair of tiles = a box of at most four free amounts x_i in [l_i,l_i+s_i). Every step halves each range: 16 children, one SIMD lane each.
  // All offsets of the children depend only on the tile pair and the depth, so they are computed once per depth (Lv).
  struct Lv{ int hs[4],w[4];u32 dead0;bool leaf;f64 cc; alignas(64) i32 off[MF][16];i64 wl[MF],wh[MF]; alignas(64) f32 X[4][16],G[4][16];f32 r[4],ra,rb; f32 vz[4],vr[4][4];f64 vc1[4],vc2[4]; alignas(64) f64 off2[4][16]; alignas(64) f32 off2f[4][16]; };
  struct PC{ int e[4],s[4]; i32 a[MF][4]; f64 sq[4][4]; // sq: (y_i-y_p)^2, up to 2^53 and therefore not in the 32-bit lanes
    f32 hM[6],hd[4],hc[4],hq0; i32 iM[6],id_[4],ic[4],iq0; const OC*c; bool rngOk; int nl; i64 gA,gB; bool k4; alignas(64) i32 R4[MF][16],L4[MF][16]; Lv lv[8]; }; // R4, L4: offsets of the 4 x 4 right and left amounts of a box of side 4
  struct SL{ i64 hi[16],lo[16],s1[4],s2[4],T,O; }; // slack of the linear windows and running sums at the lower corner of the box
  static inline i32 cl(i64 x){return x>2000000000LL?2000000000:(x<-2000000000LL?-2000000000:(i32)x);}
  static inline i32 cl(f64 x){return x>2.0e9?2000000000:(x<-2.0e9?-2000000000:(i32)x);}
  void ctx(PC&x,const int*e,const int*sz,const OC&c)const{ x.c=&c;x.nl=0;x.k4=false;int p=c.o.p;for(int i=0;i<4;i++){x.e[i]=e[i];x.s[i]=sz[i];}
    x.rngOk=true;for(int r=0;r<R;r++){i64 y=q.rng[r].y[p],u=y,w=y;auto z=[&](int k){if(k>=0){i64 t=q.rng[r].y[k];u=max(u,t);w=min(w,t);}};for(int i=0;i<4;i++)z(e[i]);for(int k=0;k<c.o.nf;k++)z(c.o.c[k]);if(u-w<q.rng[r].lo||u-w>q.rng[r].hi)x.rngOk=false;} if(!x.rngOk)return;
    if(q.gL>=0){const auto&y=q.lin[q.gL].c;int a=p,b=p;auto z=[&](int k){if(k>=0){if(y[k]<y[a])a=k;if(y[k]>y[b])b=k;}};for(int i=0;i<4;i++)z(e[i]);for(int k=0;k<c.o.nf;k++)z(c.o.c[k]);const i64*w=&q.gW[2*((size_t)a*q.E+b)];const i64 k=(i64)q.N*y[p]+(i64)c.sh[1+q.gL];x.gA=w[0]-k;x.gB=w[1]-k;}
    for(int f=0;f<nf();f++){const bool sqr=f>=F_&&((f-F_)&1);for(int i=0;i<4;i++){const i64 z=rel(f,e[i],p);x.a[f][i]=sqr?0:(i32)z;if(sqr)x.sq[(f-F_)/2][i]=(f64)z;}}
    if(q.needH()){int k=0;for(int i=0;i<4;i++){const i32 hp=hh(e[i],p);x.id_[i]=hp;x.ic[i]=ic(e[i],c);x.hd[i]=hp;x.hc[i]=x.ic[i];for(int j=i+1;j<4;j++){i32 M=(e[i]<0||e[j]<0)?0:hh(e[i],e[j])-hp-hh(e[j],p);x.iM[k]=M;x.hM[k]=M;k++;}}x.iq0=c.iq0;x.hq0=x.iq0;} }
  static inline I16 bit16(int i,i32 x){ alignas(64) static const i32 B[4][16]={{0,-1,0,-1,0,-1,0,-1,0,-1,0,-1,0,-1,0,-1},{0,0,-1,-1,0,0,-1,-1,0,0,-1,-1,0,0,-1,-1},{0,0,0,0,-1,-1,-1,-1,0,0,0,0,-1,-1,-1,-1},{0,0,0,0,0,0,0,0,-1,-1,-1,-1,-1,-1,-1,-1}};return ldi(B[i])&I(x); } // x in the lanes whose bit i is set
  void level(PC&x)const{ static const u32 LB[4]={0xAAAA,0xCCCC,0xF0F0,0xFF00};int t=x.nl;Lv&v=x.lv[t];v.dead0=0;v.leaf=true;v.cc=1;for(int i=0;i<4;i++){int z=max(1,x.s[i]>>t);if(z>1){v.hs[i]=z/2;v.w[i]=v.hs[i]-1;v.cc*=v.hs[i];if(v.hs[i]>1)v.leaf=false;}else{v.hs[i]=0;v.w[i]=0;v.dead0|=LB[i];}v.r[i]=0.5f*v.w[i];}
    for(int f=0;f<nf();f++){const i32*a=x.a[f];sti(v.off[f],bit16(0,a[0]*v.hs[0])+bit16(1,a[1]*v.hs[1])+bit16(2,a[2]*v.hs[2])+bit16(3,a[3]*v.hs[3]));i64 l=0,h=0;for(int i=0;i<4;i++){i64 z=(i64)a[i]*v.w[i];if(z<0)l+=z;else h+=z;}v.wl[f]=l;v.wh[f]=h;}
    for(int k=0;k<V;k++){const i32*a1=x.a[F_+2*k];const f64*a2=x.sq[k];f64 c1=0,c2=0,z=0,ws=0;for(int j=0;j<16;j++){f64 t2=0;for(int i=0;i<4;i++)if(j>>i&1)t2+=a2[i]*v.hs[i];v.off2[k][j]=t2;v.off2f[k][j]=(f32)t2;}for(int i=0;i<4;i++)ws+=a2[i]*v.w[i];v.wl[F_+2*k+1]=0;v.wh[F_+2*k+1]=(i64)ws;for(int i=0;i<4;i++){c1+=a1[i]*(f64)v.r[i];c2+=a2[i]*(f64)v.r[i];v.vr[k][i]=fabsf((f32)a1[i])*v.r[i];z+=v.vr[k][i];}v.vc1[k]=c1;v.vc2[k]=c2;v.vz[k]=z;}
    if(q.needH()){const f32*M=x.hM,*D_=x.hd;F16 X[4];for(int i=0;i<4;i++){X[i]=tof(bit16(i,v.hs[i]));stf(v.X[i],X[i]);}auto m=[&](f32 a,f32 b,f32 c,f32 d){return F(a)*X[0]+F(b)*X[1]+F(c)*X[2]+F(d)*X[3];};stf(v.G[0],m(-2*D_[0],M[0],M[1],M[2]));stf(v.G[1],m(M[0],-2*D_[1],M[3],M[4]));stf(v.G[2],m(M[1],M[3],-2*D_[2],M[5]));stf(v.G[3],m(M[2],M[4],M[5],-2*D_[3]));f32 a=0,b=0;for(int i=0;i<4;i++){f32 z=D_[i]*v.r[i]*v.r[i];if(z>0)a+=z;else b-=z;}int k=0;for(int i=0;i<4;i++)for(int j=i+1;j<4;j++){f32 z=fabsf(M[k++])*v.r[i]*v.r[j];a+=z;b+=z;}v.ra=a;v.rb=b;}
    x.nl++; }
  void root(const PC&x,const int*l,SL&z)const{ const OC&c=*x.c;auto dot=[&](int f){i64 b=0;for(int i=0;i<4;i++)b+=(i64)x.a[f][i]*l[i];return b;};for(int f=0;f<=L;f++){i64 b=dot(f);z.hi[f]=c.HI[f]>=INFV?(i64)4e18:(i64)floor(c.HI[f])-b;z.lo[f]=c.LO[f]<=-INFV?-(i64)4e18:(i64)ceil(c.LO[f])-b;if(f==1+q.gL&&q.gL>=0){z.lo[f]=x.gA-b;z.hi[f]=x.gB-b;}}for(int v=0;v<V;v++){z.s1[v]=dot(F_+2*v)+(i64)c.sh[F_+2*v];f64 q2=0;for(int i=0;i<4;i++)q2+=x.sq[v][i]*l[i];z.s2[v]=(i64)q2+(i64)c.sh[F_+2*v+1];}if(fT>0)z.T=dot(fT)+(i64)c.sh[fT]+(i64)q.N*q.T[c.o.p];if(fO>0)z.O=dot(fO)+(i64)c.sh[fO]+(i64)q.N*q.obj[c.o.p]; }
  void keep(Loc&lo,const int*e,const int*n,int k)const{if((int)lo.items.size()>=P.print)return;vector<int>v;for(int i=0;i<k;i++){v.push_back(e[i]);v.push_back(n[i]);}lo.items.push_back(v);}
  void emit(const PC&x,const int*l,u32 lanes,const int*hs,Loc&lo,Heap*hp)const{ while(lanes){int v=__builtin_ctz(lanes);lanes&=lanes-1;int e[9],n[9],k=0,s=0;for(int i=0;i<4;i++)if(x.e[i]>=0){e[k]=x.e[i];n[k]=l[i]+((v>>i&1)?hs[i]:0);s+=n[k];k++;}for(int i=0;i<x.c->o.nf;i++){e[k]=x.c->o.c[i];n[k]=x.c->o.nc[i];s+=n[k];k++;}e[k]=x.c->o.p;n[k]=q.N-s;k++;u64 h=hashc(e,n,k);if(P.list){lo.hash+=h;keep(lo,e,n,k);}if(hp){i64 t=0;for(int i=0;i<k;i++)t+=q.obj[e[i]]*n[i];hp->push((f64)t,h);}} }
  // audit build (-DCJ_AUDIT): a random sample of the decisions is checked by brute force. A rejected child box must hold no answer, an accepted one only answers.
#ifdef CJ_AUDIT
  mutable i64 aBox=0,aCand=0,aBad=0; int aEvery=getenv("CJ_EVERY")?atoi(getenv("CJ_EVERY")):50;
  void audit(const PC&x,int t,const int*l,u32 dead,u32 full,bool topk)const{ static thread_local mt19937 g(77); if(topk||g()%aEvery)return; const Lv&y=x.lv[t];i64 n=0,bad=0;for(int v=0;v<16;v++){if(y.dead0>>v&1)continue;bool D_=dead>>v&1,A_=full>>v&1;if(!D_&&!A_)continue;int s[4];for(int i=0;i<4;i++)s[i]=max(1,y.hs[i]);for(int a=0;a<s[0];a++)for(int b=0;b<s[1];b++)for(int c=0;c<s[2];c++)for(int d=0;d<s[3];d++){int X[4]={a,b,c,d},e[9],m[9],k=0,S=0;for(int i=0;i<4;i++)if(x.e[i]>=0){e[k]=x.e[i];m[k]=l[i]+((v>>i&1)?y.hs[i]:0)+X[i];S+=m[k];k++;}for(int i=0;i<x.c->o.nf;i++){e[k]=x.c->o.c[i];m[k]=x.c->o.nc[i];S+=m[k];k++;}e[k]=x.c->o.p;m[k]=q.N-S;k++;bool ok=m[k-1]>=q.nmin&&m[k-1]<=q.nmax&&passes(q,e,m);n++;if(ok?D_:A_)bad++;}}
    #pragma omp critical
    {aBox++;aCand+=n;aBad+=bad;} }
#define CJ_CHECK(d,f) audit(x,t,l,(d),(f),hp!=nullptr)
#else
#define CJ_CHECK(d,f) ((void)0)
#endif
  // V against K g S_e for 16 candidates, g = S^2: fails for sure are added to dead, the lanes that the rounding of the entropy leaves open are returned
  u32 ratioTest(const Var&w,D16 VV,D16 g,I16 en,u32&dead)const{ const D16 a=g*(tod(en)-D(q.dE)),b=g*(tod(en)+D(q.dE));u32 d=0,sure=0xFFFF;if(w.khi<INFV){d|=gt(VV,D(w.khi)*b);sure&=~gt(VV,D(w.khi)*a);}if(w.klo>-INFV){d|=lt(VV,D(w.klo)*a);sure&=~lt(VV,D(w.klo)*b);}dead|=d;return ~sure&~d&0xFFFF; }
  // rule 2: V <= K S^2 S_e (and >=). Two bounds: (a) the entropy replaced by its range over the box, then the centred form of V - k S^2 with one k per lane;
  // (b) where the entropy has a tangent form, the centred form of the whole expression with its remainder. Both are valid, the decisions are joined.
  void ratioRule(const PC&x,const Lv&y,const SL&z,int v,bool leaf,u32 okc,const i32*eM,const i32*em,const F16*gS,F16 sC,F16 sD,F16 sR,const OC&c,u32&dead,u32&um,u32&U)const{
    const Var&w=q.var[v];const f64 Y=c.Yv[v];const I16 o1=ldi(y.off[F_+2*v]);
    if(leaf){D16 s=tod(o1)+D((f64)z.s1[v]),r=ldd(y.off2[v])+D((f64)z.s2[v]),VV=D((f64)q.N)*r-s*s,g=s+D(Y);g=g*g;um=ratioTest(w,VV,g,ldi(eM),dead);return;} // um: lanes that the rounded entropy leaves open
    const i32*a1=x.a[F_+2*v];const F16 s=tof(o1)+F((f32)(z.s1[v]+y.vc1[v])),r=ldf(y.off2f[v])+F((f32)(z.s2[v]+y.vc2[v])),A=F((f32)q.N)*r,g=s+F((f32)Y),V0=A-s*s,eH=tof(ldi(eM))*F(1+1e-6f)+F((f32)(1+q.dE)),eL=fmax16(F(0),tof(ldi(em))*F(1-1e-6f)-F((f32)(1+q.dE)));const f32 Zs=y.vz[v],N_=(f32)q.N,Y2=(f32)(2*Y);u32 u=0;
    for(int h=0;h<2;h++){f64 K=h?w.klo:w.khi;if(h?K<=-INFV:K>=INFV)continue;const F16 kH=F((f32)K)*eH,kL=F((f32)K)*eL;
      auto form=[&](F16 k,F16&lo,F16&hi){F16 d=F(0);for(int i=0;i<4;i++)if(y.vr[v][i]!=0)d=d+fabs16(F(N_*(f32)a1[i])-k*F(Y2)-F(2.f)*(F(1.f)+k)*s)*F(y.vr[v][i]);F16 T=k*g*g,Wc=V0-T,mg=F(4e-6f)*(A+s*s+T)+F(2.f)+F(2e-6f)*d;lo=Wc-d-(F(1.f)+k)*F(Zs*Zs*1.00001f)-mg;hi=Wc+d+mg;};
      F16 lo1,hi1,lo2,hi2;form(kH,lo1,hi1);form(kL,lo2,hi2);u32 D_=h?lt(hi2,F(0)):gt(lo1,F(0)),A_=h?gt(lo1,F(0)):lt(hi2,F(0)); // V - k S^2 falls with k
      if(okc){ const F16 kE=F((f32)K)*sC,kk=F((f32)K),gg=g*g;F16 d=F(0);for(int i=0;i<4;i++)if(y.r[i]!=0){const f32 a=(f32)a1[i];d=d+fabs16(F(a)*(F(N_*a)-F(2.f)*s)-kk*gg*gS[i]-F(2*a)*kE*g)*F(y.r[i]);}
        const F16 T=kE*gg,gz=g+F(Zs),P1=kk*sD*F(Zs)*(F(2.f)*g+F(Zs)),mg=F(6e-6f)*(A+s*s+T)+F(2.f)+F(3e-6f)*d+kk*F(400.f)*gz*gz,f0=V0-T;const F16 lo3=f0-d-F(Zs*Zs*1.00001f)*(F(1.f)+kE)-P1-mg,hi3=f0+d+P1+kk*sR*gz*gz+mg;
        D_|=okc&(h?lt(hi3,F(0)):gt(lo3,F(0)));A_|=okc&(h?gt(lo3,F(0)):lt(hi3,F(0))); }
      dead|=D_;u|=~A_&0xFFFF; }
    um=u;U|=u; }

  // ================ leaf kernels: 16 candidates per step in exact 32-bit integers. A single-precision test with a safety margin decides almost all of them; a vector with
  // a candidate inside the margin is tested again with the exact formula, so the answer is the one of passes().
  static inline u32 out16(I16 v,i32 lo,i32 hi){return outside(v,lo,hi);}
  inline u32 varFail(int v,I16 s1,I16 n2,f64 Y,I16 en,u32 live,u32&amb)const{ const Var&w=q.var[v];const I16 V_=n2-s1*s1;
    if(w.rel==0){u32 d=0;if(w.khi<INFV)d|=gt(V_,I(cl(floor(w.khi))));if(w.klo>-INFV)d|=lt(V_,I(cl(ceil(w.klo))));return d;}
    if(w.rel==1){const F16 g=tof(s1+I((i32)Y)),g2=g*g,Vf=tof(V_);u32 d=0,un=0;if(w.khi<INFV){const f32 k=(f32)w.khi;d|=gt(Vf,g2*F(k*(1+8e-7f)));un|=gt(Vf,g2*F(k*(1-8e-7f)));}if(w.klo>-INFV){const f32 k=(f32)w.klo;d|=lt(Vf,g2*F(k*(1-8e-7f)));un|=lt(Vf,g2*F(k*(1+8e-7f)));}if(!(un&~d&live))return d;}
    D16 VV=tod(V_),G=tod(s1)+D(Y);G=G*G;if(w.rel==2){u32 d=0;amb|=ratioTest(w,VV,G,en,d)&live;return d;}u32 d=0;if(w.khi<INFV)d|=gt(VV,D(w.khi)*G);if(w.klo>-INFV)d|=lt(VV,D(w.klo)*G);return d; }
  inline u32 omegaFail(I16 T,I16 en,I16 aQ,u32 live,u32&amb)const{ const F16 u=tof(T)*tof(en)*F((f32)q.omK),a=tof(aQ);const u32 d=lt(u*F(1+q.omM),a);if(!(lt(u*F(1-q.omM),a)&~d&live))return d;
    const D16 k=tod(T)*D(q.omK),r=tod(aQ);const u32 f=lt(k*(tod(en)+D(q.dE)),r),sure=ge(k*(tod(en)-D(q.dE)),r);amb|=~sure&~f&live;return f; }
  // lanes whose answer hangs on the last digits of the rounded entropy: one candidate at a time, exactly. Returns the lanes that fail
  u32 settle(const OC&c,const int*e,int n0,int n1,int a3,int a4,const i32*X3,const i32*X4,u32 amb,Loc&lo)const{ u32 bad=0;while(amb){const int v=__builtin_ctz(amb);amb&=amb-1;int E_[9],n_[9],k=0,S=0;auto put=[&](int a,int b){if(a>=0){E_[k]=a;n_[k]=b;S+=b;k++;}};put(e[0],n0);put(e[1],n1);put(a3,X3[v]);put(a4,X4[v]);for(int i=0;i<c.o.nf;i++)put(c.o.c[i],c.o.nc[i]);E_[k]=c.o.p;n_[k]=q.N-S;lo.rx++;if(!passes(q,E_,n_,&lo.gap))bad|=1u<<v;}return bad; }
  inline I16 tolP(I16 sq)const{return I((i32)(q.tol/2))*(I(q.N*q.N)-sq);} // tol times the number of pairs, from the sum of the squared amounts
  static int fixedSq(const Outer&o){int s=0;for(int k=0;k<o.nf;k++)s+=o.nc[k]*o.nc[k];return s;}
  void emitLanes(const OC&c,const int*e,const int*n,int a3,int a4,const i32*X3,const i32*X4,u32 live,Loc&lo,Heap*hp)const{ while(live){int v=__builtin_ctz(live);live&=live-1;int E_[9],n_[9],k=0,S=0;auto put=[&](int a,int b){if(a>=0){E_[k]=a;n_[k]=b;S+=b;k++;}};put(e[0],n[0]);put(e[1],n[1]);put(a3,X3[v]);put(a4,X4[v]);for(int i=0;i<c.o.nf;i++)put(c.o.c[i],c.o.nc[i]);E_[k]=c.o.p;n_[k]=q.N-S;k++;u64 h=hashc(E_,n_,k);if(P.list){lo.hash+=h;keep(lo,E_,n_,k);}if(hp){i64 o=0;for(int i=0;i<k;i++)o+=q.obj[E_[i]]*n_[i];hp->push((f64)o,h);}} }
  // a box with sides of at most 4: 16 rows of left amounts against one vector of 16 right amounts
  void box4(PC&x,int t,const int*l,const SL&z,u32 und,Loc&lo,Heap*hp)const{ alignas(64) static const i32 A3[16]={0,1,2,3,0,1,2,3,0,1,2,3,0,1,2,3},A4[16]={0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3};const OC&c=*x.c;const I16 d3=ldi(A3),d4=ldi(A4);
    if(!x.k4){x.k4=true;for(int f=0;f<nf();f++){const bool sqr=f>=F_&&((f-F_)&1);i32 a[4];for(int i=0;i<4;i++)a[i]=sqr?(i32)(q.N*x.sq[(f-F_)/2][i]):x.a[f][i];sti(x.R4[f],I(a[2])*d3+I(a[3])*d4);sti(x.L4[f],I(a[0])*d3+I(a[1])*d4);}}
    int sz[4];for(int i=0;i<4;i++)sz[i]=max(1,x.s[i]>>t);u32 RM=0;for(int v=0;v<16;v++)if(A3[v]<sz[2]&&A4[v]<sz[3])RM|=1u<<v;lo.k4++;
    const bool uP=und>>bP()&1,uO=und>>bO()&1,uE=und>>bE()&1;bool uL=false;if(q.lam)for(int v=0;v<V;v++)uL|=q.var[v].rel==2&&(und>>bV(v)&1);const bool nE=uE||uO||uL;
    const I16 X3=I(l[2])+d3,X4=I(l[3])+d4;alignas(64) i32 xs3[16],xs4[16],e34[16];const i32*ET=phT.data()+16;I16 E34=I(0);if(nE){for(int v=0;v<16;v++)e34[v]=ET[l[2]+A3[v]]+(x.e[3]>=0?ET[l[3]+A4[v]]:0);E34=ldi(e34);}if(P.list||hp||nE||anyD){sti(xs3,X3);sti(xs4,X4);}
    I16 QR=I(0);const bool tl_=q.tol&&(uP||uO);const I16 SR=tl_?X3*X3+X4*X4+I(fixedSq(c.o)):I(0),NR=I(c.Np-l[0]-l[1]-l[2]-l[3])-d3-d4;if(uP||uO)QR=X3*(I(x.ic[2])-I(x.id_[2])*X3+I(x.iM[5])*X4)+X4*(I(x.ic[3])-I(x.id_[3])*X4)+I(x.iq0);const int np0=c.Np-l[0]-l[1]-l[2]-l[3];const int nv=__builtin_popcount(RM);const i32 qlo=cl(ceil(q.qLo)),qhi=cl(floor(q.qHi));
    for(int j=0;j<sz[1];j++)for(int i=0;i<sz[0];i++){ const int r=i+4*j;u32 live=RM,amb=0;lo.cand+=nv;
      for(u32 b=und&((2u<<L)-1);b;b&=b-1){int f=__builtin_ctz(b);const I16 u_=ldi(x.R4[f]);live&=~out16(u_,cl(z.lo[f]-x.L4[f][r]),cl(z.hi[f]-x.L4[f][r]));if(!live)break;if(const i64 w_=wid(f))amb|=out16(u_,cl(z.lo[f]+w_-x.L4[f][r]),cl(z.hi[f]-w_-x.L4[f][r]));}if(!live)continue;
      if(hp){f64 ta=hp->tau.load(memory_order_relaxed);live&=gt(ldi(x.R4[fO]),I(cl(floor(max(-2e9,ta-(f64)z.O-(f64)x.L4[fO][r])))));if(!live)continue;}
      for(int v=0;v<V&&live;v++)if(q.var[v].rel<2&&(und>>bV(v)&1))live&=~varFail(v,ldi(x.R4[F_+2*v])+I((i32)z.s1[v]+x.L4[F_+2*v][r]),ldi(x.R4[F_+2*v+1])+I((i32)(q.N*z.s2[v])+x.L4[F_+2*v+1][r]),c.Yv[v],I(0),live,amb);if(!live)continue;
      I16 en=I(0);if(nE){en=E34+rest16(ET,np0-i-j)+I(c.ke+ET[l[0]+i]+(x.e[1]>=0?ET[l[1]+j]:0));if(uE){live&=~lt(en,I(q.entOut));if(!live)continue;amb|=lt(en,I(q.entIn));}
        if(uL){for(int v=0;v<V&&live;v++)if(q.var[v].rel==2&&(und>>bV(v)&1))live&=~varFail(v,ldi(x.R4[F_+2*v])+I((i32)z.s1[v]+x.L4[F_+2*v][r]),ldi(x.R4[F_+2*v+1])+I((i32)(q.N*z.s2[v])+x.L4[F_+2*v+1][r]),c.Yv[v],en,live,amb);if(!live)continue;}}
      if(uP||uO){const i32 a=l[0]+i,b=l[1]+j;const I16 Q=QR+I(a*(x.ic[0]-x.id_[0]*a+x.iM[0]*b)+b*(x.ic[1]-x.id_[1]*b))+X3*I(x.iM[1]*a+x.iM[3]*b)+X4*I(x.iM[2]*a+x.iM[4]*b);I16 tP=I(0);if(tl_){const I16 np=NR-I(i+j);tP=tolP(SR+I(a*a+b*b)+np*np);}if(uP){live&=~(tl_?gt(Q+tP,I(qhi))|lt(Q-tP,I(qlo)):out16(Q,qlo,qhi));if(!live)continue;}if(uO){live&=~omegaFail(ldi(x.R4[fT])+I((i32)z.T+x.L4[fT][r]),en,iabs(Q)+tP,live,amb);if(!live)continue;}}
      if(amb&live){live&=~settle(c,x.e,l[0]+i,l[1]+j,x.e[2],x.e[3],xs3,xs4,amb&live,lo);if(!live)continue;}
      lo.cnt+=__builtin_popcount(live);if(P.list||hp){int n[2]={l[0]+i,l[1]+j};emitLanes(c,x.e,n,x.e[2],x.e[3],xs3,xs4,live,lo,hp);} } }
  // a whole element set: all rows (x3,x4) sorted by x3+x4, so that the rows allowed by the left amounts are a contiguous range. One set of right columns serves all left pairs.
  struct Tri{int n=0;vector<i32>x3,x4,t,e34;vector<int>upto;vector<vector<i32>>ph;}tri,trl; vector<f32>restE; // tri: right rows, trl: left rows; restE: largest entropy that R atoms in the right part and the balance can give
  void makeTri(int sa,int sb){ makeRows(trl,sa,false);makeRows(tri,sb,true);restE.assign(q.N+1,0);for(int R_=1;R_<=q.N;R_++){f64 x=(f64)R_/((sb+1)*q.N);restE[R_]=(f32)(-(f64)R_/q.N*log(x)*1e8*(1+1e-6)+20);} }
  void makeRows(Tri&tri,int sb,bool right){ int mx=min(q.nmax,q.N-(q.m-1)*q.nmin);tri.upto.assign(q.N+2,0);tri.x3.clear();tri.x4.clear();tri.e34.clear();for(int t=0;t<=q.N;t++){if(sb==1){if(t>=q.nmin&&t<=mx){tri.x3.push_back(t);tri.x4.push_back(0);}}else for(int a=q.nmin;a<=min(mx,t-q.nmin);a++)if(t-a<=mx){tri.x3.push_back(a);tri.x4.push_back(t-a);}tri.upto[t]=tri.x3.size();}tri.upto[q.N+1]=tri.upto[q.N];tri.n=tri.x3.size();int pad=(tri.n+31)/16*16;
    vector<i32>t(tri.n);for(int i=0;i<tri.n;i++)t[i]=tri.x3[i]+tri.x4[i];tri.x3.resize(pad,0);tri.x4.resize(pad,0);tri.t=t;tri.t.resize(pad,0);if(right&&q.needE()){tri.e34.assign(pad,0);for(int i=0;i<tri.n;i++)tri.e34[i]=q.entT[tri.x3[i]]+(tri.x4[i]?q.entT[tri.x4[i]]:0);tri.ph.assign(q.N+1,{});for(int R_=1;R_<=q.N;R_++){int k=tri.upto[max(0,R_-1)];auto&v=tri.ph[R_];v.assign((k+31)/16*16,0);for(int i=0;i<k;i++)v[i]=q.entT[R_-t[i]];}} }
  struct RS{vector<i32>f[MF],q_;vector<i32>mn[MF],mx[MF],lmn[MF],lmx[MF];vector<f32>eb;int np=-1;}; // lmn, lmx: the same extremes laid out per left row for Np atoms
  // columns of the right side for balance p and right elements a3, a4; mn, mx: extremes of a linear sum over the rows with x3+x4 <= t (suffix bounds)
  void rightSide(RS&r,int p,int a3,int a4)const{ r.np=-1;const int pad=(tri.n+31)/16*16;const i32*X=tri.x3.data(),*Y=tri.x4.data(); for(int f=1;f<nf();f++){if(f<=L){f64 lo,hi;win(f,lo,hi);if(lo<=-INFV&&hi>=INFV&&f!=1+q.gL)continue;}const bool sqr=f>=F_&&((f-F_)&1);const i32 u=(i32)(rel(f,a3,p)*(sqr?q.N:1)),v=a4>=0?(i32)(rel(f,a4,p)*(sqr?q.N:1)):0;r.f[f].resize(pad);i32*o=r.f[f].data();for(int i=0;i<pad;i++)o[i]=u*X[i]+v*Y[i];
      if(f<=L||f==fO){r.mn[f].assign(q.N+2,INT_MAX);r.mx[f].assign(q.N+2,INT_MIN);i32 a=INT_MAX,b=INT_MIN;int j=0;for(int t=0;t<=q.N;t++){for(;j<tri.upto[t];j++){a=min(a,o[j]);b=max(b,o[j]);}r.mn[f][t]=a;r.mx[f][t]=b;}}}
    if(q.needH()){auto h=[&](int i,int j)->i32{return(i<0||j<0)?0:(i32)q.H[(size_t)i*q.E+j];};const i32 h3=h(a3,p),h4=h(a4,p),M=a4>=0?h(a3,a4)-h3-h4:0,N=q.N;r.q_.resize(pad);i32*o=r.q_.data();for(int i=0;i<pad;i++)o[i]=X[i]*(h3*(N-X[i])+M*Y[i])+Y[i]*h4*(N-Y[i]);} }
  static bool entPrefix(){static const bool b=!getenv("CJ_NOENT");return b;} // the repair step, 2026-12-25: a pair of left amounts is given up when even the largest entropy of the rest misses the limit on the entropy (off: CJ_NOENT, the form of the runs before MAT-F2)
  void leftBounds(RS&r,int Np)const{ if(r.np==Np)return;r.np=Np;const int sb=q.m<=4?1:2,top=Np-(1+sb)*q.nmin,n=top>=0?trl.upto[min(q.N,top)]:0,pad=(n+15)/16*16;if(q.ent&&entPrefix()){r.eb.assign(pad,0);for(int j=0;j<n;j++)r.eb[j]=up((f64)q.entT[trl.x3[j]]+(trl.x4[j]?q.entT[trl.x4[j]]:0)+(f64)restE[Np-trl.t[j]]);}for(int f=1;f<nf();f++){if(!((f<=L||f==fO)&&!r.mn[f].empty()&&!r.f[f].empty()))continue;r.lmn[f].assign(pad,0);r.lmx[f].assign(pad,0);for(int j=0;j<n;j++){const int k=Np-q.nmin-trl.t[j];r.lmn[f][j]=r.mn[f][k];r.lmx[f][j]=r.mx[f][k];}} }
  // own: besides the suffix bounds of the linear sums also our lower bound for V - k S^2, which is concave and so smallest at a corner of the triangle of right amounts
  void wholeSet(RS&r,const OC&c,const int*e,int a3,int a4,bool suffix,bool own,Loc&lo,Heap*hp)const{ const int p=c.o.p;i32 a1[MF],a2[MF];int lf[MF],nl=0;i64 LO[MF],HI[MF];
    for(int f=1;f<nf();f++){const bool sqr=f>=F_&&((f-F_)&1);a1[f]=(i32)(rel(f,e[0],p)*(sqr?q.N:1));a2[f]=e[1]>=0?(i32)(rel(f,e[1],p)*(sqr?q.N:1)):0;if(f<=L){LO[f]=c.LO[f]<=-INFV?-(i64)4e18:(i64)ceil(c.LO[f]);HI[f]=c.HI[f]>=INFV?(i64)4e18:(i64)floor(c.HI[f]);if(f==1+q.gL&&q.gL>=0){const auto&y=q.lin[q.gL].c;int a=p,b=p;auto z=[&](int k){if(k>=0){if(y[k]<y[a])a=k;if(y[k]>y[b])b=k;}};for(int k:{e[0],e[1],a3,a4})z(k);for(int k=0;k<c.o.nf;k++)z(c.o.c[k]);const i64*w=&q.gW[2*((size_t)a*q.E+b)];const i64 k=(i64)q.N*y[p]+(i64)c.sh[f];LO[f]=w[0]-k;HI[f]=w[1]-k;}if(LO[f]>-(i64)3e18||HI[f]<(i64)3e18)lf[nl++]=f;}}
    i32 M12=0,M13=0,M14=0,M23=0,M24=0,h1=0,h2=0,i1=0,i2=0,D3=0,D4=0;const bool nH=q.needH(),nE=q.needE();if(nH){auto M=[&](int i,int j){return(i<0||j<0)?0:hh(i,j)-hh(i,p)-hh(j,p);};h1=hh(e[0],p);h2=hh(e[1],p);i1=ic(e[0],c);i2=ic(e[1],c);D3=ic(a3,c)-q.N*hh(a3,p);D4=a4>=0?ic(a4,c)-q.N*hh(a4,p):0;M12=M(e[0],e[1]);M13=M(e[0],a3);M14=M(e[0],a4);M23=M(e[1],a3);M24=M(e[1],a4);}
    const bool tl_=q.tol&&nH;const int fsq=tl_?fixedSq(c.o):0;const i32 qlo=cl(ceil(q.qLo)),qhi=cl(floor(q.qHi));const i32 T0=fT>0?(i32)((i64)q.N*q.T[p]+(i64)c.sh[fT]):0;const i64 O0=fO>0?(i64)q.N*q.obj[p]+(i64)c.sh[fO]:0;i32 b1[4],b2[4];for(int v=0;v<V;v++){b1[v]=(i32)c.sh[F_+2*v];b2[v]=(i32)(q.N*c.sh[F_+2*v+1]);}
    const int sb=a4>=0?2:1,top=c.Np-(1+sb)*q.nmin,nL=top>=0?trl.upto[min(q.N,top)]:0;if(suffix)leftBounds(r,c.Np);const bool eP=suffix&&q.ent&&entPrefix();const f32 eT=dn((f64)q.entOut-(f64)c.ke);
    struct VB{int v;};int nb=0;VB vb[4];if(own)for(int v=0;v<V;v++)if(q.var[v].khi<INFV&&q.var[v].khi>=0)vb[nb++].v=v;
    for(int b=0;b<nL;b+=16){ u32 al=nL-b<16?(1u<<(nL-b))-1:0xFFFF;const I16 X_=ldi(&trl.x3[b]),Y_=ldi(&trl.x4[b]);
      if(suffix){for(int k=0;k<nl&&al;k++){const int f=lf[k];const I16 u=I(a1[f])*X_+I(a2[f])*Y_;al&=~(gt(u+ldi(&r.lmn[f][b]),I(cl(HI[f])))|lt(u+ldi(&r.lmx[f][b]),I(cl(LO[f]))));}if(hp&&al){const I16 u=I(a1[fO])*X_+I(a2[fO])*Y_;al&=gt(u+ldi(&r.lmx[fO][b]),I(cl(floor(max(-2e9,(f64)hp->tau.load(memory_order_relaxed)-(f64)O0)))));}}
      if(eP&&al)al&=~lt(ldf(&r.eb[b]),F(eT));
      for(int z=0;z<nb&&al;z++){const int v=vb[z].v,f=F_+2*v;const Var&w=q.var[v];const I16 R_=I(c.Np)-ldi(&trl.t[b]),s0=I(b1[v])+I(a1[f])*X_+I(a2[f])*Y_,n0=I(b2[v])+I(a1[f+1])*X_+I(a2[f+1])*Y_;F16 k=F((f32)(w.khi*(1+2e-6)));if(w.rel==2){alignas(64) f32 em[16];for(int i=0;i<16;i++){const int g=b+i;em[i]=g<nL?(f32)(c.ke+q.entT[trl.x3[g]]+(trl.x4[g]?q.entT[trl.x4[g]]:0))+restE[c.Np-trl.t[g]]:0;}k=k*ldf(em);}
        const i32 g3=(i32)rel(f,a3,p),g4=a4>=0?(i32)rel(f,a4,p):0,n3=(i32)(rel(f+1,a3,p)*q.N),n4=a4>=0?(i32)(rel(f+1,a4,p)*q.N):0;const I16 lo_=I(q.nmin),hi_=R_-I((a4>=0?2:1)*q.nmin);u32 dead=al;for(int u=0;u<(a4>=0?3:2)&&dead;u++){const I16 A=u==1?hi_:lo_,B=a4>=0?(u==2?hi_:lo_):I(0),s1=s0+I(g3)*A+I(g4)*B,V_=n0+I(n3)*A+I(n4)*B-s1*s1;const F16 S=tof(s1+I((i32)c.Yv[v]));dead&=gt(tof(V_),w.rel?k*S*S:k+F(1.f));}al&=~dead;}
      while(al){ const int g=b+__builtin_ctz(al);al&=al-1;const int x=trl.x3[g],y=trl.x4[g],R_=c.Np-x-y;const int j1=tri.upto[min(q.N,R_-q.nmin)],j0=R_-q.nmax-1>=0?tri.upto[R_-q.nmax-1]:0;if(j1<=j0)continue;i32 wl[MF],wh[MF],vl[MF],vh[MF];lo.pre++;
      for(int k=0;k<nl;k++){const int f=lf[k];const i64 b_=(i64)a1[f]*x+(i64)a2[f]*y;wl[k]=cl(LO[f]-b_);wh[k]=cl(HI[f]-b_);vl[k]=cl(LO[f]+wid(f)-b_);vh[k]=cl(HI[f]-wid(f)-b_);}
      i32 oL=0;if(hp){const f64 ta=hp->tau.load(memory_order_relaxed);oL=cl(floor(max(-2e9,ta-(f64)(O0+(i64)a1[fO]*x+(i64)a2[fO]*y))));}
      const i32 eL=nE?c.ke+q.entT[x]+(y?q.entT[y]:0):0;const i32*PH=nE?tri.ph[R_].data():nullptr;const i32 qL=nH?x*(i1-h1*x+M12*y)+y*(i2-h2*y)+c.iq0:0,g3=M13*x+M23*y+D3,g4=M14*x+M24*y+D4;lo.cand+=j1-j0;i32 s1[4],s2[4];for(int v=0;v<V;v++){const int f=F_+2*v;s1[v]=b1[v]+a1[f]*x+a2[f]*y;s2[v]=b2[v]+a1[f+1]*x+a2[f+1]*y;}
      for(int j=j0/16*16;j<j1;j+=16){ u32 live=0xFFFF,amb=0;if(j1-j<16)live=(1u<<(j1-j))-1;if(j<j0)live&=~((1u<<(j0-j))-1);
        for(int k=0;k<nl;k++){const I16 u_=ldi(&r.f[lf[k]][j]);live&=~out16(u_,wl[k],wh[k]);if(!live)break;if(wid(lf[k]))amb|=out16(u_,vl[k],vh[k]);}if(!live)continue;
        if(hp){live&=gt(ldi(&r.f[fO][j]),I(oL));if(!live)continue;}
        for(int v=0;v<V&&live;v++)if(q.var[v].rel<2){const int f=F_+2*v;live&=~varFail(v,ldi(&r.f[f][j])+I(s1[v]),ldi(&r.f[f+1][j])+I(s2[v]),c.Yv[v],I(0),live,amb);}if(!live)continue;
        I16 en=I(0);if(nE){en=ldi(&tri.e34[j])+ldi(PH+j)+I(eL);if(q.ent){live&=~lt(en,I(q.entOut));if(!live)continue;amb|=lt(en,I(q.entIn));}if(q.lam){for(int v=0;v<V&&live;v++)if(q.var[v].rel==2){const int f=F_+2*v;live&=~varFail(v,ldi(&r.f[f][j])+I(s1[v]),ldi(&r.f[f+1][j])+I(s2[v]),c.Yv[v],en,live,amb);}if(!live)continue;}}
        if(nH){const I16 Q=ldi(&r.q_[j])+I(qL)+ldi(&tri.x3[j])*I(g3)+ldi(&tri.x4[j])*I(g4);I16 tP=I(0);if(tl_){const I16 u=ldi(&tri.x3[j]),v=ldi(&tri.x4[j]),np=I(R_)-ldi(&tri.t[j]);tP=tolP(u*u+v*v+np*np+I(x*x+y*y+fsq));}if(q.pair){live&=~(tl_?gt(Q+tP,I(qhi))|lt(Q-tP,I(qlo)):out16(Q,qlo,qhi));if(!live)continue;}if(q.omega){live&=~omegaFail(ldi(&r.f[fT][j])+I(T0+a1[fT]*x+a2[fT]*y),en,iabs(Q)+tP,live,amb);if(!live)continue;}}
        if(amb&live){live&=~settle(c,e,x,y,a3,a4,&tri.x3[j],&tri.x4[j],amb&live,lo);if(!live)continue;}
        lo.cnt+=__builtin_popcount(live);if(P.list||hp){int n[2]={x,y};emitLanes(c,e,n,a3,a4,&tri.x3[j],&tri.x4[j],live,lo,hp);} } } } }
  // ================ proved margins (switch CJ_PROVED; the writing step, 2026-12-25; proof: supplement, Section S1, "Proved margins")
  // (1) Pair sum Q and number of pairs P of a box: every term is a multiple of 1/8 and below 2^50, so these doubles carry no rounding error, and the margin is zero.
  // (2) Omega and the entropy over squared mismatch: every path from a stored number to a bound has at most 50 roundings of relative size 2^-53. The error is therefore below 51*2^-53 < 6e-15 times
  //     the same expression with every term replaced by its absolute value (mag). The margin is 1e-12 mag, more than 170 times as much.
  // The struct holds the numbers of one step for 16 child boxes; the real type is a template only for the test, which computes the same bounds with more digits.
#ifdef CJ_MUTANT
#define CJ_RA 0
#else
#define CJ_RA ra
#endif
  static constexpr f64 PMG=1e-12;
  template<class T_>struct Bd{T_ lw[16],hw[16],tl[16],th[16],up[16],um[16],lp[16],lm[16];f64 mag[16];}; // Q in [lw,hw]; tolerance times P in [tl,th]; F+ <= up, F- <= um, F+ >= lp, F- >= lm, F+- = K T S -+ Q without the tolerance
  template<class T_>void boxBounds(const PC&x,const Lv&y,const int*l,const SL&z,bool om,u32 okc,T_ K,const vector<T_>&ph,const vector<T_>&dp_,T_ ke,Bd<T_>&b)const{
    static const int I2[6]={0,0,0,1,1,2},J2[6]={1,2,3,2,3,3};const OC&c=*x.c;const int*hs=y.hs,*w=y.w;const i32*M=x.iM;T_ X[4][16],G[4][16],Q[16],d[16],r[4],ra=0,rb=0;
    for(int i=0;i<4;i++){r[i]=(T_)w[i]/2;for(int v=0;v<16;v++){X[i][v]=(T_)(l[i]+((v>>i&1)?hs[i]:0))+r[i];G[i][v]=(T_)x.ic[i]-(T_)(2.0*x.id_[i])*X[i][v];}const T_ e=(T_)x.id_[i]*r[i]*r[i];if(e>0)ra+=e;else rb-=e;}
    for(int k=0;k<6;k++)if(M[k]){const int i=I2[k],j=J2[k];const T_ m=M[k],e=(m<0?-m:m)*r[i]*r[j];ra+=e;rb+=e;for(int v=0;v<16;v++){G[i][v]+=m*X[j][v];G[j][v]+=m*X[i][v];}}
    for(int v=0;v<16;v++){Q[v]=x.iq0;d[v]=0;}for(int i=0;i<4;i++){const T_ h=x.ic[i];for(int v=0;v<16;v++)Q[v]+=X[i][v]*(G[i][v]+h)/2;if(w[i])for(int v=0;v<16;v++)d[v]+=(G[i][v]<0?-G[i][v]:G[i][v])*r[i];}
    for(int v=0;v<16;v++){b.lw[v]=Q[v]-d[v]-(CJ_RA);b.hw[v]=Q[v]+d[v]+rb;b.tl[v]=b.th[v]=0;}
    if(q.tol){const T_ t=q.tol,C0=fixedSq(c.o),n2=(T_)q.N*q.N;T_ r1=0,r2=0;for(int i=0;i<4;i++){r1+=r[i];r2+=r[i]*r[i];}for(int v=0;v<16;v++){T_ np=c.Np,C=C0,e=0;for(int i=0;i<4;i++){np-=X[i][v];C+=X[i][v]*X[i][v];}C+=np*np;for(int i=0;i<4;i++)if(w[i]){const T_ g=np-X[i][v];e+=(g<0?-g:g)*r[i];}
        const T_ P0=(n2-C)/2,hi=P0+e;T_ lo=P0-e-(r2+r1*r1)/2;if(lo<0)lo=0;b.tl[v]=t>0?t*lo:t*hi;b.th[v]=t>0?t*hi:t*lo;}}
    if(!om)return;
    // K T S -+ Q in centred form for the lanes in which every amount of the box is at least one
    const i32*aT=x.a[fT];T_ t1=0,tc=(T_)z.T;for(int i=0;i<4;i++){const T_ a=aT[i];t1+=(a<0?-a:a)*r[i];tc+=a*r[i];}const T_ kq=(T_)5.0e7/(T_)q.N;T_ sw=0;for(int i=0;i<4;i++)sw+=r[i];const int S0=l[0]+l[1]+l[2]+l[3],w0=w[0]+w[1]+w[2]+w[3];
    for(int v=0;v<16;v++){ if(!(okc>>v&1)){b.up[v]=b.um[v]=(T_)INFV;b.lp[v]=b.lm[v]=-(T_)INFV;b.mag[v]=0;continue;}
      int g_=S0;for(int i=0;i<4;i++)g_+=(v>>i&1)*hs[i];const int nh=c.Np-g_,nl=nh-w0,k2=2*nh-w0; // balance amount: from nl to nh, twice its centre is k2
      const T_ Tc=tc+(T_)y.off[fT][v],KT=K*Tc,dn_=dp_[k2];T_ Sc=ke+ph[k2],R=sw*sw/(T_)nl,D_=0,mD=0,dgp=0,dgm=0,mg=0,gS[4];int li[4];
      for(int i=0;i<4;i++){gS[i]=0;li[i]=l[i]+((v>>i&1)?hs[i]:0);if(x.e[i]<0)continue;const int k=2*li[i]+w[i];Sc+=ph[k];if(w[i]){gS[i]=dp_[k]-dn_;D_+=(gS[i]<0?-gS[i]:gS[i])*r[i];mD+=(T_)(aphiD[k]+aphiD[k2])*r[i];R+=r[i]*r[i]/(T_)li[i];}}
      R*=kq;const T_ KS=K*Sc,W0=KT*Sc;for(int i=0;i<4;i++)if(w[i]){const T_ a=aT[i],gu=KT*gS[i]+KS*a,u=gu-G[i][v],m=gu+G[i][v];dgp+=(u<0?-u:u)*r[i];dgm+=(m<0?-m:m)*r[i];mg+=(KS*(a<0?-a:a)+(G[i][v]<0?-G[i][v]:G[i][v]))*r[i];}
      const T_ r1=K*t1*(D_+R),r2=KT*R,aQ=Q[v]<0?-Q[v]:Q[v],aT_=b.tl[v]<0?-b.tl[v]:b.tl[v],aH=b.th[v]<0?-b.th[v]:b.th[v];
      b.up[v]=W0-Q[v]+dgp+r1+ra;b.um[v]=W0+Q[v]+dgm+r1+rb;b.lp[v]=W0-Q[v]-dgp-r1-r2-rb;b.lm[v]=W0+Q[v]-dgm-r1-r2-ra;b.mag[v]=(f64)(W0+aQ+KT*mD+mg+K*t1*(mD+R)+r2+ra+rb+aT_+aH); } }
  void provedPair(const PC&x,const Lv&y,const int*l,const SL&z,bool uP,bool uO,u32 okc,const i32*eM,const i32*em,u32&dead,u32*um,u32&U)const{ Bd<f64>b;boxBounds<f64>(x,y,l,z,uO,okc&~dead,q.omK,phiD,dphiD,x.c->keD,b);
#ifdef CJ_ERR
    errTest(x,y,l,z,uO,okc&~dead,b);
#endif
    if(uP){u32 u=0;for(int v=0;v<16;v++){dead|=(u32)(b.lw[v]+b.tl[v]>q.qHi||b.hw[v]-b.tl[v]<q.qLo)<<v;u|=(u32)!(b.hw[v]+b.th[v]<=q.qHi&&b.lw[v]-b.th[v]>=q.qLo)<<v;}um[bP()]=u;U|=u;}
    if(uO){const i32*o=y.off[fT];u32 u=0;for(int v=0;v<16;v++)if(!(dead>>v&1)){const f64 B=(f64)z.T+o[v],Th=B+(f64)y.wh[fT],Tl=B+(f64)y.wl[fT],A=((b.lw[v]<=0&&b.hw[v]>=0)?0:min(fabs(b.lw[v]),fabs(b.hw[v])))+b.tl[v],Z=max(fabs(b.lw[v]),fabs(b.hw[v]))+b.th[v],mu=PMG*b.mag[v]; // the first test uses the range of the whole table of entropies
        if(Th*((f64)eM[v]+q.dE)*q.omK*(1+PMG)<A||b.up[v]-b.tl[v]<-mu||b.um[v]-b.tl[v]<-mu)dead|=1u<<v;
        else if(!(b.lp[v]-b.th[v]>mu&&b.lm[v]-b.th[v]>mu)&&!(Tl>0&&Tl*((f64)em[v]-q.dE)*q.omK*(1-PMG)>=Z))u|=1u<<v;}um[bO()]=u;U|=u;} }
  // V <= K S^2 S_e and >= in doubles: the entropy replaced by its range, and the centred form of the whole expression where every amount of the box is at least one (Section S2.2)
  template<class T_>struct Rb{T_ lo[16],hi[16];f64 mag[16];};
  template<class T_>void ratioForm(const PC&x,const Lv&y,const SL&z,int v,T_ k,int j,T_&lo,T_&hi,T_&mag)const{ // V - k S^2 on child box j
    const i32*a1=x.a[F_+2*v];const T_ Y=(T_)x.c->Yv[v],s=(T_)(z.s1[v]+y.vc1[v])+(T_)y.off[F_+2*v][j],A=(T_)q.N*((T_)(z.s2[v]+y.vc2[v])+(T_)y.off2[v][j]),g=s+Y;T_ d=0,m=0,Z=0;const T_ as=s<0?-s:s;
    for(int i=0;i<4;i++)if(y.r[i]!=0){const T_ a=a1[i],r=(T_)y.r[i],aa=a<0?-a:a,h=(T_)q.N*a-2*s-2*k*g;d+=(h<0?-h:h)*aa*r;m+=((T_)q.N*aa+2*as+2*k*g)*aa*r;Z+=aa*r;}
    const T_ T=k*g*g;lo=A-s*s-T-d-(1+k)*Z*Z;hi=A-s*s-T+d;mag=A+s*s+T+m+(1+k)*Z*Z; }
  template<class T_>void ratioCentre(const PC&x,const Lv&y,const int*l,const SL&z,int v,T_ K,const vector<T_>&ph,const vector<T_>&dp_,T_ ke,int j,T_&lo,T_&hi,T_&mag)const{ // V - K S^2 S_e on child box j
    const OC&c=*x.c;const int*hs=y.hs,*w=y.w;const i32*a1=x.a[F_+2*v];const T_ Y=(T_)c.Yv[v],s=(T_)(z.s1[v]+y.vc1[v])+(T_)y.off[F_+2*v][j],A=(T_)q.N*((T_)(z.s2[v]+y.vc2[v])+(T_)y.off2[v][j]),g=s+Y,as=s<0?-s:s;
    int g_=0,w0=0;T_ sw=0;for(int i=0;i<4;i++){g_+=l[i]+(j>>i&1)*hs[i];w0+=w[i];sw+=(T_)w[i]/2;}const int nh=c.Np-g_,nl=nh-w0,k2=2*nh-w0;const T_ dn_=dp_[k2],G2=K*g*g;T_ Sc=ke+ph[k2],R=sw*sw/(T_)nl,D_=0,mD=0,Z=0,d=0,m=0,gS[4];
    for(int i=0;i<4;i++){gS[i]=0;if(x.e[i]<0)continue;const int li=l[i]+(j>>i&1)*hs[i],k=2*li+w[i];const T_ r=(T_)w[i]/2;Sc+=ph[k];if(w[i]){gS[i]=dp_[k]-dn_;D_+=(gS[i]<0?-gS[i]:gS[i])*r;mD+=(T_)(aphiD[k]+aphiD[k2])*r;R+=r*r/(T_)li;Z+=(T_)(a1[i]<0?-(f64)a1[i]:(f64)a1[i])*r;}}
    R*=(T_)5.0e7/(T_)q.N;const T_ KE=K*Sc;for(int i=0;i<4;i++)if(w[i]){const T_ a=a1[i],aa=a<0?-a:a,r=(T_)w[i]/2,h=a*((T_)q.N*a-2*s)-G2*gS[i]-2*a*KE*g;d+=(h<0?-h:h)*r;m+=(aa*((T_)q.N*aa+2*as)+G2*(T_)(aphiD[2*(l[i]+(j>>i&1)*hs[i])+w[i]]+aphiD[k2])+2*aa*KE*g)*r;}
    const T_ T=KE*g*g,gz=g+Z,P1=K*D_*Z*(2*g+Z),Rm=K*R*gz*gz;lo=A-s*s-T-d-Z*Z*(1+KE)-P1;hi=A-s*s-T+d+P1+Rm;mag=A+s*s+T+m+Z*Z*(1+KE)+K*mD*Z*(2*g+Z)+Rm; }
  void provedRatio(const PC&x,const Lv&y,const int*l,const SL&z,int v,u32 okc,const i32*eM,const i32*em,u32&dead,u32&um,u32&U)const{ const Var&w=q.var[v];u32 u=0;
    for(int h=0;h<2;h++){const f64 K=h?w.klo:w.khi;if(h?K<=-INFV:K>=INFV)continue;for(int j=0;j<16;j++){ if(dead>>j&1)continue;f64 lo1,hi1,m1,lo2,hi2,m2;ratioForm<f64>(x,y,z,v,K*((f64)eM[j]+q.dE),j,lo1,hi1,m1);ratioForm<f64>(x,y,z,v,K*max(0.0,(f64)em[j]-q.dE),j,lo2,hi2,m2); // V - k S^2 falls with k
        bool D_=h?hi2<-PMG*m2:lo1>PMG*m1,A_=h?lo1>PMG*m1:hi2<-PMG*m2;
        if(okc>>j&1){f64 lo,hi,m;ratioCentre<f64>(x,y,l,z,v,K,phiD,dphiD,x.c->keD,j,lo,hi,m);D_|=h?hi<-PMG*m:lo>PMG*m;A_|=h?lo>PMG*m:hi<-PMG*m;
#ifdef CJ_ERR
          {__float128 a,b_,c_;ratioCentre<__float128>(x,y,l,z,v,h?w.kloQ:w.khiQ,phiQ,dphiQ,keQ(*x.c),j,a,b_,c_);note((f64)(a-lo),m,2);note((f64)(b_-hi),m,2);}
#endif
        }
        if(D_)dead|=1u<<j;if(!A_)u|=1u<<j;} }
    um=u;U|=u; }
#ifdef CJ_ERR
  // test build: the same bounds with 33 digits from the same stored numbers; errR: largest |difference| / margin of (0) the pair sum, where the difference has to be zero, (1) Omega, (2) the entropy over squared mismatch
  mutable f64 errR[3]={0,0,0};mutable i64 errN[3]={0,0,0};vector<__float128>phiQ,dphiQ;
  void note(f64 e,f64 m,int k)const{const f64 r=k?fabs(e)/(PMG*m):fabs(e);
    #pragma omp critical(cj_err)
    {errN[k]++;if(!(r<=errR[k]))errR[k]=r;} }
  static __float128 keQ_(const Query&q,const Outer&o){__float128 z=0;for(int k=0;k<o.nf;k++){const __float128 x=(__float128)o.nc[k]/q.N;z+=-x*logq(x)*1e8Q;}return z;} __float128 keQ(const OC&c)const{return keQ_(q,c.o);}
  void errTest(const PC&x,const Lv&y,const int*l,const SL&z,bool uO,u32 okc,const Bd<f64>&b)const{ static thread_local mt19937 g(5);if(g()%7)return;Bd<__float128>c;boxBounds<__float128>(x,y,l,z,uO,okc,q.omKQ,phiQ,dphiQ,keQ(*x.c),c);
    for(int v=0;v<16;v++){note((f64)(c.lw[v]-b.lw[v]),1,0);note((f64)(c.hw[v]-b.hw[v]),1,0);note((f64)(c.tl[v]-b.tl[v]),1,0);note((f64)(c.th[v]-b.th[v]),1,0);if(uO&&(okc>>v&1)){note((f64)(c.up[v]-b.up[v]),b.mag[v],1);note((f64)(c.um[v]-b.um[v]),b.mag[v],1);note((f64)(c.lp[v]-b.lp[v]),b.mag[v],1);note((f64)(c.lm[v]-b.lm[v]),b.mag[v],1);}} }
#endif
#ifdef CJ_COUNT
  mutable f64 cOpen[3]={0,0,0},cWhole[3]={0,0,0},cDrop[8]={0},cFull[8]={0},cTest[8]={0}; // alloys left open and counted whole per cell level; per box side (index log2): dropped, counted whole, tested one by one
  f64 boxValid(const int*l,const int*s,int Np)const{ int T=Np-q.nmin-l[0]-l[1]-l[2]-l[3];if(T<0)return 0;f64 d[65]={1};int top=0;for(int i=0;i<4;i++){f64 e[65]={0};for(int a=0;a<=top;a++)for(int b=0;b<s[i];b++)e[a+b]+=d[a];top+=s[i]-1;memcpy(d,e,sizeof d);}f64 r=0;for(int a=0;a<=min(T,top);a++)r+=d[a];return r; }
  static void add(f64&a,f64 b){
    #pragma omp atomic
    a+=b;}
  void tally(const PC&x,int t,const int*l,u32 dead,u32 full)const{ const Lv&y=x.lv[t];int s[4];for(int i=0;i<4;i++)s[i]=max(1,y.hs[i]);const int b=31-__builtin_clz(max(max(s[0],s[1]),max(s[2],s[3])));f64 d=0,f=0;for(int v=0;v<16;v++){if(y.dead0>>v&1)continue;if(b&&!((dead|full)>>v&1))continue;int l2[4];for(int i=0;i<4;i++)l2[i]=l[i]+((v>>i&1)?y.hs[i]:0);const f64 c=boxValid(l2,s,x.c->Np);if(dead>>v&1)d+=c;else f+=c;}if(b==0){add(cTest[0],d+f);}else{add(cDrop[b],d);add(cFull[b],f);} }
#undef CJ_CHECK
#define CJ_CHECK(d,f) tally(x,t,l,(d),(f))
#endif
  void refine(PC&x,int t,const int*l,const SL&z,u32 und,Loc&lo,Heap*hp)const{
    if(fast&&P.kernel){int a=1;for(int i=0;i<4;i++)a=max(a,x.s[i]>>t);if(a==4){
#ifdef CJ_COUNT
      {int s[4];for(int i=0;i<4;i++)s[i]=max(1,x.s[i]>>t);add(cTest[2],boxValid(l,s,x.c->Np));}
#endif
      box4(x,t,l,z,und,lo,hp);return;}}
    if(t>=x.nl)level(x); const Lv&y=x.lv[t];const OC&c=*x.c;u32 dead=y.dead0,U=0,um[32],amb=0;const bool leaf=y.leaf;lo.boxes++;
    for(u32 b=und&((2u<<L)-1);b;b&=b-1){int f=__builtin_ctz(b);const I16 o=ldi(y.off[f]);dead|=gt(o,I(cl(z.hi[f]-y.wl[f])))|lt(o,I(cl(z.lo[f]-y.wh[f])));if(dead==0xFFFF){CJ_CHECK(dead,0);return;}const i64 w_=wid(f);if(!leaf){u32 u=gt(o,I(cl(z.hi[f]-w_-y.wh[f])))|lt(o,I(cl(z.lo[f]+w_-y.wl[f])));um[f]=u;U|=u;}else if(w_)amb|=gt(o,I(cl(z.hi[f]-w_)))|lt(o,I(cl(z.lo[f]+w_)));}
    if(hp){f64 ta=hp->tau.load(memory_order_relaxed);dead|=~gt(ldi(y.off[fO]),I(cl(floor(max(-2e9,ta-(f64)z.O-(f64)y.wh[fO])))))&0xFFFF;if(dead==0xFFFF){CJ_CHECK(dead,0);return;}}
    for(int v=0;v<V;v++)if(und>>bV(v)&1&&q.var[v].rel<2){ const Var&w=q.var[v];const f64 Y=c.Yv[v];const I16 o1=ldi(y.off[F_+2*v]);
      if(leaf){D16 s=tod(o1)+D((f64)z.s1[v]),r=ldd(y.off2[v])+D((f64)z.s2[v]),VV=D((f64)q.N)*r-s*s;if(w.rel){D16 g=s+D(Y);g=g*g;if(w.khi<INFV)dead|=gt(VV,D(w.khi)*g);if(w.klo>-INFV)dead|=lt(VV,D(w.klo)*g);}else{if(w.khi<INFV)dead|=gt(VV,D(w.khi));if(w.klo>-INFV)dead|=lt(VV,D(w.klo));}}
      else{ const i32*a1=x.a[F_+2*v];const F16 s=tof(o1)+F((f32)(z.s1[v]+y.vc1[v])),r=ldf(y.off2f[v])+F((f32)(z.s2[v]+y.vc2[v])),A=F((f32)q.N)*r,g=s+F((f32)Y);u32 u=0;
        for(int h=0;h<2;h++){f64 K=h?w.klo:w.khi;if(h?K<=-INFV:K>=INFV)continue;const f32 k=w.rel?(f32)K:0,ka=w.rel?0:(f32)K,kY=(f32)(2*(f64)k*Y);if(P.plain){const F16 lo1=tof(o1)+F((f32)(z.s1[v]+y.wl[F_+2*v])),hi1=tof(o1)+F((f32)(z.s1[v]+y.wh[F_+2*v])),lo2=F((f32)q.N)*(ldf(y.off2f[v])+F((f32)(z.s2[v]+y.wl[F_+2*v+1]))),hi2=F((f32)q.N)*(ldf(y.off2f[v])+F((f32)(z.s2[v]+y.wh[F_+2*v+1]))),e1=F(1+4e-6f),e2=F(1-4e-6f),ul=lo1+F((f32)Y),uh=hi1+F((f32)Y);F16 mx=fmax16(lo1*lo1+F(k)*ul*ul,hi1*hi1+F(k)*uh*uh)+F(ka),vv=fmin16(fmax16(F(w.rel?(f32)(-K*Y/(1+K)):0),lo1),hi1),uv=vv+F((f32)Y),mn=vv*vv+F(k)*uv*uv+F(ka);if(!h){dead|=gt(lo2*e2,mx*e1);u|=~le(hi2*e1,mn*e2);}else{dead|=lt(hi2*e1,mn*e2);u|=~ge(lo2*e2,mx*e1);}continue;}
          F16 S=s*s+F(k)*g*g+F(ka),Wc=A-S,s2=F(2*(1+k))*s,d=F(0);for(int i=0;i<4;i++)if(y.vr[v][i]!=0)d=d+fabs16(F((f32)q.N*(f32)a1[i]-kY)-s2)*F(y.vr[v][i]);F16 mg=F(2e-6f)*(A+S)+F(1.0f)+F(1e-6f)*d,W1=Wc-d-F((1+k)*y.vz[v]*y.vz[v]*1.00001f)-mg,W2=Wc+d+mg;if(!h){dead|=gt(W1,F(0));u|=~lt(W2,F(0));}else{dead|=lt(W2,F(0));u|=~gt(W1,F(0));}}um[bV(v)]=u;U|=u;}
      if(dead==0xFFFF){CJ_CHECK(dead,0);return;} }
    bool uL=false;if(q.lam)for(int v=0;v<V;v++)uL|=q.var[v].rel==2&&(und>>bV(v)&1); const bool uE=und>>bE()&1,uP=und>>bP()&1,uO=und>>bO()&1; alignas(64) i32 eM[16],em[16];int npc[16],npl[16];u32 okc=0,oOut=0,oIn=0;bool cen=false;F16 gS[4],sC=F(0),sD=F(0),sR=F(0);const int*hs=y.hs,*w=y.w;
    if(uE||uO||uL){ i32 k=c.ke;I16 a=I(k),b=I(k);for(int i=0;i<4;i++){if(x.e[i]<0)continue;int u=l[i];i32 t0=mxE[u*W+u+w[i]],s0=mnE[u*W+u+w[i]];a=a+I(t0);b=b+I(s0);if(hs[i]){int u2=u+hs[i];a=a+bit16(i,mxE[u2*W+u2+w[i]]-t0);b=b+bit16(i,mnE[u2*W+u2+w[i]]-s0);}}
      int S=l[0]+l[1]+l[2]+l[3],sw=w[0]+w[1]+w[2]+w[3];alignas(64) i32 px[16],pn[16];int same=0;for(int i=0;i<4;i++)if(hs[i]){if(!same)same=hs[i];else if(same!=hs[i])same=-1;} auto bal=[&](int g,i32&xx,i32&nn){int nh=min(q.nmax,c.Np-g),nl=max(q.nmin,c.Np-g-sw);if(nl>nh)return false;xx=mxE[nl*W+nh];nn=mnE[nl*W+nh];return true;};
      if(same>0){i32 xx[5],nn[5];bool ok[5];for(int j=0;j<5;j++)ok[j]=bal(S+j*same,xx[j]=0,nn[j]=0);for(int v=0;v<16;v++){int j=__builtin_popcount(v);px[v]=xx[j];pn[v]=nn[j];if(!ok[j])dead|=1u<<v;}}
      else for(int v=0;v<16;v++){px[v]=pn[v]=0;if(dead>>v&1)continue;int g=S;for(int i=0;i<4;i++)g+=(v>>i&1)*hs[i];if(!bal(g,px[v],pn[v]))dead|=1u<<v;}
      a=a+ldi(px);b=b+ldi(pn);sti(eM,a);sti(em,b);
      if(!leaf&&!P.plain){ // concave function: tangent plane at the centre from above, second-order remainder from below; only where the whole box keeps n_p>=1
        cen=true;const int np0=c.Np-S;for(int v=0;v<16;v++){int g=0;for(int i=0;i<4;i++)g+=(v>>i&1)*hs[i];int nh=np0-g,nl=nh-sw;if(nl<1){npc[v]=0;npl[v]=1;continue;}npc[v]=2*nh-sw;npl[v]=nl;}
        alignas(64) f32 pc[16],dc[16],rp[16];const f32 sr=0.5f*sw,kq=0.5f*1e8f/q.N;okc=0;for(int v=0;v<16;v++){int k2=npc[v];if(k2>0)okc|=1u<<v;else k2=1;pc[v]=phi[k2];dc[v]=dphi[k2];rp[v]=kq*sr*sr/npl[v];}
        F16 Sc=ldf(pc)+F((f32)k),dn_=ldf(dc),rho=ldf(rp),d=F(0);for(int i=0;i<4;i++){if(x.e[i]<0){gS[i]=F(0);continue;}int k0=2*l[i]+w[i],k1=k0+2*hs[i];const F16 b1=tof(bit16(i,1));auto two=[&](f32 u,f32 v){return F(u)+b1*F(v-u);};Sc=Sc+two(phi[k0],phi[k1]);gS[i]=two(dphi[k0],dphi[k1])-dn_;const f32 r=0.5f*w[i];if(w[i]){d=d+fabs16(gS[i])*F(r);rho=rho+two(kq*r*r/l[i],kq*r*r/(l[i]+hs[i]));}}
        sC=Sc;sD=d;sR=rho;alignas(64) f32 hi_[16],lo_[16];stf(hi_,Sc+d+F(200.f));stf(lo_,Sc-d-rho-F(200.f)); // 200 units of 1e-8 cover the rounding of the float sums
        for(int v=0;v<16;v++)if(okc>>v&1){if(hi_[v]<(f32)eM[v])eM[v]=(i32)hi_[v]+1;if(lo_[v]>(f32)em[v])em[v]=(i32)lo_[v]-1;}a=ldi(eM);b=ldi(em); }
      if(uE){dead|=lt(a,I(q.entOut));u32 u=lt(b,I(q.entIn));um[bE()]=u;U|=u;amb|=u;} if(dead==0xFFFF){CJ_CHECK(dead,0);return;} }
    if(uL)for(int v=0;v<V;v++)if(q.var[v].rel==2&&(und>>bV(v)&1)){ if(P.proved&&!leaf){provedRatio(x,y,l,z,v,okc,eM,em,dead,um[bV(v)],U);if(dead==0xFFFF){CJ_CHECK(dead,0);return;}continue;} ratioRule(x,y,z,v,leaf,okc,eM,em,gS,sC,sD,sR,c,dead,um[bV(v)],U);amb|=um[bV(v)]; if(dead==0xFFFF){CJ_CHECK(dead,0);return;} }
    if(uP||uO){
      if(leaf){ I16 X[4];for(int i=0;i<4;i++)X[i]=I(l[i])+bit16(i,hs[i]);const i32*M=x.iM;I16 Q=X[0]*(I(x.ic[0])-I(x.id_[0])*X[0]+I(M[0])*X[1]+I(M[1])*X[2]+I(M[2])*X[3])+X[1]*(I(x.ic[1])-I(x.id_[1])*X[1]+I(M[3])*X[2]+I(M[4])*X[3])+X[2]*(I(x.ic[2])-I(x.id_[2])*X[2]+I(M[5])*X[3])+X[3]*(I(x.ic[3])-I(x.id_[3])*X[3])+I(x.iq0);
        I16 tP=I(0);if(q.tol){const I16 np=I(c.Np)-X[0]-X[1]-X[2]-X[3];tP=tolP(X[0]*X[0]+X[1]*X[1]+X[2]*X[2]+X[3]*X[3]+np*np+I(fixedSq(c.o)));}if(uP)dead|=gt(Q+tP,I(cl(floor(q.qHi))))|lt(Q-tP,I(cl(ceil(q.qLo))));if(uO){const D16 k=(tod(ldi(y.off[fT]))+D((f64)z.T))*D(q.omK),r=tod(iabs(Q)+tP);dead|=lt(k*(tod(ldi(eM))+D(q.dE)),r);amb|=~ge(k*(tod(ldi(eM))-D(q.dE)),r)&0xFFFF;} }
      else if(P.proved){provedPair(x,y,l,z,uP,uO,okc,eM,em,dead,um,U);}
      else{ f32 X[4],g[4];for(int i=0;i<4;i++)X[i]=l[i]+y.r[i];const f32*M=x.hM,*D_=x.hd,*H=x.hc;g[0]=H[0]-2*D_[0]*X[0]+M[0]*X[1]+M[1]*X[2]+M[2]*X[3];g[1]=H[1]-2*D_[1]*X[1]+M[0]*X[0]+M[3]*X[2]+M[4]*X[3];g[2]=H[2]-2*D_[2]*X[2]+M[1]*X[0]+M[3]*X[1]+M[5]*X[3];g[3]=H[3]-2*D_[3]*X[3]+M[2]*X[0]+M[4]*X[1]+M[5]*X[2];
        F16 Q=F(x.hq0),d=F(0);f32 sc=0;for(int i=0;i<4;i++){F16 gi=F(g[i])+ldf(y.G[i]);Q=Q+F(0.5f)*(F(X[i])+ldf(y.X[i]))*(gi+F(H[i]));if(w[i])d=d+fabs16(gi)*F(y.r[i]);sc+=(l[i]+2*hs[i]+1)*(fabsf(H[i])+hMag);}const f32 mg=6e-7f*sc+1.0f;F16 lw=Q-d-F(y.ra+mg),hw=Q+d+F(y.rb+mg);
        if(P.plain){F16 a_[4],b_[4];lw=hw=F(x.hq0);for(int i=0;i<4;i++){a_[i]=F((f32)l[i])+ldf(y.X[i]);b_[i]=a_[i]+F((f32)w[i]);const F16 hc=F(H[i]),hd=F(D_[i]);if(H[i]>=0){lw=lw+hc*a_[i];hw=hw+hc*b_[i];}else{lw=lw+hc*b_[i];hw=hw+hc*a_[i];}if(D_[i]>=0){lw=lw-hd*b_[i]*b_[i];hw=hw-hd*a_[i]*a_[i];}else{lw=lw-hd*a_[i]*a_[i];hw=hw-hd*b_[i]*b_[i];}}int kk=0;for(int i=0;i<4;i++)for(int j=i+1;j<4;j++){const f32 m_=M[kk++];const F16 mm_=F(m_);if(m_>=0){lw=lw+mm_*a_[i]*a_[j];hw=hw+mm_*b_[i]*b_[j];}else{lw=lw+mm_*b_[i]*b_[j];hw=hw+mm_*a_[i]*a_[j];}}lw=lw-F(4*mg);hw=hw+F(4*mg);}
        // the number of pairs P = (N^2 - sum n^2)/2 is concave: tangent plane at the centre from above, second-order remainder from below
        F16 tl=F(0),th=F(0);if(q.tol){F16 C=F((f32)fixedSq(c.o)),np=F((f32)c.Np),d2=F(0);f32 r1=0,r2=0;F16 Xc[4];for(int i=0;i<4;i++){Xc[i]=F(X[i])+ldf(y.X[i]);C=C+Xc[i]*Xc[i];np=np-Xc[i];r1+=y.r[i];r2+=y.r[i]*y.r[i];}C=C+np*np;for(int i=0;i<4;i++)if(w[i])d2=d2+fabs16(np-Xc[i])*F(y.r[i]);
          const f32 n2=(f32)q.N*q.N,mp=1.0f+4e-6f*n2;const F16 P0=F(0.5f)*(F(n2)-C),ph=P0+d2+F(mp),pl=fmax16(F(0),P0-d2-F(0.5f*(r2+r1*r1)+mp));const F16 k=F((f32)q.tol);if(q.tol>0){tl=k*pl;th=k*ph;}else{tl=k*ph;th=k*pl;}const F16 e=F(4e-7f)*(fmax16(fabs16(lw),fabs16(hw))+fmax16(fabs16(tl),fabs16(th)));tl=tl-e;th=th+e;}
        if(uP){dead|=gt(lw+tl,F(up(q.qHi)))|lt(hw-tl,F(dn(q.qLo)));u32 u=gt(hw+th,F(dn(q.qHi)))|lt(lw-th,F(up(q.qLo)));um[bP()]=u;U|=u;}
        if(uO&&cen){ const i32*aT=x.a[fT];f32 t1=0,tc=(f32)z.T;for(int i=0;i<4;i++){t1+=fabsf((f32)aT[i])*y.r[i];tc+=(f32)aT[i]*y.r[i];}const f32 K=(f32)q.omK;F16 Tc=F(tc)+tof(ldi(y.off[fT])),KT=F(K)*Tc,KS=F(K)*sC,W0=KT*sC,dp=F(0),dm=F(0);for(int i=0;i<4;i++)if(w[i]){F16 gu=KT*gS[i]+KS*F((f32)aT[i]),gq=F(g[i])+ldf(y.G[i]);dp=dp+fabs16(gu-gq)*F(y.r[i]);dm=dm+fabs16(gu+gq)*F(y.r[i]);}
          const F16 r1=F(K*t1)*(sD+sR),rlo=r1+KT*sR,mg2=F(2e-6f)*(fabs16(W0)+fabs16(Q)+dp+dm)+F(mg);F16 p_=W0-Q,m_=W0+Q;const F16 qa=F(y.ra),qb=F(y.rb);u32 out=lt(p_+dp+r1+qa+mg2-tl,F(0))|lt(m_+dm+r1+qb+mg2-tl,F(0)),in=gt(p_-dp-rlo-qb-mg2-th,F(0))&gt(m_-dm-rlo-qa-mg2-th,F(0));oOut=out&okc;oIn=in&okc; }
        if(uO){alignas(64) f32 ql[16],qh[16],tlv[16],thv[16];stf(ql,lw);stf(qh,hw);stf(tlv,tl);stf(thv,th);const i32*o=y.off[fT];u32 u=0;for(int v=0;v<16;v++)if(!(dead>>v&1)){f64 b=(f64)z.T+o[v],Th=b+(f64)y.wh[fT],Tl=b+(f64)y.wl[fT];f64 A=((ql[v]<=0&&qh[v]>=0)?0:min(fabsf(ql[v]),fabsf(qh[v])))+(f64)tlv[v],Z=max(fabsf(ql[v]),fabsf(qh[v]))+(f64)thv[v];if((oOut>>v&1)||Th*((f64)eM[v]+q.dE)*q.omK*(1+1e-12)<A)dead|=1u<<v;else if(!(oIn>>v&1)&&!(Tl>0&&Tl*((f64)em[v]-q.dE)*q.omK*(1-1e-12)>=Z))u|=1u<<v;}um[bO()]=u;U|=u;} } }
    u32 al=~dead&0xFFFF;if(leaf&&(amb&al)){u32 w_=amb&al;while(w_){const int v=__builtin_ctz(w_);w_&=w_-1;int e[9],n[9],k=0,S_=0;for(int i=0;i<4;i++)if(x.e[i]>=0){e[k]=x.e[i];n[k]=l[i]+((v>>i&1)?hs[i]:0);S_+=n[k];k++;}for(int i=0;i<c.o.nf;i++){e[k]=c.o.c[i];n[k]=c.o.nc[i];S_+=n[k];k++;}e[k]=c.o.p;n[k]=q.N-S_;lo.rx++;if(!passes(q,e,n,&lo.gap)){al&=~(1u<<v);dead|=1u<<v;}}}CJ_CHECK(dead,al&~U&(leaf?0u:0xFFFFu));if(!al)return;
    if(leaf){lo.cand+=16;lo.cnt+=__builtin_popcount(al);if(P.list||hp)emit(x,l,al,hs,lo,hp);return;}
    u32 rec=(P.list||hp)?al:(al&U),fu=al&~rec;if(fu){f64 a=__builtin_popcount(fu)*y.cc;lo.cnt+=a;lo.full+=a;}
    while(rec){int v=__builtin_ctz(rec);rec&=rec-1;int l2[4];for(int i=0;i<4;i++)l2[i]=l[i]+((v>>i&1)?hs[i]:0);SL n;u32 un=0;for(u32 b=und;b;b&=b-1){int k=__builtin_ctz(b);if(!(um[k]>>v&1))continue;un|=1u<<k;if(k<=L){i64 o=y.off[k][v];n.hi[k]=z.hi[k]-o;n.lo[k]=z.lo[k]-o;}else if(k<bE()){int j=k-L-1;n.s1[j]=z.s1[j]+y.off[F_+2*j][v];n.s2[j]=z.s2[j]+(i64)y.off2[j][v];}}if(uO)n.T=z.T+y.off[fT][v];if(hp)n.O=z.O+y.off[fO][v];refine(x,t+1,l2,n,un,lo,hp);}
  }
  static void parts(int m,int&a,int&c,int&b){a=m==3?1:2;b=m<=4?1:2;c=m>5?m-5:0;if(m<3||m>8){fprintf(stderr,"m must be 3 to 8\n");exit(3);}}
  static f64 binom(int n,int k){f64 r=1;for(int i=1;i<=k;i++)r=r*(n-k+i)/i;return floor(r+0.5);}
  Result join(){ Result R_;f64 t0=wall(),c0=cpus();int sa,sc,sb;parts(q.m,sa,sc,sb);makeTiles(2);if(sb==1||sa==1)makeTiles(1);f64 tb=wall()-t0;R_.st["tiles"]=tab[2].n+tab[1].n;R_.st["wall_order"]=tb;
    Heap hp;hp.k=q.topk;Heap*H=q.topk?&hp:nullptr;const bool canFull=!q.pair&&!q.omega&&!P.list&&!H&&q.gL<0;Loc tot; vector<Outer>out;int mx=min(q.nmax,q.N-(q.m-1)*q.nmin);
    vector<int>pv;for(int p=sa+sc;p<q.E-sb;p++)pv.push_back(p);int batch=max(4,4*P.threads);f64 tSide=0;
    for(size_t b0=0;b0<pv.size();b0+=batch){ size_t b1=min(pv.size(),b0+batch);int nb=b1-b0;vector<Side>A(nb),B(nb);f64 ts=wall();
      #pragma omp parallel for schedule(dynamic,1) num_threads(P.threads)
      for(int i=0;i<nb;i++){int p=pv[b0+i];buildSide(B[i],sb,p,false,nullptr);if(!sc){buildSide(A[i],sa,p,true,&B[i]);buildSide(B[i],sb,p,false,&A[i]);}else buildSide(A[i],sa,p,true,nullptr);}
      tSide+=wall()-ts; struct Task{int i,s;Outer o;f32 ub;};vector<Task>tk;
      for(int i=0;i<nb;i++){ const int p=pv[b0+i];const f64 top=H?A[i].mx[fO]+B[i].mx[fO]+(f64)q.N*raw(fO,p):0;Outer o;o.p=p;o.nf=sc;
        if(!sc){for(int s=0;s<A[i].v[2].n;s++)tk.push_back({i,s,o,H?up((f64)A[i].v[2].hi[fO][s]+B[i].mx[fO]+(f64)q.N*raw(fO,p)):0});continue;}
        function<void(int,int)>pick=[&](int k,int from){if(k==sc){for(int n=q.nmin;n<=mx;n++){o.nc[0]=n;f64 u=top;if(H)for(int z=0;z<sc;z++)u+=z?max(0.0,(f64)mx*rel(fO,o.c[z],p)):(f64)n*rel(fO,o.c[0],p);tk.push_back({i,-1,o,up(u)});}return;}for(int e=from;e<p-(sc-1-k);e++){o.c[k]=e;pick(k+1,e+1);}};pick(0,sa); }
      if(H)sort(tk.begin(),tk.end(),[](const Task&a,const Task&b){return a.ub>b.ub;});
      #pragma omp parallel num_threads(P.threads)
      { Loc lo;vector<int>SB,GB;Thr t;unique_ptr<PC>px(new PC);PC&x=*px;const TileT&TA=tab[sa],&TB=tab[sb];auto tau=[&]{return H?H->tau.load(memory_order_relaxed):-INFINITY;};
#ifdef CJ_COUNT
        auto hist=[&](const Side&S,const TileT&T,int lev,int i){vector<f64>h(q.N+1,0);const int w=lev==2?256:lev==1?16:1;for(int j=i*w;j<min(S.n,i*w+w);j++){int t=S.tid[j];for(int a=0;a<T.s1[t];a++)for(int b=0;b<T.s2[t];b++)h[min(q.N,T.l1[t]+a+T.l2[t]+b)]++;}return h;};
        vector<vector<vector<f64>>>hB(3);int hp_=-1;auto pairs=[&](const Side&a,const Side&b,const OC&c,int lev,int i,int j){if(hp_!=c.o.p){hp_=c.o.p;for(int z=0;z<3;z++){hB[z].assign(b.v[z].n,{});}}auto&B_=hB[lev][j];if(B_.empty()){B_=hist(b,TB,lev,j);for(int t=1;t<=q.N;t++)B_[t]+=B_[t-1];}static thread_local vector<f64>A_;static thread_local array<int,4>key{-1,-1,-1,-1};array<int,4>k{c.o.p,lev,i,(int)a.n};if(k!=key){key=k;A_=hist(a,TA,lev,i);}f64 r=0;const int T=c.Np-q.nmin;for(int t=0;t<=T;t++)if(A_[t]>0)r+=A_[t]*B_[T-t];return r;};
#endif
        auto cells=[&](const Side&a,const Side&b,const OC&c,int s0,int s1){ const int lim=c.o.nf?c.o.c[0]:c.o.p; for(int S=s0;S<s1;S++){ if(sc&&a.v[2].idx[S]>=lim)continue;
          thr(t,a.v[2],S,c);SB.clear();for(int j=0;j<b.v[2].n;j+=16){u32 dec,al=test16(t,b.v[2],j,c,dec,tau());lo.stt+=16;while(al){int z=__builtin_ctz(al);al&=al-1;SB.push_back(j+z);
#ifdef CJ_COUNT
            add(cOpen[2],pairs(a,b,c,2,S,j+z));
#endif
          }} if(SB.empty())continue;
          for(int ga=16*S;ga<min(a.v[1].n,16*S+16);ga++){ if(sc&&a.v[1].idx[ga]>=lim)continue;thr(t,a.v[1],ga,c);GB.clear();for(int s:SB){u32 dec,al=test16(t,b.v[1],16*s,c,dec,tau());lo.gt+=16;if(canFull&&!sc){u32 d=dec&al;while(d){int z=__builtin_ctz(d);d&=d-1;f64 x=a.v[1].cnt[ga]*b.v[1].cnt[16*s+z];lo.cnt+=x;lo.full+=x;}al&=~dec;}while(al){int z=__builtin_ctz(al);al&=al-1;GB.push_back(16*s+z);
#ifdef CJ_COUNT
            add(cOpen[1],pairs(a,b,c,1,ga,16*s+z));
#endif
          }} if(GB.empty())continue;
            for(int ta=16*ga;ta<min(a.v[0].n,16*ga+16);ta++){ if(sc&&a.v[0].idx[ta]>=lim)continue;thr(t,a.v[0],ta,c);int tA=a.tid[ta];for(int gb:GB){u32 dec,al=test16(t,b.v[0],16*gb,c,dec,tau());lo.pt+=16;if(canFull){u32 d=dec&al;while(d){int z=__builtin_ctz(d);d&=d-1;f64 y=a.v[0].cnt[ta]*b.v[0].cnt[16*gb+z];lo.cnt+=y;lo.full+=y;}al&=~dec;}
                while(al){int z=__builtin_ctz(al);al&=al-1;lo.ts++;int tB=b.tid[16*gb+z];int e[4]={TA.e1[tA],TA.e2[tA],TB.e1[tB],TB.e2[tB]},l[4]={TA.l1[tA],TA.l2[tA],TB.l1[tB],TB.l2[tB]},s[4]={TA.s1[tA],TA.s2[tA],TB.s1[tB],TB.s2[tB]};ctx(x,e,s,c);if(!x.rngOk)continue;SL sl;root(x,l,sl);
#ifdef CJ_COUNT
                  add(cOpen[0],pairs(a,b,c,0,ta,16*gb+z));
#endif
                  refine(x,0,l,sl,allBits(),lo,H);}} } } } };
        #pragma omp for schedule(dynamic,1) nowait
        for(size_t k=0;k<tk.size();k++){ const Task&T=tk[k];if(H&&T.ub<=H->tau.load(memory_order_relaxed))continue;const Side&a=A[T.i],&b=B[T.i];if(!a.n||!b.n)continue;
          if(!sc){OC c=outer(T.o);cells(a,b,c,T.s,T.s+1);} else{Outer o=T.o;amounts(o,1,q.N-o.nc[0],[&](const Outer&w){OC c=outer(w);cells(a,b,c,0,a.v[2].n);});} }
        #pragma omp critical
        {tot.rx+=lo.rx;tot.gap=min(tot.gap,lo.gap);tot.k4+=lo.k4;tot.cnt+=lo.cnt;tot.cand+=lo.cand;tot.boxes+=lo.boxes;tot.full+=lo.full;tot.pt+=lo.pt;tot.gt+=lo.gt;tot.stt+=lo.stt;tot.ts+=lo.ts;tot.hash+=lo.hash;if(P.print)tot.items.insert(tot.items.end(),lo.items.begin(),lo.items.end());} } }
    fin(R_,tot,H,t0,c0);R_.wallBuild=tb+tSide;return R_; }
  // database baseline: multi-dimensional range join of the two partial tables. A packed k-d tree (fan-out 16) over the right table is probed once per left tuple
  // with the rectangle that this tuple leaves open; only linear sums are rectangular ranges, every other constraint is tested on each match.
  Result rangeJoin(){ Result R_;P.g=1;P.noPrune=false;f64 t0=wall(),c0=cpus();int sa,sc,sb;parts(q.m,sa,sc,sb);if(sc){fprintf(stderr,"kdjoin: m<=5\n");exit(3);}makeTiles(2);if(sb==1||sa==1)makeTiles(1);Heap hp;hp.k=q.topk;Heap*H=q.topk?&hp:nullptr;Loc tot;f64 matches=0,tb=wall()-t0;
    for(int p=sa;p<q.E-sb;p++){ f64 t1=wall();Side A,B;buildSide(B,sb,p,false,nullptr);buildSide(A,sa,p,true,&B);tb+=wall()-t1;Outer o_;o_.p=p;OC c=outer(o_);const TileT&TA=tab[sa],&TB=tab[sb];
      #pragma omp parallel num_threads(P.threads)
      { Loc lo;f64 mt=0;Thr t;
        #pragma omp for schedule(dynamic,256) nowait
        for(int ta=0;ta<A.n;ta++){ thr(t,A.v[0],ta,c);int tA=A.tid[ta];for(int s=0;s<B.v[2].n;s+=16){u32 d,al=test16(t,B.v[2],s,c,d,-INFINITY,true);lo.stt+=16;while(al){int z=__builtin_ctz(al);al&=al-1;u32 bl=test16(t,B.v[1],16*(s+z),c,d,-INFINITY,true);lo.gt+=16;while(bl){int y=__builtin_ctz(bl);bl&=bl-1;int g=16*(16*(s+z)+y);u32 cl_=test16(t,B.v[0],g,c,d,-INFINITY,true);lo.pt+=16;while(cl_){int x=__builtin_ctz(cl_);cl_&=cl_-1;int tB=B.tid[g+x];mt++;int e[7],n[7],k=0,S=0;auto put=[&](int a,int b){if(a>=0){e[k]=a;n[k]=b;S+=b;k++;}};put(TA.e1[tA],TA.l1[tA]);put(TA.e2[tA],TA.l2[tA]);put(TB.e1[tB],TB.l1[tB]);put(TB.e2[tB],TB.l2[tB]);e[k]=p;n[k]=q.N-S;k++;if(n[k-1]<q.nmin||n[k-1]>q.nmax||!passes(q,e,n))continue;lo.cnt++;if(P.list)lo.hash+=hashc(e,n,k);if(H){i64 o=0;for(int i=0;i<k;i++)o+=q.obj[e[i]]*n[i];if((f64)o>H->tau.load(memory_order_relaxed))H->push((f64)o,hashc(e,n,k));}}}}}}
        #pragma omp critical
        {tot.cnt+=lo.cnt;tot.hash+=lo.hash;if(P.print)tot.items.insert(tot.items.end(),lo.items.begin(),lo.items.end());tot.stt+=lo.stt;tot.gt+=lo.gt;tot.pt+=lo.pt;matches+=mt;} } }
    fin(R_,tot,H,t0,c0);R_.st["matches_of_the_linear_part"]=matches;R_.wallBuild=tb;return R_; }
  // method A: every element set by itself, box splitting from the whole amount range
  Result boxes(){ Result R_;f64 t0=wall(),c0=cpus();int sa,sc,sb;parts(q.m,sa,sc,sb);Heap hp;hp.k=q.topk;Heap*H=q.topk?&hp:nullptr;Loc tot;int mx=min(q.nmax,q.N-(q.m-1)*q.nmin);auto BL=blocks(q.nmin,mx,64);if(sc){fprintf(stderr,"boxes: m<=5\n");exit(3);}
    vector<array<int,2>>LA;for(int i=0;i<q.E;i++){if(sa==1)LA.push_back({i,-1});else for(int j=i+1;j<q.E;j++)LA.push_back({i,j});}
    #pragma omp parallel num_threads(P.threads)
    { Loc lo;unique_ptr<PC>px(new PC);
      #pragma omp for schedule(dynamic,1) nowait
      for(size_t i=0;i<LA.size();i++){int la=LA[i][1]<0?LA[i][0]:LA[i][1];for(int p=la+1;p<q.E-sb;p++){Outer o_;o_.p=p;OC c=outer(o_);auto go=[&](int a,int b){int e[4]={LA[i][0],LA[i][1],a,b};PC&x=*px;for(auto&u:BL)for(auto&v:BL)for(auto&w:BL)for(auto&z:BL){int l[4]={u.first,v.first,w.first,z.first},s[4]={u.second,v.second,w.second,z.second};bool sk=false;if(e[1]<0){if(&v!=&BL[0])sk=true;l[1]=0;s[1]=1;}if(e[3]<0){if(&z!=&BL[0])sk=true;l[3]=0;s[3]=1;}if(sk||l[0]+l[1]+l[2]+l[3]>q.N-q.nmin)continue;lo.ts++;ctx(x,e,s,c);if(!x.rngOk)return;SL z_;root(x,l,z_);refine(x,0,l,z_,allBits(),lo,H);}};for(int a=p+1;a<q.E;a++){if(sb==1)go(a,-1);else for(int b=a+1;b<q.E;b++)go(a,b);}}}
      #pragma omp critical
      {tot.rx+=lo.rx;tot.gap=min(tot.gap,lo.gap);tot.k4+=lo.k4;tot.cnt+=lo.cnt;tot.cand+=lo.cand;tot.boxes+=lo.boxes;tot.full+=lo.full;tot.ts+=lo.ts;tot.hash+=lo.hash;if(P.print)tot.items.insert(tot.items.end(),lo.items.begin(),lo.items.end());} }
    fin(R_,tot,H,t0,c0);return R_; }
  // mode 0: the search (drop sets by their linear sums, test small sets whole, split large ones); mode 1: prefix search with suffix bounds on the same kernel; mode 2: scan on the same kernel
  f64 subPoints()const{ const int sc=max(0,q.m-5);vector<f64>d(q.N+1,0);d[0]=1;for(int k=0;k<sc;k++){vector<f64>e(q.N+1,0);for(int t=0;t<=q.N;t++)if(d[t]>0)for(int n=q.nmin;n<=min(q.nmax,q.N-t);n++)e[t+n]+=d[t];d.swap(e);}f64 c=0;for(int t=0;t<=q.N;t++)if(q.N-t>=5*q.nmin*(q.m>=5)&&(q.m<5||q.N-t<=5.0*q.nmax))c+=d[t];return q.library()/binom(q.E,q.m)/max(1.0,c); }
  Result sets(int mode){ if(mode==0&&(!fast||(q.m>5&&subPoints()>P.setPts)))return join();if(!fast){fprintf(stderr,"kernel: values too large\n");exit(4);}Result R_;f64 t0=wall(),c0=cpus();int sa,sc,sb;parts(q.m,sa,sc,sb);
    Heap hp;hp.k=q.topk;Heap*H=q.topk?&hp:nullptr;Loc tot;const int mx=min(q.nmax,q.N-(q.m-1)*q.nmin);const auto BL=blocks(q.nmin,mx,64);const bool whole=mode>0||subPoints()<=P.setPts;makeTri(sa,sb);
    struct Tk{int p,a,b;f32 ub;};vector<Tk>tk;vector<i64>om(q.E+1,LLONG_MIN);if(H)for(int e=0;e<q.E;e++)om[e+1]=max(om[e],q.obj[e]);const i64 fr=q.N-q.m*q.nmin;
    for(int p=sa+sc;p<q.E-sb;p++)for(int a=p+1;a<q.E;a++)for(int b=sb==1?a:a+1;b<q.E;b++){f32 u=0;if(H){i64 x=max(om[p],max(q.obj[p],max(q.obj[a],q.obj[b])));u=(f32)((f64)fr*x+(f64)q.nmin*(q.obj[p]+q.obj[a]+(sb==2?q.obj[b]:0)+(f64)(sa+sc)*om[p]));}tk.push_back({p,a,sb==1?-1:b,u});if(sb==1)break;}
    if(H)stable_sort(tk.begin(),tk.end(),[](const Tk&x,const Tk&y){return x.ub>y.ub;}); R_.wallBuild=wall()-t0;
    #pragma omp parallel num_threads(P.threads)
    { Loc lo;RS r;unique_ptr<PC>px(new PC);PC&x=*px;vector<array<int,2>>al;
      #pragma omp for schedule(dynamic,1) nowait
      for(size_t k=0;k<tk.size();k++){ const Tk&T=tk[k];const int p=T.p;if(H&&mode<2&&(f64)T.ub*(T.ub>0?1+1e-6:1-1e-6)<H->tau.load(memory_order_relaxed))continue;bool ready=false;Outer o;o.p=p;o.nf=sc;
        // extremes of every linear sum over a whole set: nmin atoms of each element, the rest on the smallest or the largest value
        auto fixedSet=[&]{ const int lim=sc?o.c[0]:p;i64 rl[MF],rh[MF],rs[MF];int nl=0,lf[MF];for(int f=1;f<=L;f++){f64 l,h;win(f,l,h);if(l<=-INFV&&h>=INFV)continue;const auto&w=q.lin[f-1].c;i64 a=w[p],b=a,s=a;auto z=[&](int e){if(e>=0){a=min(a,w[e]);b=max(b,w[e]);s+=w[e];}};z(T.a);z(T.b);for(int i=0;i<sc;i++)z(o.c[i]);lf[nl]=f;rl[nl]=a;rh[nl]=b;rs[nl]=s;nl++;}
          i64 os=0,ob=LLONG_MIN;if(H){auto z=[&](int e){if(e>=0){os+=q.obj[e];ob=max(ob,q.obj[e]);}};z(p);z(T.a);z(T.b);for(int i=0;i<sc;i++)z(o.c[i]);} al.clear();
          for(int e1=0;e1<lim;e1++)for(int e2=sa==1?-1:e1+1;e2<(sa==1?0:lim);e2++){ lo.wh++;if(mode<2){bool dead=false;for(int i=0;i<nl;i++){const auto&w=q.lin[lf[i]-1];i64 a=w.c[e1],b=e2>=0?w.c[e2]:a;f64 s=(f64)q.nmin*(rs[i]+a+(e2>=0?b:0)),l=s+(f64)fr*min(rl[i],min(a,b)),h=s+(f64)fr*max(rh[i],max(a,b));if(l>w.HI||h<w.LO){dead=true;break;}}if(dead)continue;
              if(H){i64 a=q.obj[e1],b=e2>=0?q.obj[e2]:a;if((f64)q.nmin*(os+a+(e2>=0?b:0))+(f64)fr*max(ob,max(a,b))<=H->tau.load(memory_order_relaxed))continue;}}
            bool rok=true;for(int z=0;z<R&&rok;z++){const auto&y=q.rng[z].y;i64 a=y[p],b=a;auto g=[&](int e){if(e>=0){a=max(a,y[e]);b=min(b,y[e]);}};g(e1);g(e2);g(T.a);g(T.b);for(int i=0;i<sc;i++)g(o.c[i]);rok=a-b>=q.rng[z].lo&&a-b<=q.rng[z].hi;}if(rok)al.push_back({e1,e2});}
          if(al.empty())return;lo.ts+=al.size();
          if(whole){if(!ready){rightSide(r,p,T.a,T.b);ready=true;}amounts5(o,sc,[&](const Outer&w){OC c=outer(w);for(auto&e:al)wholeSet(r,c,e.data(),T.a,T.b,mode<2,mode==0,lo,H);});return;}
          OC c=outer(o);for(auto&el:al){int e[4]={el[0],el[1],T.a,T.b};for(auto&u:BL)for(auto&v:BL)for(auto&w:BL)for(auto&z:BL){int l[4]={u.first,v.first,w.first,z.first},s[4]={u.second,v.second,w.second,z.second};bool sk=false;if(el[1]<0){if(&v!=&BL[0])sk=true;l[1]=0;s[1]=1;}if(T.b<0){if(&z!=&BL[0])sk=true;l[3]=0;s[3]=1;}if(sk||l[0]+l[1]+l[2]+l[3]>q.N-q.nmin)continue;ctx(x,e,s,c);if(!x.rngOk)break;SL z_;root(x,l,z_);refine(x,0,l,z_,allBits(),lo,H);} } };
        function<void(int,int)>pick=[&](int i,int from){if(i==sc){fixedSet();return;}for(int e=from;e<p-(sc-1-i);e++){o.c[i]=e;pick(i+1,e+1);}};pick(0,sa); }
      #pragma omp critical
      {tot.rx+=lo.rx;tot.gap=min(tot.gap,lo.gap);tot.cnt+=lo.cnt;tot.cand+=lo.cand;tot.boxes+=lo.boxes;tot.full+=lo.full;tot.ts+=lo.ts;tot.hash+=lo.hash;if(P.print)tot.items.insert(tot.items.end(),lo.items.begin(),lo.items.end());tot.k4+=lo.k4;tot.pre+=lo.pre;tot.wh+=lo.wh;} }
    fin(R_,tot,H,t0,c0);R_.st["sets"]=tot.wh;R_.st["left_rows"]=tot.pre;return R_; }
  template<class F>void amounts5(Outer&o,int sc,const F&f)const{ if(!sc){f(o);return;}amounts(o,0,q.N,f); }
  void fin(Result&r,const Loc&t,Heap*H,f64 t0,f64 c0)const{r.count=t.cnt;r.hash=t.hash;r.library=q.library();r.st["super_tests"]=t.stt;r.st["group_tests"]=t.gt;r.st["tile_tests"]=t.pt;r.st["tile_pairs_open"]=t.ts;r.st["box_steps"]=t.boxes;r.st["candidates_evaluated"]=t.cand;r.st["counted_in_blocks"]=t.full;r.items=t.items;r.st["kernel_boxes"]=t.k4;if(q.needE()||anyD){r.st["log_settled"]=t.rx;if(t.rx&&t.gap<1e9)r.st["log_closest"]=t.gap;}if(H){r.top=H->h;sort(r.top.begin(),r.top.end());}
#ifdef CJ_COUNT
    for(int i=0;i<3;i++){r.st["open_level_"+to_string(i)]=cOpen[i];}for(int i=0;i<7;i++){r.st["dropped_side_"+to_string(1<<i)]=cDrop[i];r.st["whole_side_"+to_string(1<<i)]=cFull[i];r.st["tested_side_"+to_string(1<<i)]=cTest[i];}
#endif
#ifdef CJ_ERR
    r.st["err_pair"]=errR[0];r.st["err_omega"]=errR[1];r.st["err_lambda"]=errR[2];r.st["err_pair_n"]=errN[0];r.st["err_omega_n"]=errN[1];r.st["err_lambda_n"]=errN[2];
#endif
#ifdef CJ_AUDIT
    r.st["audited_boxes"]=aBox;r.st["audited_candidates"]=aCand;r.st["audit_errors"]=aBad;
#endif
    r.wallTotal=wall()-t0;r.cpu=cpus()-c0;}
};
} // namespace cj
