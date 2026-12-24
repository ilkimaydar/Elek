// the blind reader: conjunction "size mismatch <= t and lo < enthalpy < hi" counted by intervals in the last amount; no alloy is visited. One thread.
// All functions are whole numbers at whole x, limits lie half way between whole numbers, so a root is never closer than 1e-7 to an integer and rounding cannot flip a decision.
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <cstring>
#include <ctime>
#include <algorithm>
typedef long long ll; typedef double D; const int N=100; int E,r[40],vec[40],H[40][40]; char nm[40][4];
static double cpu(){timespec t;clock_gettime(CLOCK_PROCESS_CPUTIME_ID,&t);return t.tv_sec+1e-9*t.tv_nsec;}
#define MX(a,b) ((a)>(b)?(a):(b))
#define MN(a,b) ((a)<(b)?(a):(b))
ll lines=0;
template<bool SZ,bool EN> ll set_(const int*m,ll LOW,ll HIG,ll tn){ // limits: LOW < Q10 < HIG ; size: 1e6 (N q - s^2) <= tn S^2
  int a1=r[m[0]]-r[m[4]],a2=r[m[1]]-r[m[4]],a3=r[m[2]]-r[m[4]],a4=r[m[3]]-r[m[4]],re=r[m[4]],h=H[m[3]][m[4]],h03=H[m[0]][m[3]],h13=H[m[1]][m[3]],h23=H[m[2]][m[3]],h04=H[m[0]][m[4]],h14=H[m[1]][m[4]],h24=H[m[2]][m[4]],h01=H[m[0]][m[1]],h02=H[m[0]][m[2]],h12=H[m[1]][m[2]];
  const D hiq=HIG-.5,loq=LOW+.5, A=-h, a=A>0?hiq:loq, b=A>0?loq:hiq, As=-(1e6+tn)*(D)a4*a4; D c=0;
  auto ok=[&](int n1,int n2,int x3,int x4){ll s=(ll)a1*n1+a2*n2+a3*x3+a4*x4,q=(ll)a1*a1*n1+(ll)a2*a2*n2+(ll)a3*a3*x3+(ll)a4*a4*x4,S=N*re+s;return 1000000LL*(N*q-s*s)<=tn*S*S;};
  for(int n1=1;n1<=96;n1++)for(int n2=1;n1+n2<=97;n2++){int T=N-n1-n2,L=T-2; if(SZ&&!(ok(n1,n2,T-2,1)||ok(n1,n2,1,T-2)||ok(n1,n2,1,1)))continue; lines+=L;
    const D s0=a1*n1+a2*n2,q0=(D)a1*a1*n1+(D)a2*a2*n2,u0=h03*n1+h13*n2,v0=h04*n1+h14*n2,w0=h02*n1+h12*n2,k0=(D)h01*n1*n2; D cc=0;
    #pragma GCC ivdep
    for(int n3=1;n3<=L;n3++){D M=T-n3-1,il=1,ih=0,jl=1,jh=M,kl=1,kh=0;
      if(SZ){D s=s0+a3*n3,q=q0+(D)a3*a3*n3,S=N*re+s,B=1e6*((D)N*a4*a4-2*a4*s)-2.0*tn*a4*S,C=1e6*(N*q-s*s)-tn*S*S-.5,d=B*B-4*As*C,w=std::sqrt(d>0?d:0);
        D x1=a4?(B-w)/(-2*As):1,x2=a4?(B+w)/(-2*As):0; il=std::floor(x1)+1;ih=std::ceil(x2)-1;bool none=a4?d<=0:C<=0;il=none?1:(a4?il:1);ih=none?0:(a4?ih:M);}
      if(EN){D u=u0+h23*n3,v=v0+h24*n3,X=M+1,B=u-v+h*X,C=k0+w0*n3+v*X;
        if(h){D d1=B*B-4*A*(C-a),d2=B*B-4*A*(C-b),w1=std::sqrt(d1>0?d1:0),w2=std::sqrt(d2>0?d2:0),z=1/(2*std::fabs(A)),mid=A>0?-B:B; jl=std::ceil((mid-w1)*z);jh=std::floor((mid+w1)*z);jh=d1>0?jh:jl-1;kl=std::ceil((mid-w2)*z);kh=std::floor((mid+w2)*z);kh=d2>0?kh:kl-1;}
        else{D p=(loq-C)/(B?B:1),q=(hiq-C)/(B?B:1),in=(C>loq)&(C<hiq);jl=B?std::ceil(MN(p,q)):1;jh=B?std::floor(MX(p,q)):(in?M:0);}}
      jl=MX(jl,1);jh=MN(jh,M);D J=MX(jh-jl+1,0),kl2=MX(kl,jl),kh2=MN(kh,jh),K=MX(kh2-kl2+1,0),l2=MX(il,jl),h2=MN(ih,jh),I=MX(h2-l2+1,0),l3=MX(l2,kl),h3=MN(h2,kh),Z=MX(h3-l3+1,0);
      cc+=J-K-I+Z;}
    c+=cc;}
  return (ll)c;}
ll brute(const int*m,ll LOW,ll HIG,ll tn){ll c=0;int n[5];for(n[0]=1;n[0]<=96;n[0]++)for(n[1]=1;n[0]+n[1]<=97;n[1]++)for(n[2]=1;n[0]+n[1]+n[2]<=98;n[2]++)for(n[3]=1;n[0]+n[1]+n[2]+n[3]<=99;n[3]++){n[4]=100-n[0]-n[1]-n[2]-n[3];ll S=0,Z=0,Q=0;for(int i=0;i<5;i++){S+=n[i]*r[m[i]];Z+=(ll)n[i]*r[m[i]]*r[m[i]];for(int j=0;j<i;j++)Q+=(ll)H[m[i]][m[j]]*n[i]*n[j];}c+=(tn<0||1000000LL*(N*Z-S*S)<=tn*S*S)&&Q>LOW&&Q<HIG;}return c;}
int main(int ac,char**av){FILE*f=fopen(av[1],"r");if(fscanf(f,"%d",&E)!=1)return 1;for(int i=0;i<E;i++)if(fscanf(f,"%3s %d %d",nm[i],r+i,vec+i)!=3)return 1;for(int i=0;i<E;i++)for(int j=0;j<E;j++)if(fscanf(f,"%d",&H[i][j])!=1)return 1;fclose(f);
  int mode=atoi(av[2]),step=ac>3?atoi(av[3]):1,chk=ac>4?atoi(av[4]):0;ll c=0,sets=0;long k=0;double t0=cpu();int bad=0;const ll LO=-290000,HI=80000; // 6.6 percent: "<=" and "<" give the same count unless an alloy lies on the limit
  for(int a=0;a<E;a++)for(int b1=a+1;b1<E;b1++)for(int d=b1+1;d<E;d++)for(int e=d+1;e<E;e++)for(int g=e+1;g<E;g++){if(k++%step)continue;int m[5]={a,b1,d,e,g},s[5];memcpy(s,m,sizeof s);sets++;
    std::sort(s,s+5,[](int x,int y){return r[x]<r[y];});int q[5]={s[1],s[2],s[3],s[0],s[4]};
    ll z=mode==0?set_<true,false>(q,0,0,4356):mode==1?set_<false,true>(q,LO,HI,0):set_<true,true>(q,LO,HI,4356);c+=z;
    if(chk){ll y=brute(m,mode==0?-(1LL<<60):LO,mode==0?(1LL<<60):HI,mode==1?-1:4356);bad+=y!=z;}}
  printf("mode %d sets %lld count %lld wrong sets %s%d lines %lld cpu %.2f s\n",mode,sets,c,chk?"":"(not checked) ",bad,lines,cpu()-t0);}
