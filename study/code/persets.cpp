// persets.cpp - how many answers every set of five metals holds. The engine (cj.hpp) is the frozen one and is not changed; only the loop over the sets stands here.
// A set with at most 600,000 alloys is tested whole (prefix search with the corner test), a larger one is divided into boxes; both are the functions of the search.
// usage: persets query.txt threads [file for the counts, one 32-bit number per set in the order p,a,b,e1,e2]    prints one line of JSON
#include "cj.hpp"
int main(int c,char**v){ using namespace cj; if(c<3)return 1;Query q=Query::read(v[1]);Params P;P.threads=atoi(v[2]);Engine G(q,P);if(q.m!=5||!G.fast||q.topk||q.rng.size()){fprintf(stderr,"persets: five metals, counts, no limits on ranges\n");return 3;}
  const f64 t0=wall(),c0=cpus();const bool whole=G.subPoints()<=600000;const int E=q.E,mx=min(q.nmax,q.N-(q.m-1)*q.nmin);const auto BL=Engine::blocks(q.nmin,mx,64);G.makeTri(2,2);
  struct Tk{int p,a,b;size_t at;};vector<Tk>tk;size_t n=0;for(int p=2;p<E-2;p++)for(int a=p+1;a<E;a++)for(int b=a+1;b<E;b++){tk.push_back({p,a,b,n});n+=(size_t)p*(p-1)/2;}
  vector<u32>cnt(n,0);f64 total=0;
  #pragma omp parallel num_threads(P.threads)
  { Engine::Loc lo;Engine::RS r;unique_ptr<Engine::PC>px(new Engine::PC);Engine::PC&x=*px;
    #pragma omp for schedule(dynamic,1) nowait
    for(size_t k=0;k<tk.size();k++){ const Tk&T=tk[k];Engine::Outer o;o.p=T.p;o.nf=0;const Engine::OC oc=G.outer(o);if(whole)G.rightSide(r,T.p,T.a,T.b);size_t at=T.at;
      for(int e1=0;e1<T.p;e1++)for(int e2=e1+1;e2<T.p;e2++){ const f64 before=lo.cnt;const int two[2]={e1,e2},e[4]={e1,e2,T.a,T.b};
        if(whole)G.wholeSet(r,oc,two,T.a,T.b,true,true,lo,nullptr);
        else for(auto&u:BL)for(auto&w:BL)for(auto&y:BL)for(auto&z:BL){int l[4]={u.first,w.first,y.first,z.first},s[4]={u.second,w.second,y.second,z.second};if(l[0]+l[1]+l[2]+l[3]>q.N-q.nmin)continue;G.ctx(x,e,s,oc);Engine::SL z_;G.root(x,l,z_);G.refine(x,0,l,z_,G.allBits(),lo,nullptr);}
        cnt[at++]=(u32)llround(lo.cnt-before); } }
    #pragma omp critical
    total+=lo.cnt; }
  size_t with=0;vector<u32>nz;vector<f64>sets(E,0),answers(E,0);vector<pair<u32,array<int,5>>>best;
  for(auto&T:tk){size_t at=T.at;for(int e1=0;e1<T.p;e1++)for(int e2=e1+1;e2<T.p;e2++){const u32 z=cnt[at++];if(!z)continue;with++;nz.push_back(z);array<int,5>S{e1,e2,T.p,T.a,T.b};for(int e:S){sets[e]++;answers[e]+=z;}best.push_back({z,S});}}
  sort(nz.begin(),nz.end());const size_t top=min<size_t>(30,best.size());partial_sort(best.begin(),best.begin()+top,best.end(),[](auto&a,auto&b){return a.first>b.first;});
  printf("{\"sets\":%zu,\"with_answers\":%zu,\"count\":%.0f,\"whole\":%d,\"alloys_per_set\":%.0f,\"wall\":%.4f,\"cpu\":%.4f,\"quantiles\":[",n,with,total,(int)whole,q.library()/n,wall()-t0,cpus()-c0);
  for(int i=0;i<=10;i++)printf("%s%u",i?",":"",nz.empty()?0u:nz[min(nz.size()-1,nz.size()*i/10)]);printf("],\"sets_per_metal\":[");for(int e=0;e<E;e++)printf("%s%.0f",e?",":"",sets[e]);printf("],\"answers_per_metal\":[");for(int e=0;e<E;e++)printf("%s%.0f",e?",":"",answers[e]);printf("],\"top\":[");
  for(size_t i=0;i<top;i++)printf("%s[%u,%d,%d,%d,%d,%d]",i?",":"",best[i].first,best[i].second[0],best[i].second[1],best[i].second[2],best[i].second[3],best[i].second[4]);printf("]}\n");
  if(c>3){FILE*f=fopen(v[3],"wb");fwrite(cnt.data(),4,cnt.size(),f);fclose(f);} return 0; }
