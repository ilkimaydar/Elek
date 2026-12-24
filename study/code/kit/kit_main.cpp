// kit_main.cpp - command line for the engine of the independent team (the baseline step): grid spaces only, element table from a file. usage: kit query.txt <0 enum | 3 loops> threads
#include "engine.hpp"
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <sstream>
int main(int c,char**v){ std::ifstream f(v[1]);int np,E,m,W,k;f>>np;Table t;t.np=np;t.v.assign(size_t(np)*NZ,NAN);f>>E;std::vector<int> z(E);for(int&x:z)f>>x;for(int p=0;p<np;p++)for(int i=0;i<E;i++)f>>t.v[size_t(p)*NZ+z[i]];f>>m>>W>>k;std::vector<Con> q;
  auto num=[](const std::string&s){return s=="inf"?INFINITY:s=="-inf"?-INFINITY:strtod(s.c_str(),0);};for(int i=0;i<k;i++){int s,p;std::string a,b;f>>s>>p>>a>>b;q.push_back({s,p,num(a),num(b)});}
  try{ auto T0=std::chrono::steady_clock::now();Grid g(z,m,W);Result r=run_query(g,t,q,atoi(v[2]),COUNT,atoi(v[3]));double s=std::chrono::duration<double>(std::chrono::steady_clock::now()-T0).count();printf("{\"count\":%llu,\"library\":%llu,\"wall\":%.5f,\"tested\":%llu,\"rechecked\":%llu,\"note\":\"%s\"}\n",(unsigned long long)r.count,(unsigned long long)g.count(),s,(unsigned long long)r.tested,(unsigned long long)r.recheck,r.note); }
  catch(const std::exception&e){ printf("{\"error\":\"%s\"}\n",e.what());return 1; } return 0; }
