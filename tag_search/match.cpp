// SPDX-License-Identifier: Apache-2.0
#include <metis.h>
#include <vector>
#include <map>
#include <cmath>
#include <cassert>
#include <array>
#include <iostream>
#include <fstream>
#include <algorithm>
#include <numeric>
#include <random>
using namespace std;
using V=vector<int>;
using A=array<int,10>;
struct Net{int w;V ids;A c={};};
int main(int argc,char**argv){
 string dir=argv[1];ifstream f(dir+"/graph");int n,m,e;assert(f>>n>>m>>e);
 vector<Net> nets(e);vector<V> inc(n);V w(n),ext(n);A init={};
 for(int i=0;i<n;i++){assert(f>>w[i]>>ext[i]);init[ext[i]]+=w[i];}
 int cap=*max_element(init.begin(),init.end());
 int lower=*min_element(init.begin(),init.end());
 if(dir=="rizzo")cap=105LL*m/1000;
 auto ss=[&](const A& load){long long z=0;for(int a:load){long long x=10LL*a-m;z+=x*x;}return z;};
 auto ssmax=ss(init);
 vector<map<int,int>> adj(n);int total=0;
 for(int k=0;k<e;k++){
  int s;auto& a=nets[k];assert(f>>s>>a.w);a.ids.resize(s);total+=s*a.w;
  for(int& i:a.ids){assert(f>>i);inc[i].push_back(k);}
  for(int i:a.ids)for(int j:a.ids)if(i!=j)adj[i][j]+=60*a.w/(s-1);
 }
 vector<idx_t> off(1),nbr,weight,vw(w.begin(),w.end()),as(n);
 for(auto& row:adj){for(auto [j,l]:row){nbr.push_back(j);weight.push_back(l);}off.push_back(nbr.size());}
 idx_t opt[METIS_NOPTIONS],nv=n,nc=1,np=10,obj;
 auto initmetis=[&](int seed){
  METIS_SetDefaultOptions(opt);opt[METIS_OPTION_SEED]=seed;opt[METIS_OPTION_UFACTOR]=max(1,int(10000.*cap/m-1000));opt[METIS_OPTION_NITER]=25;
  auto fn=seed%2?METIS_PartGraphKway:METIS_PartGraphRecursive;
  int ok=fn(&nv,&nc,off.data(),nbr.data(),vw.data(),nullptr,weight.data(),&np,nullptr,nullptr,opt,&obj,as.data());
  assert(ok==METIS_OK);return V(as.begin(),as.end());
 };
 auto score=[&](const V& p){int sum=0;for(auto& a:nets){int mask=0;for(int u:a.ids)mask|=1<<p[u];sum+=a.w*(__builtin_popcount(mask)-1);}return sum;};
 int ref=score(ext);cerr<<dir<<" cap "<<cap<<" ref "<<ref<<"\n";
 mt19937 gen(23151);V best;int optimum=1000000000,top=m;
 string output="matched/"+dir;

 double unit=double(total)/n;
 int trials=stoi(argv[2]);
 for(int run=0;run<trials;run++){
  V p=run%4==3&&!best.empty()?best:initmetis(run+13);
  A load={};for(int i=0;i<n;i++)load[p[i]]+=w[i];
  for(auto& a:nets){a.c={};for(int u:a.ids)a.c[p[u]]++;}
  int value=score(p);
  auto save=[&](){
   int hi=*max_element(load.begin(),load.end());
   if(hi>cap||*min_element(load.begin(),load.end())<lower||ss(load)>ssmax||value>optimum||(value==optimum&&hi>=top))return;
   best=p;optimum=value;top=hi;
  };
  save();
  double start=run%4==3?.035:run%4==2?.155:.075;
  int steps=95;
  for(int step=0;step<steps;step++){
   double t=double(step)/steps,T=unit*start*exp(-4.9*t),lambda=unit*(0.50+6*t*t+100*pow(t,12));
   auto penalty=[&](int v){double x=max(0.,double(max(v-cap,lower-v))*n/m);double y=double(v-.1*m)*n/m;return x*(.65+x)+0.01*y*y;};
   for(int it=0;it<n*(n<150?22:9);it++){
    int u=gen()%n,r=p[u],d;
    if(gen()%5 && off[u]<off[u+1]){int h=off[u]+gen()%(off[u+1]-off[u]);d=p[nbr[h]];}
    else d=gen()%10;
    if(r==d)continue;
    int v=-1;
    if(gen()%100<(n<150?66:34)){
     if(gen()%2 || off[u]==off[u+1]){int j=gen()%n;for(int a=0;a<45;a++){if(p[j]==d){v=j;break;}j=gen()%n;}}
     else{int h=off[u]+gen()%(off[u+1]-off[u]);if(p[nbr[h]]==d)v=nbr[h];}
    }
    int diff=w[u]-(v<0?0:w[v]);
    double cost=lambda*(penalty(load[r]-diff)+penalty(load[d]+diff)-penalty(load[r])-penalty(load[d]));
    double limit=T*(-log((gen()+1.)/4294967297.));
    if(cost>limit+unit*4)continue;
    int delta=0;
    for(int k:inc[u]){
     auto& a=nets[k];delta+=a.w*((a.c[d]==0)-(a.c[r]==1));a.c[d]++;a.c[r]--;
    }
    if(v>=0)for(int k:inc[v]){
     auto& a=nets[k];delta+=a.w*((a.c[r]==0)-(a.c[d]==1));a.c[r]++;a.c[d]--;
    }
    if(cost+delta<limit){
     value+=delta;load[r]-=diff;load[d]+=diff;p[u]=d;if(v>=0)p[v]=r;save();
    }else{
     for(int k:inc[u]){auto& a=nets[k];a.c[d]--;a.c[r]++;}
     if(v>=0)for(int k:inc[v]){auto& a=nets[k];a.c[r]--;a.c[d]++;}
    }
   }
  }
  assert(value==score(p));
  if(!best.empty()){
   assert(score(best)==optimum);
   ofstream out(output);for(int x:best)out<<x<<" ";out<<endl;
   cerr<<dir<<" "<<run<<" "<<optimum<<" "<<top<<" "<<100.-100.*optimum/ref<<"%\n";
  }
 }
}
