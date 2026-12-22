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
 string dir=argv[1];ifstream f("../"+dir+"/graph");int n,m,e;assert(f>>n>>m>>e);
 vector<Net> nets(e);vector<V> inc(n);V w(n),ext(n);A init={};
 for(int i=0;i<n;i++){assert(f>>w[i]>>ext[i]);init[ext[i]]+=w[i];}
 int cap=*max_element(init.begin(),init.end());
 int bound=stoi(argv[3]);
 ifstream ff(dir+".surf");
 V face(n),cell(n);double F=0,C=0;
 for(int i=0;i<n;i++){assert(ff>>face[i]>>cell[i]);F+=face[i];C+=cell[i];}
 double incumbent=1e20;
 auto square=[](double x){return x*x;};
 auto loss=[&](int w,int a,int b){
  double vol=w*10./m-1,surf=10.*a/F-1,inside=10.*b/C-1;
  double work=.57*vol+.38*surf+.05*inside;
  return 0.60*square(vol)+0.13*square(surf)+0.025*square(inside)+3.6*square(max(0.,work))+.55*square(max(0.,surf));
 };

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
 string output=dir+".assignment";

 double unit=double(total)/n;
 int trials=stoi(argv[2]);
 for(int run=0;run<trials;run++){
  V p=run%4==3&&!best.empty()?best:initmetis(run+13);
  if(run<2){ifstream alt(run==0?"../"+dir+"/new":"../matched/"+dir);for(auto& x:p)assert(alt>>x);}
  A load={},fc={},ic={};for(int i=0;i<n;i++){load[p[i]]+=w[i];fc[p[i]]+=face[i];ic[p[i]]+=cell[i];}
  for(auto& a:nets){a.c={};for(int u:a.ids)a.c[p[u]]++;}
  int value=score(p);
  auto save=[&](){
   int hi=*max_element(load.begin(),load.end());
   if(hi>cap||*min_element(load.begin(),load.end())==0||value>=bound)return;
   double obj=double(value)/bound;
   for(int j=0;j<10;j++)obj+=loss(load[j],fc[j],ic[j])*.67;
   if(obj>=incumbent)return;
   incumbent=obj;
   best=p;optimum=value;top=hi;
  };
  save();
  double start=run%4==3?.034:run%4==2?.17:.09;
  int steps=85;double priority=run%3==0?.22:run%3==1?.68:1.55;
  for(int step=0;step<steps;step++){
   double t=double(step)/steps,T=unit*start*exp(-4.9*t),lambda=unit*(0.50+6*t*t+100*pow(t,12));
   auto penalty=[&](int v){double x=max(0.,double(v-cap)*n/m);return x*(.65+x);};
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
    int df=face[u]-(v<0?0:face[v]),di=cell[u]-(v<0?0:cell[v]);
    cost+=priority*bound*(loss(load[r]-diff,fc[r]-df,ic[r]-di)+loss(load[d]+diff,fc[d]+df,ic[d]+di)-loss(load[r],fc[r],ic[r])-loss(load[d],fc[d],ic[d]));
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
     fc[r]-=df;fc[d]+=df;ic[r]-=di;ic[d]+=di;value+=delta;load[r]-=diff;load[d]+=diff;p[u]=d;if(v>=0)p[v]=r;save();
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
   cerr<<dir<<" "<<run<<" "<<optimum<<" "<<top<<" "<<incumbent<<" "<<100.-100.*optimum/ref<<"%\n";
  }
 }
}
