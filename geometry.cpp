// SPDX-License-Identifier: Apache-2.0
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <vector>
#include <string>
using namespace std;
struct P{double x[3];};
struct T{int v[4],t;};
struct F{int a,b,c,i;};
struct Edge{int i,j;};
struct File {
 FILE* f;File(string p){f=fopen(p.c_str(),"r");assert(f);}
 ~File(){fclose(f);}
 int count(){int n;assert(fscanf(f,"%d",&n)==1);return n;}
 void end(){char c;assert(fscanf(f," %c",&c)==EOF);}
};
int main(int argc,char**argv){
 string file=argv[1];
 vector<int> intra(65536,-1), nt(65536), tags, mp(65536,-1);
 int nc=0,ne=0;
 for(int k=0;k<2;k++){
   File a(file+(k?".intra":".extra"));int n=a.count();if(k)nc=n;else ne=n;
   for(int i=0;i<n;i++){int tag=a.count();assert(tag>=0&&tag<65536&&intra[tag]<0);intra[tag]=k;tags.push_back(tag);}a.end();
 }
 sort(tags.begin(),tags.end());int j=0;
 for(int r=0;r<10;r++)for(int k=0;k<tags.size()/10+(r<tags.size()%10);k++)mp[tags[j++]]=r;
 File a(file+".pts");int n=a.count();vector<P> p(n);double lo[3]={1e10,1e10,1e10},hi[3]={-1e10,-1e10,-1e10};
 for(auto& q:p)for(int d=0;d<3;d++){double& x=q.x[d];assert(fscanf(a.f,"%lf",&x)==1&&isfinite(x));lo[d]=min(lo[d],x);hi[d]=max(hi[d],x);}a.end();
 double width=max({hi[0]-lo[0],hi[1]-lo[1],hi[2]-lo[2]});
 File e(file+".elem"),lon(file+".lon");int m=e.count();assert(lon.count()==1);
 vector<T> t(m);vector<bool> used(n),pin(m);vector<int> part(m);
 vector<F> f;f.reserve(4LL*m);
 int neg=0,zero=0;double minvol=1e15,volume=0;
 for(int i=0;i<m;i++){
   auto& b=t[i];char s[8];assert(fscanf(e.f,"%7s",s)==1&&string(s)=="Tt");
   for(auto& u:b.v){u=e.count();assert(u>=0&&u<n);used[u]=true;}
   b.t=e.count();assert(b.t>=0&&b.t<65536&&intra[b.t]>=0);nt[b.t]++;part[i]=mp[b.t];
   double x,y,z;assert(fscanf(lon.f,"%lf%lf%lf",&x,&y,&z)==3&&isfinite(x+y+z)&&x*x+y*y+z*z>0);
   double h[3][3];for(int k=0;k<3;k++)for(int d=0;d<3;d++)h[k][d]=p[b.v[k+1]].x[d]-p[b.v[0]].x[d];
   double v=0;for(int k=0;k<3;k++){int u=(k+1)%3,w=(k+2)%3;v+=h[0][k]*(h[1][u]*h[2][w]-h[1][w]*h[2][u])/6;}
   neg+=v<0;zero+=v==0;minvol=min(minvol,v);volume+=v;
   int q[4];copy_n(b.v,4,q);sort(q,q+4);assert(adjacent_find(q,q+4)==q+4);
   f.push_back({q[0],q[1],q[2],i});f.push_back({q[0],q[1],q[3],i});f.push_back({q[0],q[2],q[3],i});f.push_back({q[1],q[2],q[3],i});
 }
 e.end();lon.end();int missing=0;for(int v:tags)missing+=!nt[v];
 cout<<"points "<<n<<" tets "<<m<<" intra "<<nc<<" extra "<<ne<<" missing_tags "<<missing<<" unused_points "<<count(used.begin(),used.end(),false)<<" neg "<<neg<<" zero "<<zero<<" min_volume "<<minvol<<" total_volume "<<volume<<" tag139 "<<nt[139]<<endl;
 sort(f.begin(),f.end(),[](F a,F b){return a.a!=b.a?a.a<b.a:a.b!=b.b?a.b<b.b:a.c<b.c;});
 vector<Edge> adj;adj.reserve(2LL*m);int nonman=0,mem=0,disc=0;
 for(int i=0,r=0;i<f.size();i=r){
   for(r=i+1;r<f.size()&&f[i].a==f[r].a&&f[i].b==f[r].b&&f[i].c==f[r].c;r++){}
   if(r-i>2){nonman++;continue;}if(r-i<2)continue;
   int a=f[i].i,b=f[i+1].i;adj.push_back({a,b});int x=intra[t[a].t],y=intra[t[b].t];
   if(x!=y){pin[x?b:a]=true;mem++;}else if(x&&t[a].t!=t[b].t)disc++;
 }
 vector<F>().swap(f);cout<<"membranes "<<mem<<" discs "<<disc<<" nonmanifold "<<nonman<<endl;
 auto stats=[&](string mode){
    vector<int> load(10);int cut=0,mc=0,dc=0,bc=0;vector<unsigned> masks(n);
    for(int i=0;i<m;i++){load[part[i]]++;if(!intra[t[i].t])for(int j:t[i].v)masks[j]|=1u<<part[i];}
    for(auto e:adj)if(part[e.i]!=part[e.j]){cut++;int x=intra[t[e.i].t],y=intra[t[e.j].t];if(x!=y)mc++;else if(x)dc++;else bc++;}
    if(argc>2){
      int counts[10][10]={};
      for(unsigned u:masks)if(__builtin_popcount(u)>1){
        int owner=__builtin_ctz(u);
        for(int r=owner+1;r<10;r++)if(u&(1u<<r))counts[owner][r]++;
      }
      FILE* out=fopen((string(argv[2])+"_"+mode+".txt").c_str(),"w");assert(out);
      for(auto& row:counts){for(int k:row)fprintf(out,"%d ",k);fprintf(out,"\n");}fclose(out);
    }
    int halo=0;for(auto u:masks)if(u)halo+=__builtin_popcount(u)-1;
    cout<<mode<<" min "<<*min_element(load.begin(),load.end())<<" max "<<*max_element(load.begin(),load.end())<<" cut "<<cut<<" membrane "<<mc<<" disc "<<dc<<" bath "<<bc<<" extra_vertex_copies "<<halo<<endl;
    return load;
 };
 auto load=stats("tag");int target=(m+9)/10, dest=0;
 vector<vector<pair<unsigned,int>>> candidates(10);
 for(int i=0;i<m;i++)if(load[part[i]]>target&&!intra[t[i].t]&&!pin[i]){
   unsigned key=0;for(int d=0;d<3;d++){double sum=0;for(int v:t[i].v)sum+=p[v].x[d]-lo[d];unsigned bin=unsigned(1023*(sum/4)/width);
     for(int b=0;b<10;b++)key|=((bin>>b)&1u)<<(3*b+d);}
   candidates[part[i]].emplace_back(key,i);
 }
 for(int r=0;r<10;r++){auto& cand=candidates[r];sort(cand.begin(),cand.end());for(auto item:cand){if(load[r]<=target)break;while(load[dest]>=target)dest++;part[item.second]=dest;load[r]--;load[dest]++;}}
 stats("morton");
}
