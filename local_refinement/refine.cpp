// SPDX-License-Identifier: Apache-2.0
#include <queue>
#include <fstream>
#include <chrono>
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
 assert(nonman==0&&neg==0&&zero==0&&missing==0);
 string dir=argv[2];int nr=10,cap=int(105LL*m/1000),mean=(m+9)/10;
 vector<int> tagpart=part,external(m);vector<int> owner(65536,-1);
 File pf(file+".part");assert(pf.count()==2*tags.size());
 for(int i=0;i<tags.size();i++){int id=pf.count();owner.at(id)=pf.count();}pf.end();
 for(int i=0;i<m;i++){external[i]=owner.at(t[i].t);assert(external[i]>=0&&external[i]<nr);pin[i]=pin[i]||intra[t[i].t];}
 vector<array<int,4>> nbr(m,{-1,-1,-1,-1});vector<char> degree(m);
 auto bath=[&](int i){return !intra[t[i].t];};
 for(auto [a,b]:adj)if(bath(a)&&bath(b)){nbr[a][degree[a]++]=b;nbr[b][degree[b]++]=a;}
 vector<Edge>().swap(adj);
 vector<unsigned> key(m);vector<array<float,3>> xyz(m);
 for(int i=0;i<m;i++)if(!pin[i])for(int d=0;d<3;d++){
   double sum=0;for(int u:t[i].v)sum+=p[u].x[d]-lo[d];xyz[i][d]=sum/4;
   unsigned bin=unsigned(1023*(sum/4)/width);
   for(int b=0;b<10;b++)key[i]|=((bin>>b)&1u)<<(3*b+d);
 }
 vector<P>().swap(p);
 array<int,10> load;
 auto reset=[&](const vector<int>& init){part=init;load.fill(0);for(int r:part)load[r]++;};
 auto move=[&](int i,int dest){assert(!pin[i]&&part[i]!=dest);load[part[i]]--;load[dest]++;part[i]=dest;};
 auto report=[&](string mode,const vector<int>& base){
  vector<unsigned short> masks(n);int cuts=0,num=0;
  ofstream out(dir+"/"+mode+".bin",ios::binary);assert(out);
  for(int i=0;i<m;i++){
   if(pin[i])assert(part[i]==base[i]);
   num+=part[i]!=base[i];out.put(char(part[i]));
   if(bath(i))for(int u:t[i].v)masks[u]|=1u<<part[i];
   for(int k=0;k<degree[i];++k)cuts+=part[i]!=part[nbr[i][k]];
  }
  out.close();assert(out);
  int halo=0,counts[10][10]={};
  for(unsigned u:masks)if(u){halo+=__builtin_popcount(u)-1;int src=__builtin_ctz(u);
    for(int r=src+1;r<10;r++)if(u&(1u<<r))counts[src][r]++;}
  ofstream h(dir+"/halo_"+mode+".txt");
  for(auto& row:counts){for(int k:row)h<<k<<" ";h<<"\n";}
  cout<<"RESULT "<<mode<<" "<<m<<" "<<*min_element(load.begin(),load.end())<<" "<<*max_element(load.begin(),load.end())<<" "<<cuts/2<<" "<<halo<<" "<<num<<endl;
 };
 auto morton=[&](int limit){
  reset(tagpart);
  vector<vector<pair<unsigned,int>>> cand(nr);
  for(int i=0;i<m;i++)if(!pin[i]&&load[part[i]]>limit)cand[part[i]].emplace_back(key[i],i);
  int dest=0;
  for(int r=0;r<nr;r++){sort(cand[r].begin(),cand[r].end());for(auto item:cand[r]){
    if(load[r]<=limit)break;while(load[dest]>=mean)dest++;move(item.second,dest);}}
 };
 reset(tagpart);report("tag",tagpart);
 morton(mean);report("morton",tagpart);
 morton(cap);report("tol",tagpart);
 reset(external);report("ext",external);
 auto refine=[&](string name,const vector<int>& base){
  reset(base);if(*max_element(load.begin(),load.end())<=cap){report(name,base);return;}
  vector<array<unsigned short,10>> hits(n);
  for(int i=0;i<m;i++)if(bath(i))for(int u:t[i].v)++hits[u][part[i]];
  auto cost=[&](int i,int d){
   int r=part[i],dv=0,df=0;
   for(int u:t[i].v)dv+=(hits[u][d]==0)-(hits[u][r]==1);
   for(int j=0;j<degree[i];j++){int x=part[nbr[i][j]];df+=(x==r)-(x==d);}
   return 8*dv+df;
  };
  auto apply=[&](int i,int d){
   for(int u:t[i].v){--hits[u][part[i]];++hits[u][d];}move(i,d);
  };
  vector<int> seen(m,-1);
  vector<int> border;
  // Move face-connected patches to an existing neighbour, preferring a wide contact.
  int aim=int(104LL*m/1000);
  bool blocked[10][10]={};
  for(int step=0;step<110;step++){
   int r=int(max_element(load.begin(),load.end())-load.begin());if(load[r]<=cap)break;
   array<int,10> contact={};border.clear();
   for(int i=0;i<m;i++)if(!pin[i]&&part[i]==r){
    for(int k=0;k<degree[i];k++){int d=part[nbr[i][k]];if(d!=r&&load[d]<aim&&!blocked[r][d]){contact[d]++;border.push_back(i);}}
   }
   int d=-1;double best=0;
   for(int k=0;k<nr;k++)if(contact[k]){
    double q=sqrt(double(min(aim-load[k],load[r]-aim)))*contact[k];
    if(q>best){d=k;best=q;}}
   int amount=0;
   if(d<0){
    // No spare adjacent rank. Pass excess through a face neighbour toward capacity.
    int links[10][10]={};
    for(int i=0;i<m;i++)if(!pin[i])for(int j=0;j<degree[i];++j){
     int x=part[i],y=part[nbr[i][j]];if(x!=y&&!blocked[x][y])links[x][y]++;
    }
    int parent[10];fill(parent,parent+10,-1);parent[r]=r;
    vector<int> q{r};int goal=-1;
    for(int j=0;j<q.size()&&goal<0;j++){
     int x=q[j];vector<pair<int,int>> choices;
     for(int y=0;y<10;y++)if(links[x][y]&&parent[y]==-1)choices.emplace_back(-links[x][y],y);
     sort(choices.begin(),choices.end());
     for(auto xy:choices){int y=xy.second;parent[y]=x;q.push_back(y);if(load[y]<aim){goal=y;break;}}
    }
    if(goal<0)break;
    amount=min(load[r]-aim,aim-load[goal]);
    d=goal;while(parent[d]!=r)d=parent[d];
    border.clear();
    for(int i=0;i<m;i++)if(part[i]==r&&!pin[i])for(int j=0;j<degree[i];j++)
     if(part[nbr[i][j]]==d){border.push_back(i);break;}
   }else amount=min(aim-load[d],load[r]-aim);
   int done=0;
   sort(border.begin(),border.end(),[&](int i,int j){return tie(key[i],i)<tie(key[j],j);});
   auto touches=[&](int i){for(int k=0;k<degree[i];k++)if(part[nbr[i][k]]==d)return true;return false;};
   for(int seed:border){
    if(done==amount)break;
    if(part[seed]!=r||!touches(seed))continue;
    using Item=tuple<double,unsigned,int>;
    priority_queue<Item,vector<Item>,greater<Item>> queue;
    auto push=[&](int i){
     if(pin[i]||part[i]!=r||seen[i]==step)return;
     seen[i]=step;double ds=0;for(int a=0;a<3;a++){double diff=xyz[i][a]-xyz[seed][a];ds+=diff*diff;}
     double bias=width/cbrt(double(m))*0.16;
     queue.emplace(sqrt(ds)+bias*cost(i,d),key[i],i);
    };
    push(seed);
    while(!queue.empty()&&done<amount){
     int i=get<2>(queue.top());queue.pop();apply(i,d);done++;
     for(int k=0;k<degree[i];k++)push(nbr[i][k]);
    }
   }
   if(done<amount)blocked[r][d]=true;
   if(!done)continue;
  }
  // Improve the cut subject to the 5% cap, without changing protected ownership.
  for(int sweep=0;sweep<10;sweep++){
   int changed=0;
   for(int z=0;z<m;z++){
    int i=(sweep%2)?m-1-z:z;if(pin[i])continue;
    int r=part[i],win=-1,score=0;
    for(int k=0;k<degree[i];k++){int d=part[nbr[i][k]];if(d==r||load[d]>=cap)continue;
     int q=cost(i,d);if(q<score){score=q;win=d;}}
    if(win!=-1){apply(i,win);changed++;}
   }
   if(!changed)break;
  }
  report(name,base);
 };
 refine("near",tagpart);refine("hybrid",external);
}
