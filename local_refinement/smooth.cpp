// SPDX-License-Identifier: Apache-2.0
#include <vector>
#include <array>
#include <algorithm>
#include <fstream>
#include <numeric>
#include <iostream>
#include <cassert>
#include <cstdio>
#include <string>
using namespace std;
using byte_t=unsigned char;
using Tet=array<int,4>;
int main(int argc,char**argv){
 string file=argv[1],dir=argv[2];int n,m;
 ifstream pf(file+".pts");assert(pf>>n);
 vector<bool> intra(65536),lock(n);
 ifstream g(file+".intra");int z;assert(g>>z);
 for(int j=0,x;j<z;j++){assert(g>>x);intra[x]=true;}
 FILE*f=fopen((file+".elem").c_str(),"r");assert(f&&fscanf(f,"%d",&m)==1);
 int cap=int(105LL*m/1000);
 vector<Tet> t(m);vector<int> bath,off(n+1);bath.reserve(m);
 for(int i=0;i<m;i++){
  auto& v=t[i];int tag;assert(fscanf(f," Tt %d%d%d%d%d",&v[0],&v[1],&v[2],&v[3],&tag)==5);
  if(intra[tag]){for(int j:v)lock[j]=true;}
  else{bath.push_back(i);for(int j:v)off[j+1]++;}
 }
 fclose(f);partial_sum(off.begin(),off.end(),off.begin());
 vector<int> star(off.back());auto pos=off;
 for(int i:bath)for(int j:t[i])star[pos[j]++]=i;
 vector<bool> freeze(m,true);for(int i:bath){int k=0;for(int u:t[i])k+=lock[u];freeze[i]=k>=3;}
 auto read=[&](string method){
  vector<byte_t> a(m);ifstream in(dir+"/"+method+".bin",ios::binary);
  assert(in.read((char*)a.data(),m));return a;};
 auto part=read("near");vector<unsigned short> mask(n);
 // Count exact additional copies of bath vertices and edges (full P2).
 auto evaluate=[&](string method){
  fill(mask.begin(),mask.end(),0);
  for(int i:bath){int r=part[i];for(int j:t[i])mask[j]|=1u<<r;}
  long long verts=0,edges=0;vector<int> tmp;
  vector<unsigned short> edge(n);int pairs[10][10]={};
  for(int j=0;j<n;j++)if(__builtin_popcount(mask[j])>=2){
   int r=__builtin_ctz(mask[j]);verts+=__builtin_popcount(mask[j])-1;
   for(int a=r+1;a<10;a++)if(mask[j]&(1u<<a))pairs[r][a]++;
   tmp.clear();for(int k=off[j];k<off[j+1];k++){
    int i=star[k];for(int x:t[i])if(x>j&&__builtin_popcount(mask[x])>=2){
     if(!edge[x])tmp.push_back(x);edge[x]|=1u<<part[i];}}
   for(int u:tmp){edges+=__builtin_popcount(edge[u])-1;edge[u]=0;}
  }
  cout<<method<<" "<<verts<<" "<<edges<<endl;
  if(method=="opt"){
   ofstream out(dir+"/halo_opt.txt");for(auto& row:pairs){for(int v:row)out<<v<<" ";out<<"\n";}}
  return verts;
 };
 ofstream log(dir+"/optimizer.log");
 auto near=evaluate("near");part=read("tol");auto tol=evaluate("tol");
 string start=near<=tol?"near":"tol";
 part=read("morton");evaluate("morton");part=read("hybrid");evaluate("hybrid");
 part=read(start);log<<"start "<<start<<endl;
 array<int,10> load={};for(int r:part)load[r]++;
 assert(*max_element(load.begin(),load.end())<=cap);
 vector<array<unsigned short,10>> hits(n);for(int i:bath)for(int u:t[i])hits[u][part[i]]++;
 vector<int> patch,affected;vector<int> num(n);vector<unsigned short> present(n);
 for(int j=0;j<n;j++)for(int r=0;r<10;r++)if(hits[j][r])present[j]|=1u<<r;
 long long gain=0;
 for(int pass=0;pass<6;pass++){
  int moved=0;long long before=gain;
  for(int q=0;q<n;q++){
   int u=(pass%2?n-1-q:q);if(__builtin_popcount(present[u])<2)continue;
   unsigned srcs=present[u];
   while(srcs){
    int r=__builtin_ctz(srcs);srcs&=srcs-1;
    patch.clear();affected.clear();unsigned dests=0;bool ok=true;
    for(int k=off[u];k<off[u+1];k++)if(part[star[k]]==r){
     int i=star[k];if(freeze[i]){ok=false;break;}patch.push_back(i);
     for(int p:t[i])if(num[p]++==0)affected.push_back(p);
    }
    int best=0,win=-1;
    if(ok&&!patch.empty()){
     // A destination must own a tetrahedron sharing a face with this patch.
     for(int i:patch)for(int k=off[u];k<off[u+1];k++){
      int j=star[k],s=part[j];if(s==r||(dests&(1u<<s))||load[s]+int(patch.size())>cap)continue;
      int common=0;for(int a:t[i])for(int b:t[j])common+=a==b;if(common==3)dests|=1u<<s;
     }
     while(dests){
      int d=__builtin_ctz(dests);dests&=dests-1;int dv=0;
      for(int p:affected)dv+=(hits[p][d]==0)-(hits[p][r]==num[p]);
      if(dv<best){best=dv;win=d;}
     }
    }
    if(win>=0){
     gain-=best;moved+=patch.size();load[r]-=patch.size();load[win]+=patch.size();
     for(int i:patch)part[i]=win;
     for(int p:affected){
      hits[p][r]-=num[p];hits[p][win]+=num[p];
      if(!hits[p][r])present[p]&=~(1u<<r);present[p]|=1u<<win;
     }
    }
    for(int p:affected)num[p]=0;
   }
  }
  log<<pass<<" moved "<<moved<<" saved "<<gain-before<<endl;
  if(!moved)break;
 }
 assert(*max_element(load.begin(),load.end())<=cap);
 auto initial=read(start);for(int i=0;i<m;i++)if(freeze[i])assert(initial[i]==part[i]);
 assert(evaluate("opt")==min(tol,near)-gain);
 ofstream out(dir+"/opt.bin",ios::binary);out.write((char*)part.data(),m);out.close();assert(out);
}
