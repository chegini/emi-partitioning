// SPDX-License-Identifier: Apache-2.0
#include <algorithm>
#include <vector>
#include <cassert>
#include <cstdio>
#include <fstream>
#include <map>
#include <iostream>
using namespace std;
int main(int argc,char**argv){
 string file=argv[1],dir=argv[2];int n,m,N;
 ifstream pf(file+".pts");assert(pf>>n);
 vector<int> group(65536,-1),kind(65536,-1);map<int,int> idx;
 for(int k:{0,1}){ifstream g(file+(k?".intra":".extra"));int z;assert(g>>z);
 for(int j=0,x;j<z;j++){assert(g>>x);assert(kind.at(x)<0);kind[x]=k;idx[x/2]=0;}}
 N=0;for(auto& i:idx)i.second=N++;
 assert(N<65535);
 ifstream part(file+".part");int z;assert(part>>z);vector<int> ext(N,-1),w(N);
 ofstream tags(dir+"/tags");for(int i=0,x,r;i<z/2;i++){assert(part>>x>>r);assert(kind[x]>=0);group[x]=idx.at(x/2);int& a=ext[group[x]];assert(a<0||a==r);a=r;tags<<x<<" "<<group[x]<<"\n";}
 FILE*f=fopen((file+".elem").c_str(),"r");assert(f&&fscanf(f,"%d",&m)==1);
 vector<vector<unsigned short>> inc(n);
 vector<unsigned short> ids(m);
 for(int i=0;i<m;i++){
  int v[4],tag;assert(fscanf(f," Tt %d%d%d%d%d",v,v+1,v+2,v+3,&tag)==5);
  int g=group[tag];assert(g>=0);ids[i]=g;w[g]++;
  if(kind[tag]==0)for(int j:v){auto& a=inc[j];if(find(a.begin(),a.end(),g)==a.end())a.push_back(g);}
 }
 fclose(f);ofstream out(dir+"/ids",ios::binary);out.write((char*)ids.data(),m*2);out.close();assert(out);
 map<vector<unsigned short>,int> nets;
 for(auto& a:inc)if(a.size()>1){sort(a.begin(),a.end());nets[a]++;}
 ofstream h(dir+"/graph");h<<N<<" "<<m<<" "<<nets.size()<<"\n";
 for(int i=0;i<N;i++)h<<w[i]<<" "<<ext[i]<<"\n";
 for(auto& [a,c]:nets){h<<a.size()<<" "<<c;for(int u:a)h<<" "<<u;h<<"\n";}
 cout<<dir<<" "<<N<<" groups "<<nets.size()<<" nets "<<m<<" tets\n";
}
