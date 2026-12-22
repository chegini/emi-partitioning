// SPDX-License-Identifier: Apache-2.0
#include <array>
#include <algorithm>
#include <vector>
#include <string>
#include <cassert>
#include <cstdio>
#include <fstream>
#include <iostream>
using namespace std;
int main(int argc,char**argv){
 assert(argc==3);
 string base=argv[1],out=argv[2];
 vector<int> tags(65536,-1),owner(65536,-1),cnt(65536);
 int count,x,nn=0;
 for(int k=0;k<2;k++){
  ifstream f(base+(k?".intra":".extra"));assert(f>>count);nn+=count;
  for(int j=0;j<count;j++){assert(f>>x);assert(tags.at(x)==-1);tags[x]=k;}
  assert(!(f>>x));
 }
 ifstream pf(base+".part");assert(pf>>count&&count==2*nn);
 for(int j=0;j<nn;j++){
  int r;assert(pf>>x>>r&&tags.at(x)>=0&&owner.at(x)<0&&r>=0&&r<10);
  owner[x]=r;
 }
 assert(!(pf>>x));
 int points;ifstream pts(base+".pts");assert(pts>>points);
 vector<unsigned short> mask(points);
 FILE*f=fopen((base+".elem").c_str(),"r");assert(f&&fscanf(f,"%d",&count)==1);
 int loads[10]={};
 for(int j=0;j<count;j++){
  int v[4];assert(fscanf(f," Tt %d%d%d%d%d",v,v+1,v+2,v+3,&x)==5);
  int r=owner.at(x);assert(r>=0);loads[r]++;cnt[x]++;
  if(!tags[x])for(int i:v)mask.at(i)|=1u<<r;
 }
 char c;assert(fscanf(f," %c",&c)==EOF);fclose(f);
 ofstream table(out+"/weights.csv");table<<"tag,tets,rank\n";
 for(int i=0;i<65536;i++)if(tags[i]>=0){assert(cnt[i]>0);table<<i<<","<<cnt[i]<<","<<owner[i]<<"\n";}
 ofstream h(out+"/halo_external.txt");int copy[10][10]={};
 for(unsigned m:mask)if(m){int o=__builtin_ctz(m);for(int i=o+1;i<10;i++)if(m&(1u<<i))++copy[o][i];}
 for(auto&r:copy){for(int v:r)h<<v<<" ";h<<"\n";}
 cout<<base<<" loads";for(int n:loads){assert(n>0);cout<<" "<<n;}cout<<endl;
}
