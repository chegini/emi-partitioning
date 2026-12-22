// SPDX-License-Identifier: Apache-2.0
#include <algorithm>
#include <cstdio>
#include <array>
#include <vector>
#include <cassert>
#include <fstream>
#include <iostream>
using namespace std;
struct Face {int a,b,c,g; bool operator<(const Face& o)const{
 if(a!=o.a)return a<o.a;if(b!=o.b)return b<o.b;if(c!=o.c)return c<o.c;return g<o.g;}
 bool same(const Face&f)const{return a==f.a&&b==f.b&&c==f.c;}};
int main(int argc,char**argv){
 for(int i=1;i<argc;i++){
 string d=argv[i],name;ifstream("../"+d+"/name")>>name;
 string root="../"+d+"/"+name;int t,n,a,g;
 vector<int> idx(65536,-1),kind(65536);
 ifstream tags("../"+d+"/tags");while(tags>>t>>g)idx.at(t)=g;
 ifstream intra(root+".intra");intra>>n;while(n--){intra>>t;kind.at(t)=1;}
 ifstream("../"+d+"/graph")>>n;
 vector<int> face(n),cell(n);
 FILE *f=fopen((root+".elem").c_str(),"r");assert(f&&fscanf(f,"%d",&a)==1);
 vector<Face> q;bool outer=(d=="rmtest");q.reserve((outer?4LL:3LL)*a);
 for(int j=0;j<a;j++){
 int v[4];assert(fscanf(f," Tt %d%d%d%d%d",v,v+1,v+2,v+3,&t)==5);
 if(!kind[t]&&!outer)continue;
 g=idx.at(t);if(kind[t])cell.at(g)++;else g=~g;sort(v,v+4);
 for(int k=0;k<4;k++)q.push_back({v[k==0],v[1+(k<=1)],v[2+(k<=2)],g});
 }
 fclose(f);sort(q.begin(),q.end());
 for(size_t j=0;j<q.size();j++){
 if(j+1<q.size()&&q[j].same(q[j+1])){
 if(q[j].g!=q[j+1].g&&(q[j].g>=0||q[j+1].g>=0)){for(int u:{q[j].g,q[j+1].g})face[u<0?~u:u]++;}j++;
 }else if(!outer)face[q[j].g]+=2;
 }
 ofstream o(d+".surf");int sum=0;for(int j=0;j<n;j++){o<<face[j]<<" "<<cell[j]<<"\n";sum+=face[j];}
 cout<<d<<" faces "<<sum<<endl;
 }}
