// SPDX-License-Identifier: Apache-2.0
// Standalone I/O adapter for openCARP 7266e85ff, physics/emi.cc
#include <mpi.h>
#include <ptscotch.h>
#include <vector>
#include <algorithm>
#include <cassert>
#include <cstdio>
#include <string>
#include <unordered_map>
#include <fstream>
#include <iostream>
using namespace std;
using mesh_int_t=int;
static_assert(sizeof(SCOTCH_Num)==sizeof(int));
namespace SF{using std::vector;}
namespace hashmap {
template<class K,class V>struct unordered_map : std::unordered_map<K,V>{
 V at(K k,V missing){auto it=this->find(k);return it==this->end()?missing:it->second;}
};}
#define EXIT(i) MPI_Abort(MPI_COMM_WORLD,i)
#define log_msg(a,b,c,...) fprintf(stderr,__VA_ARGS__)
struct Mesh{int l_numelem,g_numelem;vector<int>dsp,con;};
void make_global(vector<int>&in,vector<int>&out,MPI_Comm comm){
 int size,n=in.size();MPI_Comm_size(comm,&size);
 vector<int>count(size),off(size);
 MPI_Allgather(&n,1,MPI_INT,count.data(),1,MPI_INT,comm);
 for(int i=1;i<size;i++)off[i]=off[i-1]+count[i-1];
 assert(out.size()==off.back()+count.back());
 MPI_Allgatherv(in.data(),n,MPI_INT,out.data(),count.data(),off.data(),MPI_INT,comm);
}
int main(int argc,char**argv){
 MPI_Init(&argc,&argv);MPI_Comm comm=MPI_COMM_WORLD;
 int rank,size;MPI_Comm_rank(comm,&rank);MPI_Comm_size(comm,&size);
 assert(argc==3&&size==10);string file=argv[1];
 vector<int> unique_tags;
 for(string suffix:{".intra",".extra"}){
   ifstream f(file+suffix);int n,x;assert(f>>n);
   for(int i=0;i<n;++i){assert(f>>x); unique_tags.push_back(x);}
   assert(!(f>>x));
 }
 sort(unique_tags.begin(),unique_tags.end());
 assert(adjacent_find(unique_tags.begin(),unique_tags.end())==unique_tags.end());
 Mesh mesh;FILE* f=nullptr; int points=0;
 if(!rank){f=fopen((file+".elem").c_str(),"r");assert(f&&fscanf(f,"%d",&mesh.g_numelem)==1);
  ifstream pts(file+".pts"); assert(pts>>points);}
 MPI_Bcast(&mesh.g_numelem,1,MPI_INT,0,comm);
 MPI_Bcast(&points,1,MPI_INT,0,comm);
 const int total=mesh.g_numelem;
 auto local=[&](int r){return total/size+(r<total%size);};
 mesh.l_numelem=local(rank);
 vector<int> tag(local(rank)),part(local(rank),-1);
 mesh.con.resize(4*local(rank));mesh.dsp.resize(local(rank)+1);
 for(int i=0;i<=local(rank);++i)mesh.dsp[i]=4*i;
 if(!rank){
  for(int r=0;r<size;r++){
   vector<int> v(4*local(r)),tags(local(r));
   for(int i=0;i<local(r);i++){
    int* b=v.data()+4*i;
    assert(fscanf(f," Tt %d%d%d%d%d",b,b+1,b+2,b+3,&tags[i])==5);
    for(int j=0;j<4;j++)assert(b[j]>=0&&b[j]<points);
    assert(binary_search(unique_tags.begin(),unique_tags.end(),tags[i]));
   }
   if(!r){mesh.con.swap(v);tag.swap(tags);}else{
    MPI_Send(v.data(),v.size(),MPI_INT,r,1,comm);MPI_Send(tags.data(),tags.size(),MPI_INT,r,2,comm);}
  }
  char extra;assert(fscanf(f," %c",&extra)==EOF);fclose(f);
 }else{
  MPI_Recv(mesh.con.data(),mesh.con.size(),MPI_INT,0,1,comm,MPI_STATUS_IGNORE);
  MPI_Recv(tag.data(),tag.size(),MPI_INT,0,2,comm,MPI_STATUS_IGNORE);
 }
 double t1,t2;int verb=10;
 if(const char* seed=getenv("PEPE_SEED")){SCOTCH_randomSeed(atoi(seed));SCOTCH_randomReset();}
 #include "pt-scotch.inc"
 vector<int> counts(size),glb(size);
 for(int i=0;i<local(rank);++i){assert(part[i]>=0&&part[i]<size);counts[part[i]]++;}
 MPI_Reduce(counts.data(),glb.data(),size,MPI_INT,MPI_SUM,0,comm);
 if(!rank){
  ofstream out(argv[2]);assert(out);
  out<<2*unique_tags.size()<<"\n";
  for(int t:unique_tags){int idx=continuous_tags.at((t-100-(t&1))/2,-1);assert(idx>=0);out<<t<<"\n"<<quotpartglbtab.at(idx)<<"\n";}
  out.close();assert(out);
  cout<<file<<" groups "<<tags_count<<" loads";for(int n:glb)cout<<" "<<n;cout<<endl;
 }
 MPI_Finalize();
}
