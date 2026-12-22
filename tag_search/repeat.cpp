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
// SPDX-FileCopyrightText: Copyright (c) NumeriCor GmbH
// SPDX-License-Identifier: Apache-2.0

      SCOTCH_Dgraph dual, quotient;
      SCOTCH_Dmesh  dmesh;

      SCOTCH_dgraphInit (&dual,     comm);
      SCOTCH_dgraphInit (&quotient, comm);
      SCOTCH_dmeshInit  (&dmesh,    comm);
      hashmap::unordered_map<mesh_int_t, mesh_int_t> continuous_tags;
      int tags_count = 0;
      for (int i = 0; i < unique_tags.size(); i++) {
        int tag = unique_tags[i];
        int cellnumber = ((tag - 100 - (tag & 1)) / 2); // use .intra / .extra ?

        int index = continuous_tags.at(cellnumber, -1);
        if (index == -1) {
          continuous_tags[cellnumber] = tags_count;
          tags_count += 1;
        }
      }

      auto& eelmloctab = mesh.con;
      t1 = MPI_Wtime();
      if (SCOTCH_dmeshBuildAdm (
        &dmesh,
        0, // baseval
        mesh.l_numelem, // velmlocnbr
        (SCOTCH_Num*) mesh.dsp.data(), // velmloctab
        4 * mesh.l_numelem, // eelmlocnbr (4 * velmlocnbr)
        eelmloctab.data(),  // (edgearray)
        mesh.g_numelem      // glbelmnbr
      ) != 0)  { log_msg(0,5,0, "\nerror: fail to build SCOTCH_dmesh"); EXIT(1); }
      t2 = MPI_Wtime();
      if(verb==10) log_msg(NULL, 0, 0, "Mesh done in %f sec.", float(t2 - t1));

      t1 = MPI_Wtime();
      if (SCOTCH_dmeshDgraphDual(&dmesh, &dual, 3) != 0) { log_msg(0,5,0, "\nerror: fail to build SCOTCH_dmesh"); EXIT(1); }
      // if (SCOTCH_dgraphCheck(&dual) != 0)                { log_msg(0,5,0, "\nerror: check dual"); EXIT(1); }
      if (SCOTCH_dgraphGhst (&dual) != 0)                { log_msg(0,5,0, "\nerror: ghst"); EXIT(1); }

      SCOTCH_Num vertlocnbr, vertgstnbr;
      SCOTCH_dgraphData (&dual, NULL, NULL, &vertlocnbr, NULL, &vertgstnbr, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL);
      t2 = MPI_Wtime();
      if(verb==10) log_msg(NULL, 0, 0, "Dual done in %f sec.", float(t2 - t1));

      SF::vector<SCOTCH_Num> partloctab (vertgstnbr);
      for(int i = 0; i < mesh.l_numelem; i++) {
        int t = tag[i];
        int cellnumber = ((t - 100 - (t & 1)) /2);
        partloctab[i] = continuous_tags.at(cellnumber, -1);
      }

      if (SCOTCH_dgraphQuotient (&dual, tags_count, partloctab.data(), &quotient) != 0) { log_msg(0,5,0, "\nerror: quotient build"); EXIT(1); }
      // if (SCOTCH_dgraphCheck(&quotient) != 0)           { log_msg(0,5,0, "\nerror: check quotient"); EXIT(1); }

      SCOTCH_Num quotlocnbr;
      SCOTCH_dgraphSize(&quotient, NULL, &quotlocnbr, NULL, NULL);

ofstream trials;
      if(!rank)trials.open(argv[2]);
      for(int rep=0;rep<96;++rep){
        if(rep){SCOTCH_randomSeed(1000+rep); SCOTCH_randomReset();}
      SCOTCH_Strat      strat;
      SCOTCH_stratInit(&strat);

      double tol = 0.005;
      SCOTCH_Num stratval = 0;
      stratval |= SCOTCH_STRATQUALITY;

      SF::vector<SCOTCH_Num> quotpartloctab(quotlocnbr);
      SF::vector<mesh_int_t> quotpartglbtab(tags_count, -1);

      SCOTCH_Num npart = size;
      if (SCOTCH_stratDgraphMapBuild (&strat, stratval, size, npart, tol) != 0)     { log_msg(0,5,0, "error: scotch strat build\n"); EXIT(1); }
      if (SCOTCH_dgraphPart (&quotient, npart, &strat, quotpartloctab.data()) != 0) { log_msg(0,5,0, "error: partitioning\n"); EXIT(1); }

      make_global(quotpartloctab, quotpartglbtab, comm);


      if(!rank){for(int v:quotpartglbtab)trials<<v<<" ";trials<<endl;assert(trials);}
      SCOTCH_stratExit(&strat);
      }

      SCOTCH_dmeshExit(&dmesh);SCOTCH_dgraphExit(&quotient);SCOTCH_dgraphExit(&dual);
      MPI_Finalize();
}
