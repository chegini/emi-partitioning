// SPDX-License-Identifier: Apache-2.0
#include <mpi.h>
#include <vector>
#include <fstream>
#include <iostream>
#include <string>
#include <cassert>
#include <algorithm>
using namespace std;
constexpr int N=10, reps=40, blocks=12;
struct Halo {
 vector<double> send[N],recv[N]; int rank;
 void setup(const string& path,int me){
  rank=me; ifstream f(path); assert(f);
  for(int i=0;i<N;i++)for(int j=0;j<N;j++){
   int count;f>>count;assert(f&&count>=0);
   if(i==me && count>0){send[j].resize(count);for(int k=0;k<count;k++)send[j][k]=k+0.125*i;}
   if(j==me && count>0)recv[i].resize(count,-1.);
  }
 }
 void once(){
   MPI_Request req[2*N];int n=0;
   for(int i=0;i<N;i++)if(recv[i].size())MPI_Irecv(recv[i].data(),recv[i].size(),MPI_DOUBLE,i,12,MPI_COMM_WORLD,&req[n++]);
   for(int i=0;i<N;i++)if(send[i].size())MPI_Isend(send[i].data(),send[i].size(),MPI_DOUBLE,i,12,MPI_COMM_WORLD,&req[n++]);
   MPI_Waitall(n,req,MPI_STATUSES_IGNORE);
 }
 double time_us(){
   MPI_Barrier(MPI_COMM_WORLD);
   double t=MPI_Wtime();
   for(int k=0;k<reps;k++)once();
   double dt=1.e6*(MPI_Wtime()-t)/reps,highest=0.;
   MPI_Reduce(&dt,&highest,1,MPI_DOUBLE,MPI_MAX,0,MPI_COMM_WORLD);
   return highest;
 }
 void validate(){
   for(int i=0;i<N;i++)for(int k=0;k<(int)recv[i].size();k++)assert(recv[i][k]==k+0.125*i);
 }
};
int main(int argc,char**argv){
 MPI_Init(&argc,&argv);int me,size;MPI_Comm_rank(MPI_COMM_WORLD,&me); MPI_Comm_size(MPI_COMM_WORLD,&size);assert(size==N);

 if(!me)cout<<"mesh,block,tag_us,morton_us,external_us"<<endl;
 for(int m=1;m<argc;m++){
   string path=argv[m];Halo h[3];
   h[0].setup("../"+path+"/halo_tag.txt",me);
   h[1].setup("../"+path+"/halo_morton.txt",me);
   h[2].setup(path+"/halo_external.txt",me);
   for(int k=0;k<10;k++)for(auto& x:h)x.once();
   for(int k=0;k<blocks;k++){
     double t[3];
     for(int j=0;j<3;j++){int r=(k+j)%3;t[r]=h[r].time_us();}
     if(!me)cout<<path<<","<<k<<","<<t[0]<<","<<t[1]<<","<<t[2]<<endl;
   }
   for(auto& x:h)x.validate();
 }
 MPI_Finalize();
}
