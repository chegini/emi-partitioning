# SPDX-License-Identifier: Apache-2.0
from pathlib import Path
src=Path('../halo.cpp').read_text().split(' if(!me)cout<<"mesh,block')[0]
Path('halo3.cpp').write_text(src.replace('blocks=11','blocks=12')+r'''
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
''')
