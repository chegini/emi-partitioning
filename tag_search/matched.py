# SPDX-License-Identifier: Apache-2.0
from pathlib import Path
s=Path('search.cpp').read_text()
s=s.replace('if(argc>3)cap=stoi(argv[3]);','''int lower=*min_element(init.begin(),init.end());
 if(dir=="rizzo")cap=105LL*m/1000;
 auto ss=[&](const A& load){long long z=0;for(int a:load){long long x=10LL*a-m;z+=x*x;}return z;};
 auto ssmax=ss(init);''').replace('string output=dir+(argc>4?"/"+string(argv[4]):"/new");','string output="matched/"+dir;').replace('if(hi>cap||*min_element(load.begin(),load.end())==0','if(hi>cap||*min_element(load.begin(),load.end())<lower||ss(load)>ssmax').replace('max(0.,double(v-cap)*n/m);return x*(.65+x);','max(0.,double(max(v-cap,lower-v))*n/m);double y=double(v-.1*m)*n/m;return x*(.65+x)+0.01*y*y;')
Path('match.cpp').write_text(s)
