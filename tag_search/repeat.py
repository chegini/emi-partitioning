# SPDX-License-Identifier: Apache-2.0
from pathlib import Path
src=Path('../pt-scotch')
s=(src/'generate.cpp').read_text()
x=(src/'pt-scotch.inc').read_text()
a=x.index('      SCOTCH_Strat      strat;')
b=x.index('      for(SCOTCH_Num i = 0; i < part.size(); i++)')
body=x[a:b]
loop='''ofstream trials;
      if(!rank)trials.open(argv[2]);
      for(int rep=0;rep<96;++rep){
        if(rep){SCOTCH_randomSeed(1000+rep); SCOTCH_randomReset();}
''' + body + '''
      if(!rank){for(int v:quotpartglbtab)trials<<v<<" ";trials<<endl;assert(trials);}
      SCOTCH_stratExit(&strat);
      }
'''
p=s[:s.index(' #include "pt-scotch.inc"')]+x[:a]+loop+'''
      SCOTCH_dmeshExit(&dmesh);SCOTCH_dgraphExit(&quotient);SCOTCH_dgraphExit(&dual);
      MPI_Finalize();
}
'''
Path('repeat.cpp').write_text(p)
