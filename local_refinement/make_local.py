# SPDX-License-Identifier: Apache-2.0
from pathlib import Path
import shlex,subprocess
here=Path.cwd()
src=(here/'../../emi-split-20261220/field').resolve()
build=src/'_build'
assert subprocess.check_output(['git','rev-parse','--short','HEAD'],cwd=src,text=True).strip().startswith('f5055d9db')
s=(src/'physics/emi.cc').read_text()
needle='  if (param_globals::emi_balance_bath && !explicit_partition)'
assert s.count(needle)==1
source=s.replace(needle,r'''  // Local offline experiment only: one byte per element in reference order.
  if (const char* path = std::getenv("EMI_STUDY_MAP")) {
    const auto& ids = mesh.get_numbering(SF::NBR_ELEM_REF);
    auto fail = [&]() {fprintf(stderr,"Rank %d: invalid study map %s\n",rank,path);MPI_Abort(comm,8);};
    if (size!=10 || ids.size()!=part.size() || part.size()==0 || move) fail();
    FILE* file=fopen(path,"rb");
    if (!file || fseek(file,0,SEEK_END) || ftell(file)!=long(mesh.g_numelem)) fail();
    std::vector<unsigned char> owners(part.size());
    if(fseek(file,long(ids[0]),SEEK_SET) || fread(owners.data(),1,owners.size(),file)!=owners.size())fail();
    fclose(file);
    for(size_t i=0;i<part.size();++i){
      if(ids[i]!=ids[0]+mesh_int_t(i) || owners[i]>=10 ||
        ((intra_tags.count(mesh.tag[i]) || on_membrane[i]) && owners[i]!=part[i])) fail();
      part[i]=owners[i];
    }
    if(!rank)fprintf(stderr,"Loaded local study mapping %s\n",path);
    return;
  }
'''+needle)
(here/'emi_local.cc').write_text(source)
cmds=subprocess.check_output(['ninja','-t','commands','bin/openCARP'],cwd=build,text=True).splitlines()
cc=shlex.split(next(c for c in cmds if c.endswith('physics/emi.cc') and ' -c ' in c))
cc=cc[:cc.index('-MD')]+['-c',str(here/'emi_local.cc'),'-o',str(here/'emi_local.o')]
subprocess.run(cc,cwd=build,check=True)
link=shlex.split(cmds[-1].split(' && ')[1])
assert link[link.index('-o')+1]=='bin/openCARP'
link[link.index('-o')+1]=str(here/'openCARP')
link.insert(link.index('physics/libphysics.a'),str(here/'emi_local.o'))
subprocess.run(link,cwd=build,check=True)
