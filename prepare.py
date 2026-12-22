# SPDX-License-Identifier: Apache-2.0
from run import *
def coarsen(m):
    base=here/m
    pilot=base/'pilot'
    assert (pilot/'READY').exists()
    work=base/'prep';out=base/'meshes'
    out.mkdir(exist_ok=True);work.mkdir(exist_ok=True)
    src=meshes[m];sp=os.environ['SP'];tools=here/'h10'
    def stage(key,args):
        ok=work/(key+'.ok')
        if ok.exists():return
        assert shutil.disk_usage('.').free>3.5*2**30
        print(time.strftime('%T'),m,key,flush=True)
        with (work/(key+'.log')).open('w') as f:
            subprocess.run(args,cwd=work,stdout=f,stderr=subprocess.STDOUT,check=True)
        ok.touch()
    stage('order',[sp,'-u',tools/'order.py',src])
    stage('indicator',[sp,'-u',tools/'indicator.py','--source',src,'--pilot',pilot,'--out',work/'scores.npz'])
    stage('mark',[sp,'-u',tools/'mark.py',src,work/'scores.npz','10','0.1',work/'ranked'])
    stage('collapse',[tools/'collapse',src,out/'H10'])
    for ext in ['intra','extra']:shutil.copyfile(src.with_suffix('.'+ext),out/('H10.'+ext))
    with (out/'H10.elem').open() as f:n=int(f.readline())
    with (out/'H10.lon').open('wb') as f:
        f.write(b'1\n')
        for q in range(0,n,100000):f.write(b'1 0 0\n'*min(n-q,100000))
    stage('audit',[sp,'-u',tools/'audit.py',out,src,'H10'])
    print(time.strftime('%T'),m,n,'tetrahedra, geometry checks passed',flush=True)
if __name__=='__main__':
    for m in sys.argv[1:]:coarsen(m)
