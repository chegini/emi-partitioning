# SPDX-License-Identifier: Apache-2.0
from run import *
for m in ['pepe','rizzo','robin','kermit','gonzo','animal','rmtest']:
    print(time.strftime('%T'),m,flush=True)
    s=subprocess.check_output([here/'geometry_halo',meshes[m],here/m/'halo'],text=True)
    assert s.strip()==(here/m/'geometry.txt').read_text().strip()
    for part in ['tag','morton']:
        arr=np.loadtxt(here/m/('halo_'+part+'.txt'))
        assert arr.sum()==int(re.search(part+r' .*?extra_vertex_copies (\d+)',s)[1])
