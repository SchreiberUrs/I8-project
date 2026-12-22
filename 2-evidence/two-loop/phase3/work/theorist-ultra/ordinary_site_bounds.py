"""Uniform site count from crossed multiplicities in every permissible O(n-4) harmonic section."""
from five_ray_ward_sites import *
import os
if os.getenv('I8_FLINT_PATH'):sys.path.insert(0,os.environ['I8_FLINT_PATH'])
ref=ROOT.parent.parent/'loop'/'two-loop-A'/'work'
sys.path.insert(0,str(ref))
from A0022_orthogonal import crossed,partitions_box,schur
from math import comb
def run(save):
    rows=[];old=json.loads((ref/'A0022-orthogonal.json').read_bytes())['rows']
    for n in range(4,10):
        s=n-4;h=[comb(s+i-1,i) if s else int(not i) for i in range(8+s+4)]
        orig={tuple(a):c for a,_,c in old[str(n)]['fibre_branches']};out=[]
        for b in partitions_box(s,8):
            if sum(b)%2 or len(b)+sum(i>=2 for i in b)>s:continue
            dim=schur(b,h,True,0);size=crossed(n,(12,12)+b)
            if b in orig:assert size==orig[b]
            if size:out.append((b,dim,size,(size+dim-1)//dim))
        N=max(x[2] for x in out);lower=max(x[3] for x in out)
        print(n,len(out),N,lower,[x[0] for x in out if x[2]==N],flush=True)
        rows.append(dict(n=n,ordinary_sites_sufficient=N,necessary_for_full_sections=lower,shapes=out))
    z=dict(input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),ref/'A0022_orthogonal.py',ref/'A0022-orthogonal.json')},rows=rows)
    if save:(ROOT/'ordinary-site-bounds.json').write_text(json.dumps(z,indent=2)+'\n',encoding='ascii')
if __name__=='__main__':run('--save' in sys.argv)
