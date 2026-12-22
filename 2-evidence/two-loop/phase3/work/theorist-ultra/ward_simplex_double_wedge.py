"""Intersect the two surviving wedge conditions on the six-flavour top representation."""
from ward_simplex_wedge_glue import *

def double(glue,d1,d2,chi):
    outer=[m for m in range(64) if m.bit_count()==d2]
    inner=[m for m in range(64) if m.bit_count()==d1]
    spaces={m:glue.single(d1,chi^m) for m in outer}
    cut=np.cumsum([0]+[spaces[m][2] for m in outer])
    width=int(cut[-1])
    if not width or d2==6:return width,width
    pos={m:slice(cut[i],cut[i+1]) for i,m in enumerate(outer)}
    blocks=[]
    for larger in range(64):
        if larger.bit_count()!=d2+1:continue
        for inside in inner:
            block=np.zeros((min(width+8,455),width),np.int64)
            for i in range(6):
                if not larger>>i&1:continue
                m=larger^(1<<i)
                sign=(-1)**(m&((1<<i)-1)).bit_count()
                block[:,pos[m]]=sign*spaces[m][0][inside][:len(block),:]
            blocks.append(block%glue.p)
    return width,width-int(nmod_mat(np.vstack(blocks).tolist(),glue.p).rank())

def main(p,save):
    glue=WedgeGlue(p)
    rows=[]
    for d1,d2 in ((5,5),(5,6),(6,6)):
        result=[double(glue,d1,d2,(1<<k)-1) for k in range(7)]
        rows.append([d1,d2,result]);print(d1,d2,result,flush=True)
    receipt=dict(prime=p,degree_pairs_and_width_kernel=rows,
                 source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                 wedge_sha256=hashlib.sha256((ROOT/'ward_simplex_wedge_glue.py').read_bytes()).hexdigest())
    if save:(ROOT/f'ward-simplex-double-wedge-{p}.json').write_text(json.dumps(receipt,indent=2)+'\n',encoding='ascii')
if __name__=='__main__':main(int(sys.argv[1]),'--save' in sys.argv)

