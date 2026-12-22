"""Extreme 4+5 one-hard triple walls: two soft holes, on-shell leading relation Xa+Xb=0."""
from B6_triple_wall import np,Path,combinations,Counter
from B6_ordinary_check import decode
from B6_unit_3321 import sgn
from functools import cache
@cache
def words(r,c):
    W=Path(__file__).parent;out=Counter()
    data=np.load(W/f'B6-3321-r{r}-c{c}.npy')
    if not len(data):return {}
    k,v=data.T;inv=np.array([1,0,3,2]);pc=np.array([i.bit_count() for i in range(256)])
    fs=[[inv[(k>>(8*f+2*j))&3] for j in range(4)] for f in range(4)]
    sg=sum((3+j+f)*pc[fs[f][j]] for j in range(4) for f in range(4))
    # Decode raw directly into the eight single-flavour words: the
    # leg-to-paired-flavour permutation in decode() cancels the inverse
    # shuffle into flavour-major order. Only the within-pair inversions remain.
    sg+=sum((fs[f][j]>>1)*(fs[f][h]&1) for f in range(4) for j in range(4) for h in range(j+1,4))
    ids=[np.stack([(fs[f][j]>>a)&1 for j in range(4)]) for f in range(4) for a in range(2)]
    mask=np.logical_and.reduce([np.sum(m,axis=0)==3 for m in ids]);hh=[np.argmin(m,axis=0) for m in ids]
    sg+=sum(hh)
    df=np.stack([sum(h==j for h in hh) for j in range(4)],axis=1)
    # NumPy summation of Boolean arrays using Python add loses multiplicity;
    # convert explicitly before accumulating the histogram.
    df=np.stack([np.sum(np.stack([h==j for h in hh]),axis=0) for j in range(4)],axis=1)
    for d,w in zip(df[mask],(v*(1-2*(sg&1)))[mask]):out[tuple(map(int,d))]+=int(w)
    return {p:v for p,v in out.items() if v}
def run():
    for r in range(2):
        rec={}
        for c in range(6):
            z=words(r,c);res=[]
            for a,b in combinations(range(4),2):
                val=sum(v*(-1)**p[b] for p,v in z.items() if p[a]+p[b]==8)
                if val:res.append(((a,b),val))
            rec[c]=res
        print(r,rec,flush=True)
if __name__=='__main__':run()


