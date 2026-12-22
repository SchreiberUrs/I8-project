"""Extremal orthogonal label weights and the simultaneous primitive pair constraints on cubic four-plane coefficients."""
from gale_cubic_labels import *
from itertools import product
from math import comb
def weights(mu):
    for d in product(range(mu[-1],mu[0]+1),repeat=len(mu)):
        if sum(d)!=sum(mu):continue
        a=sorted(d,reverse=True)
        if all(sum(a[:k])<=sum(mu[:k]) for k in range(1,len(mu))):yield d
def closed_block(x,y):
    n=x+y;link={(i,j):({0,1,2} if (i<x)!=(j<x) else {0}) for i in range(n) for j in range(n) if i!=j}
    while True:
        post={(i,j):t|{a^b for k in range(n) if k not in (i,j) for a in link[i,k] for b in link[k,j]} for (i,j),t in link.items()}
        if post==link:break
        link=post
    assert all(v==set(range(4)) for v in link.values());return (2*n)**2-1
def run(save):
    src=ROOT/'gale-cubic-labels.json';rows=json.loads(src.read_bytes())['rows'];by={tuple(r['mu']):r for r in rows if r['n']==9}
    records=[]
    for highest in ((5,2),(4,4),(4,3),(4,2)):
        hits=[(mu,d) for mu in by for d in weights(mu) if (d[0]-d[-1],d[1]-d[-2])==highest]
        if highest in ((5,2),(4,4)):
            assert len(hits)==1 and hits[0][0]==hits[0][1] and any(a[2] for a in by[hits[0][0]]['evaluations'])
        records.append([highest,hits])
    assert records[0][1][0][1][0]+records[0][1][0][1][-1]==9
    d=records[1][1][0][1];assert d==(6,6,2,2,2) and 8-d[0]==d[-1]
    lie=closed_block(2,3);assert lie==99 and 2*5==sum([8-x if i<2 else x for i,x in enumerate(d)])
    parts=[(k,10-k) for k in range(11)];assert sum((a+1)*(b+1) for a,b in parts)==comb(13,3)
    sphere=[((a+b)//2,(a-b)//2) for a,b in parts];assert all(u%2 for u,v in sphere)
    native=[sum(abs(a-b)<=2*l<=a+b for a,b in parts) for l in (2,4,6,8,10)];assert native==[5,9,0,0,0]
    data=dict(input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),src,ROOT/'gale_cubic_labels.py')},orthogonal_weights=records,converted_lie_dimension=lie,spin4_twice_spins=parts,spherical_rows=sphere,absolute_caps=[[list(records[i][1][0][0]),0] for i in (0,1)],native_caps=[[list(records[0][1][0][0]),[0]*5],[list(d),native]])
    if save:(ROOT/'cubic-extreme-labels.json').write_text(json.dumps(data,separators=(',',':'))+'\n',encoding='ascii')
    print(records[:2],lie,native,flush=True)
if __name__=='__main__':run('--save' in sys.argv)
