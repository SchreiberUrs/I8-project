"""A global positive, permutation-covariant extension with joint Ward closure relaxed."""
from functools import lru_cache
from itertools import combinations, permutations
from pathlib import Path
from random import Random
import gzip
import json
import numpy as np
from zipfile import ZipFile

HERE=Path(__file__).resolve().parent
PACK=HERE.parent/'certificates/order3-centered-separation/order3-centered-separation.zip'
unit=tuple(tuple(int(i==j) for i in range(5)) for j in range(5))
perm=np.array([a+(6,) for a in permutations(range(6))])
with ZipFile(PACK) as z:
    words=[list(map(int,line.split())) for line in z.read('sparse-graphs.txt').splitlines()][31:34]
assert all(6 not in word[8:] for word in words)
assert all(min(word.count(i) for i in range(6))>=1 and word.count(6)>=2 for word in words)

@lru_cache(100000)
def determinant(rows):
    if len(rows)==1:return rows[0][0]
    return sum((1 if j%2==0 else -1)*v*determinant(tuple(r[:j]+r[j+1:] for r in rows[1:]))
               for j,v in enumerate(rows[0]) if v)

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))

def sector(vectors, forms):
    # In all other polarization blocks the extension is defined to vanish.
    out=0
    for reverse in range(2):
        W,V=vectors[::1 if reverse==0 else -1]
        hw,xw=W; hv,xv=V
        for j,(hc,ac) in enumerate(forms):
            coupling=dot(xw,hc)*dot(xv,ac)-dot(xw,ac)*dot(xv,hc)
            if not coupling:continue
            neutral=forms[:j]+forms[j+1:]
            hh=[h for h,a in neutral]+[hw]
            factors={}
            for tag,hmark in enumerate((hc,hv)):
                table=np.zeros((6,7,7),dtype=object)
                for f,(h,a) in enumerate(neutral):
                    for u,v in combinations(range(7),2):
                        x=determinant((h,a,hh[u],hh[v],hmark))
                        table[f,u,v]=x;table[f,v,u]=-x
                factors[tag]=table
            for word,sg in zip(words,(1,-1,1)):
                values=np.ones(720,dtype=object)
                for i in range(6):
                    values*=factors[int(i>=4)][perm[:,i],perm[:,word[2*i]],perm[:,word[2*i+1]]]
                out+=(1 if reverse==0 else -1)*sg*coupling*int(sum(values))
    return out

def chart_check():
    with ZipFile(PACK) as z:
        obs=json.loads(z.read('cheap-parent-labels.json'))
        tab=json.loads(gzip.decompress(z.read('local-data.json.gz')))['parent']
    nonzero=[i for i,r in enumerate(tab) if r[31]-r[32]+r[33]]
    rng=Random(654)
    tests=sorted(rng.sample(nonzero,8)+rng.sample(sorted(set(range(len(obs)))-set(nonzero)),4))
    for i in tests:
        ns,h,a,w=obs[i]
        six=[(tuple(v)+(0,),tuple(x)+(0,)) for k,v,x in zip(ns,h,a) for _ in range(k)]
        W=(tuple(w)+(0,),unit[4])
        hp=unit[4]
        hm=tuple(-sum(v[k] for v,x in [W]+six)-hp[k] for k in range(5))
        vals=[]
        for axis in range(4):
            e=unit[axis]
            # rev=0 has positive-frequency vector, rev=1 negative-frequency vector.
            vals.append(sector([W,(hp,e)],six+[(hm,e)]))
            vals.append(sector([W,(hm,e[:4]+(hm[axis],))],six+[(hp,e)]))
        g=tab[i][31]-tab[i][32]+tab[i][33]
        assert vals==[-g,g]*4,(i,vals,g)
    return tests

def ward_check():
    rng=Random(6541711)
    h=[tuple(rng.randrange(-2,3) for _ in range(5)) for i in range(8)]
    h+=[tuple(-sum(v[k] for v in h) for k in range(5))]
    x=(h[0][1],-h[0][0],0,0,0)
    a=[tuple(rng.randrange(-2,3) for _ in range(5)) for _ in range(8)]
    forms=list(zip(h[1:],a))
    # q_{01} sends a form h wedge a to vol(e0,e1,h,a,-). In the
    # (one vector,eight forms) input all these actions follow the first odd leg.
    vals=[]
    for j,(hj,aj) in enumerate(forms):
        v=tuple(determinant((unit[0],unit[1],hj,aj,e)) for e in unit)
        assert dot(v,hj)==0
        vals.append(-sector([(h[0],x),(hj,v)], forms[:j]+forms[j+1:]))
    assert sum(vals)!=0
    return sum(vals),sum(vals)%1009

if __name__=='__main__':
    print('centered parents',chart_check(),flush=True)
    print('Ward variation on unrestricted conserved fixture',ward_check(),flush=True)
