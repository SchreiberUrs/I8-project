"""Middle angular-four rank from symmetric chiral detector squares."""
from functools import cache
from itertools import combinations
from pathlib import Path
import json,random
import numpy as np
from seven_gram_two_triples import P,fixture,OrbitValues
from seven_gram_crossed_cartan import pm,exterior_row,reduce
from seven_fiveplane_boundary import det
from geometric_trace_map import rr


def indexed(cols):
    sign=np.ones(len(cols[0]),dtype=np.int16)
    for i,j in combinations(range(len(cols)),2):sign*=np.sign(cols[j]-cols[i])
    return ((1<<np.array(cols)).sum(axis=0),sign)


@cache
def base_indices(a,b,c,s):
    x,y,z=pm[:,a],pm[:,b],pm[:,c]
    return indexed((2*x,2*x+1,2*y,2*y+1,2*z+s))


def covariant(Z):
    minor=exterior_row(Z[:5])
    def leg(a,b,s):
        idx,sign=base_indices(a,b,4,s)
        return minor[idx]*sign
    out=[]
    for a,b in ((2,3),(0,2)):
        out.append((leg(0,1,0)*leg(a,b,1)-leg(0,1,1)*leg(a,b,0))%P)
    return np.array(out,dtype=np.int16)


def perm_indices():
    # Encode the label order in base 7 to vectorize permutation composition.
    code=7**np.arange(7,dtype=np.int64)
    lookup=np.zeros(7**7,dtype=np.int16)
    lookup[pm@code]=np.arange(len(pm))
    return lambda seq:lookup[pm[:,seq]@code]


def run():
    root=Path(__file__).parent
    prior=json.loads((root/'seven-gram-crossed-cartan.json').read_text())
    seeds=prior['seeds'][:85]
    data=[fixture(seed,True) for seed in seeds]
    C=np.stack([covariant(v[3]) for v in data],axis=1)
    tab=OrbitValues(*map(np.array,zip(*(v[:2] for v in data))))
    perms=perm_indices()
    rng=random.Random(680734)
    cols=[];patterns=[];basis={}
    for trial in range(3000):
        a,b=rng.randrange(2),rng.randrange(2)
        seq=rng.sample(range(7),7);w=rng.choices(range(21),k=2)
        v=C[a].astype(np.int64)*C[b][:,perms(seq)]%P
        for i in w:v=v*tab.M[i]%P
        val=v.sum(axis=1)%P
        if reduce(val,basis):
            patterns.append((a,b,seq,w));cols.append(val)
            if len(cols)%15==0:print('rank',len(cols),'trial',trial,flush=True)
        if len(cols)==74:break
    mat=np.array(cols).T
    _,ix,rows=rr(mat,P)
    minor=det(mat[rows][:,ix])
    assert minor
    print('middle angular-four rank',len(ix),'minor',minor,flush=True)
    (root/'seven-gram-symmetric-cartan.json').write_text(json.dumps(dict(
        seeds=seeds,patterns=patterns,matrix=mat.tolist(),rows=list(map(int,rows)),cols=list(map(int,ix)),
        trials=trial+1,minor=int(minor))))


if __name__=='__main__':
    run()
