"""Independent computation of the longitudinal merger in a conserved exterior
basis. B supplies only the 41 source monomial patterns. Flags, prime, minor
evaluation and pair orientations are independent. All rank implications lift
from nonzero integer residues. One whole signed sum is also evaluated over Z.
"""
from itertools import permutations,combinations
from random import Random
from pathlib import Path
import json,time
import numpy as np
from A0006_benchmark import controls,memory
from physical_gravitino_cut import fmpz_mat
prime=1013
pairs=list(combinations(range(7),2));quads=list(combinations(range(7),4))
perm=list(permutations(range(7)))
def signed(seq):
    return (-1)**sum(a>b for a,b in combinations(seq,2))
def flags(legs,rows,count,seed):
    rng=Random(seed);out=[]
    for _ in range(count):
        m=[]
        for _ in range(rows):
            r=[rng.randrange(-33,34) for j in range(legs-1)];m.append(r+[-sum(r)])
        out.append(m)
    return out
def det(rows):
    return int(fmpz_mat(rows).det())
def area(r,i,j):return r[0][i]*r[1][j]-r[0][j]*r[1][i]
def bary(r,i,j):
    order=[k for k in range(8) if k not in (i,j)]
    return [[a[i]+a[j]]+[a[k] for k in order] for a in r]
def setting(frames):
    rays=[];weights=[];orientations=set()
    for r in frames:
        controls()
        for i,j in combinations(range(8),2):
            f=bary(r,i,j)
            # Interior product with the oriented fusion kernel in V8, in the
            # coordinates obtained by deleting the eighth conserved column.
            k=[int(a==i)-int(a==j) for a in range(7)]
            exterior=det([k]+[a[:7] for a in r])
            old=(-1)**(i+j)*det([a[:6] for a in f])
            assert abs(old)==abs(exterior)
            if old:orientations.add(old//exterior)
            weights.append(exterior*area(r,i,j));rays.append(f)
    assert len(orientations)==1
    return rays,weights,orientations.pop()
def minors(r):
    X=[area(r,i,j) for i,j in pairs]
    Q=[det([[a[i] for i in I] for a in r[:4]]) for I in quads]
    return X,Q
def action(subsets):
    ix={s:i for i,s in enumerate(subsets)};maps=[];sgn=[]
    for I in subsets:
        t=[tuple(p[i] for i in I) for p in perm]
        maps.append(np.array([ix[tuple(sorted(v))] for v in t],dtype=np.intp))
        sgn.append(np.array([signed(v) for v in t],dtype=np.int32))
    return maps,sgn
def tables(fr):
    X,Y=zip(*(minors(r) for r in fr))
    return np.array(X,dtype=np.int64).__mod__(prime).astype(np.int32),np.array(Y,dtype=np.int64).__mod__(prime).astype(np.int32)
def cols(fr,pats):
    X,Y=tables(fr);a,sa=action(pairs);b,sb=action(quads);out=np.empty((len(fr),len(pats)),dtype=np.int64)
    for k,(m,E) in enumerate(pats):
        controls();sg=sb[m].copy()
        for j in E:sg*=sa[j]
        for start in range(0,len(fr),24):
            xx=X[start:start+24];y=Y[start:start+24][:,b[m]].copy()
            # Reduce after every pair so signed 32-bit integer products stay exact.
            for j,l in zip(E[::2][:3],E[1::2]):
                y=(y*xx[:,a[j]]*xx[:,a[l]])%prime
            y*=xx[:,a[E[-1]]];out[start:start+24,k]=(y*sg).sum(axis=1,dtype=np.int64)%prime
    return out
def integer_word(r,pattern):
    X,Y=minors(r);m,E=pattern
    def eval_minor(I,p,tab,lookup):
        t=tuple(p[j] for j in I);return signed(t)*tab[lookup[tuple(sorted(t))]]
    qix={v:i for i,v in enumerate(quads)};pix={v:i for i,v in enumerate(pairs)}
    rr=0
    for p in perm:
        u=eval_minor(quads[m],p,Y,qix)
        for e in E:u*=eval_minor(pairs[e],p,X,pix)
        rr+=u
    return rr
def main():
    controls();d=Path(__file__).parent/'A0008_inputs';pats=[(a,e) for a,e,z in json.loads((d/'B5-ranktwo-merge-minor.json').read_bytes())['source']]
    src=flags(7,4,41,143529);target=flags(8,6,41,883651)
    start=time.perf_counter();srcdet=det(cols(src,pats).tolist())%prime;assert srcdet
    fr,w,sign=setting(target);C=cols(fr,pats).reshape(41,28,41)
    W=np.array([k%prime for k in w],dtype=np.int64).reshape(41,28,1)
    mat=(W*C).sum(axis=1)%prime;tdet=det(mat.tolist())%prime;assert tdet
    exact=sum(w[i]*integer_word(fr[i],pats[0]) for i in range(28))
    assert exact%prime==mat[0,0] and exact
    print(json.dumps(dict(prime=prime,source_seed=143529,target_seed=883651,rank_source=41,rank_merger=41,
       source_minor=srcdet,target_minor=tdet,comparison_sign=sign,exact_first_entry=str(exact),
       matrix=mat.tolist(),peak_RSS_bytes=memory(),wall_s=time.perf_counter()-start),indent=2))
if __name__=='__main__':main()
