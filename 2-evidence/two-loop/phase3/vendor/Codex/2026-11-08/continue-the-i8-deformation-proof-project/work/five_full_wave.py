"""Complete exterior-wave evaluation on the certified six-point five-dimensional frame."""
from itertools import combinations_with_replacement,permutations,combinations
from math import factorial,prod
from collections import Counter
import json,random
import numpy as np
import five_central_dense as S
L=S.L;P=S.P;Q=S.Q
def poly_power(f,n):
    r={():1}
    for _ in range(n):r=L.mult(r,f)
    return r
def harmonic(f):
    vals=[f];term=f;c=Q(1)
    for j in range(1,5):
        term=L.D(term);c=-c/(j*(11-j))
        vals.append(L.scale(L.mult(poly_power(L.tau,j),term),c))
    h=L.reduce(L.summ(vals));assert not L.D(h);return h
G={(0,5):1,(1,4):-1,(2,3):1}
def box(f):
    out={}
    for w,v in f.items():
        for (a,b),s in G.items():
            if a in w and b in w:
                h=list(w);h.remove(a);h.remove(b)
                L.add(out,tuple(h),s*w.count(a)*w.count(b)*v)
    return out
def klein_lift(f):
    h=L.summ([f,L.scale(L.mult(G,box(f)),Q(-1,5)),L.scale(L.mult(poly_power(G,2),box(box(f))),Q(1,40))])
    assert not box(h) and L.reduce(h)==L.reduce(f)
    return h
def central(G0,record):
    xs=[{(0,):1},{(1,):Q(1,2),(4,):Q(-1,2)},{(2,):1},{(3,):1},{(5,):1}]
    hs=[{},{}]
    for m,col in zip(record['monomials'],record['coefficients']):
        k={():1}
        for i in m:k=L.mult(k,xs[i])
        for j,w in enumerate(col):hs[j]=L.summ([hs[j],L.scale(k,Q(w))])
    hs=list(map(harmonic,hs))
    A=L.lower(G0)
    low=L.summ([L.scale(f,v) for f,v in zip(A,[Q(100,63),Q(20,21),Q(10,27),0])])
    return [klein_lift(L.summ([hs[0],low])),klein_lift(hs[1])]
def quartic(G0,order=2):
    mons=list(combinations_with_replacement(range(4),4));rng=random.Random(440);piv={};vals=[];M=[]
    while len(vals)<35:
        u=[rng.randint(-3,3) for _ in range(4)]
        row=[prod(u[i] for i in w) for w in mons];r=np.array(row,dtype=np.int64)%1009
        for j,b in piv.items():r=(r-b*r[j])%1009
        ix=np.flatnonzero(r)
        if not len(ix):continue
        Z=np.vstack((G0[:4],np.array(u,dtype=object)@G0[4:]))
        try:v=P.attempt(Z,329,order=order)[1]
        except (ValueError,AssertionError):continue
        j=int(ix[0]);piv[j]=r*pow(int(r[j]),-1,1009)%1009;M.append(row);vals.append(v)
    co=P.reverse(np.array(M,dtype=object))@np.array(vals,dtype=object)
    return {k:c for k,c in zip(mons,co) if c}
def dual_quartic(q):
    # Three-plane minors in order 012,013,023,123 correspond to the symplectic normal.
    out={}
    for w,v in q.items():
        k=[];c=v
        for i in w:
            # signed complementary minor of the covector normal, transported by J.
            j=(i+2)%4;g=(1 if i<2 else -1)*(-1)**j
            k.append(3-j);c*=g
        L.add(out,tuple(sorted(k)),c*Q(1,16))
    return out
def exterior(poly,k):
    masks=[sum(1<<i for i in a) for a in combinations(range(4),k)]
    out={}
    for word,v in poly.items():
        coeff=v*Q(prod(factorial(n) for n in Counter(word).values()),24)
        for ids in set(permutations(word)):
            m=sum(masks[i]<<(4*j) for j,i in enumerate(ids));out[m]=coeff
    return out
def full(frame,receipt):
    ct=central(frame,receipt);q=quartic(frame)
    _,_,M=L.invariant_data(frame)
    s3=sum(M[6*i+j]**3 for i,j in P.edges)
    tri=sum(M[6*i+j]*M[6*i+k]*M[6*j+k] for i,j,k in combinations(range(6),3))
    v=Q(64,3)*s3+128*tri
    f0={0:v,65535:v/256};f0.update(exterior(q,1));f0.update(exterior(dual_quartic(q),3));f0.update(exterior(ct[0],2))
    return f0,exterior(ct[1],2)
def readoct(z,rows):
    # The four species may have independent detectors, in the 5D canonical chart.
    blocks=[]
    for Y in rows:
        if not len(Y):blocks.append({0:1});continue
        k=len(Y);blocks.append({sum(1<<i for i in t):S.N.det(np.array(Y,dtype=object)[:,t]) for t in combinations(range(4),k)})
    return sum(v*prod(b.get((m>>(4*i))&15,0) for i,b in enumerate(blocks)) for m,v in z.items())
def main():
    seed=428;G0=S.frame(seed);rec=json.loads((P.root/f'five-central-dense-{seed}.json').read_text())
    f,g=full(G0,rec)
    for h in [0,7,33,54]:
        a,b,c=rec['values'][h]['point']
        U=[[1,0,a,b],[0,1,b,c]];got=[readoct(z,[U]*4) for z in (f,g)]
        assert got==[Q(rec['values'][h][k]) for k in ['seed','exchange']]
    x=[1,2,-1,3];y=P.attempt(np.vstack((G0[:4],x@G0[4:])),181)[1];assert readoct(f,[[x]]*4)==y
    print('complete spinor coordinates',len(f),len(g),flush=True)
    (P.root/'six-five-plane-all-states-428.json').write_text(json.dumps(dict(frame=428,seed={str(m):str(v) for m,v in f.items()},exchange={str(m):str(v) for m,v in g.items()}),separators=(',',':')))
if __name__=='__main__':main()
