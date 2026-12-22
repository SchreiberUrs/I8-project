"""Evaluate the leading K_(3,8)=G_(2,2) k_(1,6) and a (2,10) residual."""
from spectral_bottom import *
from collections import Counter
@cache
def mu(A):
    if len(A)!=2:raise ValueError(A)
    T,z=idxsort(tuple(map(flip,A)))
    return {S:c*z*prod(map(lower,A)) for S,c in quad(T).items()}
def remove(S,t):
    r=Counter(S);r.subtract(t)
    if any(n<0 for n in r.values()):return None
    return tuple(sorted(r.elements()))
def born(K,A,S):
    value=Q()
    for w,c in enumerate(A):
        B=A[:w]+A[w+1:]
        for t,v in mu(B).items():
            rem=remove(S,t)
            if rem is not None:value+=sg(B+(c,))*v*K.get(((c,),rem),0)
    return value
def first_row(K,X,A,S):
    left=right=Q()
    for a in range(11):
        if a in A:continue
        B=tuple(sorted(A+(a,)));z=(-1)**B.index(a)
        for t,v in quad((a,)).items():
            rem=remove(S,t)
            if rem is not None:left+=z*v*born(K,B,rem)
    for t,v in mu(A).items():
        rem=remove(S,t)
        if rem is not None:right+=v*X(rem)
    return left,right
def read(F,A,S,curvature_scale=Q(1,6),mu_scale=Q(1)):
    X=coeff_reader(blocks(F,curvature_scale))
    K,rec=solve(0,8,weight(A,S),lambda _,s:X(s))
    if len(A)==3 and len(S)==8:return mu_scale*born(K,A,S),rec
    if len(A)==2 and len(S)==10:return tuple(mu_scale*y for y in first_row(K,X,A,S)),rec
    raise ValueError('expected bidegree (3,8) or (2,10)')
def check():
    F={(4,5,8,10):Q(2),(0,2,4,6):Q(2)};X=coeff_reader(blocks(F,Q(1,6)))
    K,rec=solve(0,8,(4,)*5,lambda _,s:X(s))
    counts=[];kval=None;wval=None
    for A in combinations(range(11),2):
        # Use a genuine X spin monomial and each admissible spin pair of G.
        t=(0,)*6+(31,)*2
        for u,v0 in mu(A).items():
            S=tuple(sorted(t+u));l,r=first_row(K,X,A,S);assert l==r
            counts.append(bool(l))
            if l and not wval:wval=[list(A),list(S),str(l)]
        if len(counts)>=100:break
    for a in combinations(range(1,11),2):
        t=(0,0,0,0,1,31)
        for u,_ in mu(a).items():
            A=(0,)+a;S=tuple(sorted(t+u));val=born(K,A,S)
            if val:kval=[list(A),list(S),str(val)];break
        if kval:break
    assert kval and wval
    return dict(K38=kval,WX_210=wval,checked_rows=len(counts),nonzero_rows=sum(counts),block=rec)
if __name__=='__main__':
    import sys
    if len(sys.argv)==1:print(json.dumps(check()))
    else:
        obj=json.load(open(sys.argv[1],encoding='utf-8'))
        val,rec=read({tuple(i):Q(c) for i,c in obj['lower_flux']},tuple(obj['coframes']),tuple(sorted(obj['spin'])),
                     Q(obj.get('curvature_scale','1/6')),Q(obj.get('G22_scale','1')))
        print(json.dumps(dict(value=[str(v) for v in val] if isinstance(val,tuple) else str(val),block=rec)))
