"""Polarized classical local SUSY and the supercovariant readouts in 11D.

Metric (-,+,...,+), epsilon^{01...10}=+1, Gamma^10=Gamma^0...Gamma^9.
Use ordinary Grassmann-odd spinor parameters, formal exponential waves and
Gaussian-rational coefficients. The fixed bilinear is -C^{-1} in the
complexified Majorana basis. No free equations or momentum conservation.
"""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations,permutations
from math import prod
from fractions import Fraction as Q
from wave_jets import Waves,ONE,IMAG,unit,add,scale,merge,frame_data
from metric_flux import d,sign
from flat_flux import apply as split_apply
ETA=(-1,)+(1,)*10
AX=(1,0,2,3,4,5,6,7,8,9,10)
pairs=tuple(combinations(range(11),2))
def axes(m):return tuple(a for a in range(11) if m&(1<<a))
def sgn(v):return (-1)**sum(a>b for j,a in enumerate(v) for b in v[j+1:])
def total(terms):
    result=defaultdict(list)
    for k,v in terms:
        if v:result[k].append(v)
    return {k:p for k,vs in result.items() if (p:=add(*vs))}
@lru_cache(None)
def matrix(indices,bar=False,lower=False):
    """Return the (output, sign, i phase) monomial matrix by input column."""
    if len(set(indices))<len(indices):return ()
    power=sum(a in (3,5,7,9) for a in indices)
    coeff=(-1)**(power//2+indices.count(10))*(prod(ETA[a] for a in indices) if lower else 1)
    word=((1,3,5,7,9) if bar else ())+tuple(AX[a] for a in indices)
    return tuple((row,coeff*s,power%2) for row,s in (split_apply(word,j) for j in range(32)))
def phase(W,p,ph):return W.mul(IMAG,p) if ph else p
def act(W,idx,spin,lower=False):
    mat=matrix(tuple(idx),False,lower)
    if not mat:return {}
    return {mat[c][0]:scale(phase(W,v,mat[c][2]),mat[c][1]) for c,v in spin.items()}
def bil(W,left,idx,right,lower=False):
    mat=matrix(tuple(idx),True,lower)
    if not mat:return {}
    return add(*(scale(phase(W,W.mul(left[r],v),ph),s) for c,v in right.items()
                 for r,s,ph in (mat[c],) if r in left))
def im(W,p,z):return scale(W.mul(IMAG,p),z)
def oneform_components(W,mat,fields):
    return total(((a,c),W.mul(v,z)) for (a,i),v in mat.items() for (k,c),z in fields.items() if i==k)
def by_leg(row):
    out=defaultdict(dict)
    for (i,c),v in row.items():out[i][c]=v
    return out
def convert_form(W,M,f):
    """Pull coordinate entries to tangent slots (or the inverse pullback)."""
    cols=defaultdict(list)
    for (i,j),v in M.items():cols[j].append((i,v))
    result=[]
    for m,p in f.items():
        v={0:p}
        for j in axes(m):
            v=total((mask|(1<<i),scale(W.mul(x,a),s)) for mask,x in v.items()
                    for i,a in cols[j] if (s:=sign(mask,1<<i)))
        result.extend(v.items())
    return total(result)
def lc(W,e,inv):
    # Use de^a_{bc}; the first Cartan equation and metricity fix omega.
    by_col=defaultdict(dict)
    for (i,a),v in e.items():by_col[a][1<<i]=v
    de={}
    for a,one in by_col.items():
        for m,v in convert_form(W,inv,d(W,one)).items():
            b,c=axes(m);de[a,b,c]=scale(v,ETA[a]);de[a,c,b]=scale(v,-ETA[a])
    return {(c,a,b):v for c in range(11) for a,b in pairs
            if (v:=scale(add(de.get((a,b,c),{}),de.get((b,c,a),{}),scale(de.get((c,a,b),{}),-1)),Q(1,2)))}
def hatted(W,h,C,psi,coordinate_flux=None):
    e,inv,_=frame_data(W,h);p=by_leg(oneform_components(W,inv,psi))
    spin=lc(W,e,inv)
    def tors(c,a,b):return im(W,add(bil(W,p[a],(c,),p[b],True),scale(bil(W,p[b],(c,),p[a],True),-1)),Q(1,8))
    # Accessing absent spinor slots must leave the support used below unchanged.
    active=tuple(sorted(p))
    cont={(c,a,b):v for c in range(11) for a,b in pairs
          if (v:=scale(add(tors(c,a,b),scale(tors(a,b,c),-1),scale(tors(b,c,a),-1)),Q(1,2)))}
    spin=merge(spin,cont)
    F=convert_form(W,inv,d(W,C) if coordinate_flux is None else coordinate_flux)
    corrections=[]
    for a in active:
        for z in active:
            if a==z:continue
            for b,c in pairs:
                seq=(a,b,c,z)
                if len(set(seq))<4:continue
                v=bil(W,p[a],(b,c),p[z],True)
                # b<c supplies both orders of the antisymmetric gamma pair.
                if v:corrections.append((sum(1<<j for j in seq),im(W,v,Q(sgn(seq),8))))
    return e,inv,spin,merge(F,total(corrections))
def derivative(W,epsilon,e,spin,F):
    ans=defaultdict(list)
    for mu in range(11):
        for k,x in epsilon.items():ans[mu,k].append(W.d(mu,x))
    for (c,a,b),v in spin.items():
        for mu in range(11):
            field=W.mul(e.get((mu,c),{}),v)
            if not field:continue
            for k,x in act(W,(a,b),epsilon).items():ans[mu,k].append(scale(W.mul(field,x),Q(1,2)))
    for mask,f in F.items():
        ix=axes(mask)
        for c in range(11):
            if c in ix:
                pos=ix.index(c);idx=ix[:pos]+ix[pos+1:];q=Q(-(-1)**pos,6)
            else:idx=ix+(c,);q=Q(ETA[c],12)
            g=act(W,idx,epsilon)
            for mu in range(11):
                field=scale(W.mul(e.get((mu,c),{}),f),q)
                if not field:continue
                for k,x in g.items():ans[mu,k].append(W.mul(field,x))
    return {i:y for i,vs in ans.items() if (y:=add(*vs))}
def supersymmetry(W,h,C,psi,epsilon,coordinate_flux=None):
    e,inv,spin,F=hatted(W,h,C,psi,coordinate_flux)
    p=by_leg(psi)
    dh={(mu,a):im(W,v,Q(1,4)) for mu,part in p.items() for a in range(11)
        if (v:=bil(W,epsilon,(a,),part))}
    tan=by_leg(oneform_components(W,inv,psi))
    terms=[]
    for z,part in tan.items():
        for a,b in pairs:
            if z in (a,b):continue
            m=(1<<a)|(1<<b)|(1<<z)
            terms.append((m,im(W,bil(W,epsilon,(a,b),part,True),Q(-sgn((a,b,z)),4))))
    dc=convert_form(W,e,total(terms))
    return dh,dc,derivative(W,epsilon,e,spin,F)
def rs(W,h,C,psi):
    """Gamma^{mu nu lambda} Dtilde_nu psi_lambda, eq. (2.13)."""
    e,inv,spin,F=hatted(W,h,C,psi)
    p=by_leg(psi);terms=[]
    for lam,part in p.items():
        ders=derivative(W,part,e,spin,F)
        dspin=by_leg(oneform_components(W,inv,ders))
        for (c,l),il in inv.items():
            if l!=lam:continue
            for b,v in dspin.items():
                for a in range(11):
                    if len({a,b,c})!=3:continue
                    for k,y in act(W,(a,b,c),v).items():terms.append(((a,k),W.mul(il,y)))
    return total(terms)
