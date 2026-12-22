"""Regular auxiliary ordinary momenta for the soft tests, with exact Fock and gauge identities."""
from d8_families import Q, add, sc, dot, sub, harddual, tangent, softdual, linmass, allcuts, zero, det
from d8_families import draw, pack_result, out
from collections import Counter
from itertools import combinations
from random import Random
from math import prod
import json
basis=[tuple(int(i==j) for j in range(5)) for i in range(5)]
def gauss(a):
    if not a:return [],[]
    a=[list(map(Q,r)) for r in a];at=0;ix=[]
    for j in range(len(a[0])):
        k=next((i for i in range(at,len(a)) if a[i][j]),None)
        if k is None:continue
        a[at],a[k]=a[k],a[at]
        a[at]=[v/a[at][j] for v in a[at]]
        for i in range(len(a)):
            if i!=at and a[i][j]:
                v=a[i][j];a[i]=[x-v*y for x,y in zip(a[i],a[at])]
        ix.append(j);at+=1
        if at==len(a):break
    return a,ix
def ns(a):
    a,ix=gauss(a);n=len(a[0]);res=[]
    for free in range(n):
        if free in ix:continue
        v=[0]*n;v[free]=1
        for t,j in enumerate(ix):v[j]=-a[t][free]
        res.append(tuple(v))
    return res
def smaller_basis(rs,n):
    sel=[]
    for i,r in enumerate(rs):
        if len(gauss([rs[j] for j in sel]+[r])[1])>len(sel):sel.append(i)
        if len(sel)==n:return sel
    return sel
def sign(i,j):
    if i&j:return 0
    return (-1)**sum((j%k).bit_count() for k in (1<<a for a in range(i.bit_length()) if i>>a&1))
def clean(d):return {i:v for i,v in d.items() if v}
def wedge(a,b):
    z=Counter()
    for i,c in a.items():
        for j,d in b.items():z[i|j]+=c*d*sign(i,j)
    return clean(z)
def wedge3(a,b,c):return wedge(wedge(a,b),c)
def one(x,offset=0):return {1<<(j+offset):v for j,v in enumerate(x) if v}
def contract(v,form):
    z=Counter()
    for m,c in form.items():
        for i,w in enumerate(v):
            if m>>i&1:z[m^(1<<i)]+=c*w*(-1)**((m%(1<<i)).bit_count())
    return clean(z)
def lin(a,sa,b,sb):
    z=Counter({i:v*sa for i,v in a.items()})
    z.update({i:v*sb for i,v in b.items()})
    return clean(z)
def scale(a,k):return {i:v*k for i,v in a.items() if v*k}
def lower_to_spacetime(d):return {m<<5:c for m,c in d.items()}
def tensor(x,f):return {(i,m):v*c for i,v in x.items() for m,c in f.items() if v*c}
vol={31:1}
def slash(r,x,chi):return lin(contract(r,chi),1,wedge(one(x),chi),1)
def gamma_rows(H):
    # Hard positive-supercharge duals to the degree-four and degree-five negative basis.
    neg=[contract(e,vol) for e in basis]+[vol]
    candidates=[];info=[]
    for index,h in enumerate(H[:4],1):
        for size in (1,2):
            for subset in combinations(range(5),size):
                blade={sum(1<<i for i in subset):1}
                row=[wedge(blade,contract(h,z)).get(31,0) for z in neg]
                candidates.append(row);info.append([index,subset])
    ix=smaller_basis(candidates,6);assert len(ix)==6
    return dict(rows=[info[j] for j in ix],matrix=[candidates[j] for j in ix],determinant=det([candidates[j] for j in ix]))
def pair_split(h1,h2,c):
    # w1+w2=c, w1(h1)=w2(h2)=0
    a=next(x for x in ns([h1]) if dot(x,h2));w1=sc(Q(dot(c,h2),dot(a,h2)),a)
    return w1,sub(c,w1)
def regular_chart(r,x,H,rng):
    h=[zero]+H; dh=[r]+[zero]*4+[sc(Q(-2,5),r),sc(Q(-3,5),r)]
    assert dot(x,r)==0 and all(dot(x,h0) for h0 in H)
    for _ in range(120):
        V=harddual(rng,H)
        a,b=pair_split(H[0],H[1],sc(-1,x))
        V[0]=add(V[0],a);V[1]=add(V[1],b)
        v=[x]+V
        w5=softdual(rng,r,H[-2],sc(Q(-2,5),V[-2]))
        w6=softdual(rng,r,H[-1],sc(Q(-3,5),V[-1]))
        w1,w2=pair_split(H[0],H[1],sc(-1,add(w5,w6)))
        dv=[zero,w1,w2,zero,zero,w5,w6]
        for s in (0,1,-1):
            a=[add(u,sc(s,w)) for u,w in zip(h,dh)]
            b=[add(u,sc(s,w)) for u,w in zip(v,dv)]
            assert add(*a)==add(*b)==zero and all(dot(i,j)==0 for i,j in zip(a,b))
        m=[]
        for I in allcuts:
            a,b,c,d=[add(*(z[i] for i in I)) for z in (h,dh,v,dv)]
            m.append(sc(2,(dot(a,c),dot(a,d)+dot(b,c),dot(b,d))))
        if not all(row[0] for row in m):continue
        return dict(v=v,dv=dv,cut_mass_polynomials=m)
    raise ValueError("no regular chart")
def ward_coefficients(samples):
    # Samples are the ordinary input minus the ordinary free gauge variation.
    const=samples[0]
    first=scale(lin(samples[1],1,samples[-1],-1),Q(1,2))
    second=scale(lin(lin(samples[1],1,samples[-1],1),1,const,-2),Q(1,2))
    assert not const and not first and second
    # A zero coefficient tensor evaluates to zero on every regular Taylor current.
    return [len(const),len(first)],len(second)
def potential_read(r,a,x):
    planes=ns([r,a]);assert len(planes)==3
    u,v=next((u,v) for u,v in combinations(planes,2) if wedge3(one(x),one(u),one(v)))
    C=contract(a,contract(r,vol));raw=wedge3(one(x),one(u),one(v))
    k=next(iter(raw));factor=Q(C[k],raw[k]);assert C==scale(raw,factor)
    u=sc(factor,u);uv=wedge(one(u,5),one(v,5))
    inpt=lower_to_spacetime(C);regular=wedge(one(r),uv)
    assert inpt and regular
    samples={}
    for s in (0,1,2,-1):
        # The space-time map uses x in L* and r in L, independent vector axes.
        p=lin(one(r),s,one(x,5),1)
        samples[s]=lin(scale(inpt,s),1,wedge(p,uv),-s)
        assert samples[s]==scale(regular,-s*s)
    low,quad=ward_coefficients(samples)
    return dict(low_coefficients=low,second_order_terms=quad,a=a,x=x,gauge_two_form_factors=[u,v],physical_input_nonzeros=len(inpt),regular_nonzeros=len(regular))
def vector_read(r,x):
    chi=contract(r,vol)
    assert chi and not slash(r,zero,chi) and not slash(zero,x,chi)
    assert not wedge(one(x),chi)
    orig=tensor(one(x,5),chi);regular=tensor(one(r),chi);assert orig and regular
    samples={}
    for s in (0,1,2,-1):
        p=lin(one(r),s,one(x,5),1)
        assert not slash(sc(s,r),x,chi)
        samples[s]=lin(scale(orig,s),1,tensor(p,chi),-s)
        assert samples[s]==scale(regular,-s*s)
    # The zero-charge action on this RS test has the same h-homogeneity as
    # the even algebraic tester. Compare all ten linear supersymmetry parameters.
    signs=[];nonzero=0
    for i,j in combinations(range(5),2):
        B=contract(basis[j],contract(basis[i],chi))
        c=wedge(one(x),B)
        a=sub(sc(x[i],basis[j]),sc(x[j],basis[i]));target=contract(a,chi)
        if c:
            sg=1 if c==target else -1
            assert c==scale(target,sg);signs.append(sg);nonzero+=1
        else:assert not target
    assert nonzero and len(set(signs))==1
    low,quad=ward_coefficients(samples)
    return dict(low_coefficients=low,second_order_terms=quad,x=x,spin_coefficients=chi,ordinary_linear_susy_sign=signs[0],matched_nonzero_bivectors=nonzero,physical_input_nonzeros=len(orig),regular_nonzeros=len(regular))
def one_family(H,seed):
    rng=Random(seed);info=gamma_rows(H)
    forms=[];vecs=[];fr=[];lr=[];vr=[]
    tris=list(combinations(range(5),2))
    while len(forms)<10 or len(vecs)<24:
        r=draw(rng)
        if not any(r) or any(len(gauss([r,h])[1])<2 for h in H):continue
        if len(forms)<10:
            a=draw(rng);row=[r[i]*a[j]-r[j]*a[i] for i,j in tris]
            if len(gauss(fr+[row])[1])>len(fr):
                ker=ns([r,a]);x=add(*(sc(rng.randint(1,7),u) for u in ker))
                if all(dot(x,h) for h in H):
                    obj=potential_read(r,a,x);obj.update(r=r,chart=regular_chart(r,x,H,rng))
                    forms.append(obj);fr.append(row)
        if len(vecs)<24:
            x=tangent(rng,r)
            if not all(dot(x,h) for h in H):continue
            row=[x[i]*r[j] for i in range(5) for j in range(5) if i!=4 or j!=4]
            if len(gauss(lr+[row])[1])==len(lr):continue
            obj=vector_read(r,x);obj.update(r=r,chart=regular_chart(r,x,H,rng))
            vecs.append(obj);lr.append(row);vr.append(x)
    piv=smaller_basis(vr,5);assert len(piv)==5
    minors=[det(fr),det([vr[j] for j in piv]),det(lr)]
    assert all(minors)
    return dict(hard=H,negative_volume_left_inverse=info,
                form_tests=forms,vector_tests=vecs,vector_constant_pivots=piv,
                test_rank_minors=minors,jet_ranks=[10,5,24],
                ward_reduced_full_order_two_coefficients=[[f['low_coefficients'][1] for f in forms],[vecs[j]['low_coefficients'][0] for j in piv],[v['low_coefficients'][1] for v in vecs]])
def run():
    obj=json.loads((out/'d8-ordinary-cut-input.json').read_text())
    res=[]
    for i,f in enumerate(obj['families']):
        H=[tuple(r) for r in f['hard']]
        a=one_family(H,9502026+713*i);res.append(a)
        print(i+1,a['negative_volume_left_inverse']['determinant'],[int(t)%1009 for t in a['test_rank_minors']],flush=True)
    data=dict(ground_field='Q',cut_order=allcuts,normalization='10ct=3 lambda^2',method='ordinary tree longitudinal Ward contraction with regular remainder multiplied by s^2; complete action Noether identity',families=res)
    (out/'d8-soft-read.json').write_text(json.dumps(pack_result_safe(data),separators=(',',':')))
def pack_result_safe(x):
    if isinstance(x,dict):return {str(k):pack_result_safe(v) for k,v in x.items()}
    if isinstance(x,(list,tuple)):return [pack_result_safe(v) for v in x]
    return pack_result(x)
if __name__=='__main__':run()


