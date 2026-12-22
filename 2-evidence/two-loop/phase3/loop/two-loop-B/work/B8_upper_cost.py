"""Choose a different source-separating D9 covector, prioritizing expensive daughter-value rows.
Modular arithmetic only chooses constraints. All returned annihilation and source claims are rational.
"""
import gzip,sys,json
from collections import Counter
from math import lcm,gcd
from pathlib import Path
from B8_nine_plane_d9 import W,PACK,ZipFile,Q,sha256,fmpz_mat
sys.set_int_max_str_digits(0)
SEP=PACK.parents[2]/'order3-centered-separation/order3-centered-separation.zip'
def mod_basis_add(v,basis,p):
    u=[x%p for x in v]
    for j in sorted(basis):
        if u[j]:
            c=u[j];u=[(x-c*y)%p for x,y in zip(u,basis[j])]
    if not any(u):return False
    j=next(i for i,v in enumerate(u) if v)
    t=pow(u[j],-1,p);basis[j]=[(x*t)%p for x in u]
    return True
def content(v):
    g=gcd(*v)
    return [x//g for x in v] if g else list(v)
def num(x):
    return [int(a*lcm(*(v.denominator for v in x))) for a in x]
def frames(row,exchange,n):
    total=[0]*n
    for x,ev in zip(row,exchange):
        if x:
            for i,c in ev:
                total[i]+=x*c
    return sum(map(bool,total))
def main():
    with ZipFile(PACK) as z:
        f=json.loads(gzip.decompress(z.read('d9-fixed-inputs.json.gz')))
        e=json.loads(gzip.decompress(z.read('d9-seven-evaluation-map.json.gz')))
    with ZipFile(SEP) as z:
        tests=json.loads(gzip.decompress(z.read('morning-affine-tests.json.gz')))['rows']
    L=[r['coeff'] for r in tests];labs=[r['row'] for r in tests];assert labs==f['primitive_labels']
    U=[content(num([Q(x) for x in col])) for col in zip(*f['primitive_upper_columns'])]
    B=fmpz_mat(f['relative_columns_numerator'])
    lm=fmpz_mat(L)
    assert lm*B==fmpz_mat(42,419)
    mixed=[int(x) for x in f['mixed_numerators']];s=lm*fmpz_mat([[x] for x in mixed])
    cols=list(zip(*L));basis={};v=[int(s[i,0]) for i in range(42)];assert mod_basis_add(content(v),basis,65537)
    constraints=[row for row in U if mod_basis_add(row,basis,65537)]
    assert len(constraints)==10
    exch=[[(j,int(Q(x)*8)) for j,x in row] for row in e['rows']]
    nf=len(e['frames']);cost=[len(row) for row in exch]
    order=sorted(range(262),key=lambda j:(-cost[j],j))
    removed=[]
    for j in order:
        if mod_basis_add(cols[j],basis,65537):
            constraints.append(cols[j]);removed.append(j)
        if len(basis)==42:break
    assert len(constraints)==41
    print('pivoted',len(removed),'zeros; solving exact 41 by 42 system',flush=True)
    N,k=fmpz_mat(constraints).nullspace();assert k==1
    weights=content([int(N[i,0]) for i in range(42)])
    if next(x for x in weights if x)<0:weights=[-x for x in weights]
    assert all(sum(x*y for x,y in zip(weights,col))==0 for col in U)
    coeff=[sum(x*y for x,y in zip(weights,col)) for col in cols]
    raw_content=gcd(*coeff);row=[x//raw_content for x in coeff]
    assert all(row[j]==0 for j in removed) and fmpz_mat([row])*B==fmpz_mat(1,419)
    value=Q(sum(x*y for x,y in zip(row,mixed)),int(f['mixed_denominator']))
    assert value
    old=list(map(int,f['raw_integer_covector']))
    hold=frames(old,exch,nf);new=frames(row,exch,nf)
    assert hold==len(e['weighted']) and new<hold
    def residue(x,p):
        return x.numerator*pow(x.denominator,-1,p)%p
    doc=dict(primitive_labels=labs,weights=list(map(str,weights)),raw_divisor=str(raw_content),
             raw_covector=list(map(str,row)),value=str(value),residues=[residue(value,p) for p in (1009,65537)],
             zero_constraints=removed,source_value_sha256=sha256(str(value).encode()).hexdigest(),
             old_raw_support=sum(map(bool,old)),new_raw_support=sum(map(bool,row)),old_weighted_frames=hold,
             new_weighted_frames=new,total_frame_occurrences=sum(cost),total_distinct_frames=nf,
             inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),PACK,SEP)})
    dest=W/'B8-upper-cost.json';dest.write_text(json.dumps(doc,separators=(',',':'))+'\n')
    print('raw support',doc['old_raw_support'],doc['new_raw_support'],'frames',hold,new,'value residues',doc['residues'],flush=True)
    print(sha256(dest.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':
    main()
