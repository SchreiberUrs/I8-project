"""Exact finite-field rank certificate for the two algebraic flux equations.

Complexify Cl(11); Euclidean generators square to +1 and the central volume
acts as i. Reduce Gaussian integers modulo 101 with i -> 10. Full column rank
after reduction implies full column rank in characteristic zero. This is a
pointwise homogeneous-kernel test, NOT a proof of superspace integrability.
"""
from itertools import combinations
from collections import defaultdict, Counter
from pathlib import Path
import json, time

N=11; FULL=(1<<N)-1; P=101; IM=10
def sign_product(a,b):
    inv=0
    while a:
        low=a & -a; a-=low
        inv += (b & (low-1)).bit_count()
    return -1 if inv%2 else 1
def canonical(m):
    if m.bit_count()<=5: return m,1
    c=FULL^m; k=c.bit_count()
    return c,sign_product(m,c)*((-1)**(k*(k-1)//2))*IM
def product(a,b):
    c,f=canonical(a^b)
    return c,sign_product(a,b)*f % P
def mask(xs): return sum(1<<a for a in xs)
def weight(w): return w if w.bit_count()<=5 else FULL^w
blade_masks=[m for m in range(1<<N) if m.bit_count()<=5]
columns=defaultdict(list)
for a in range(N):
    for b in blade_masks: columns[weight(b^(1<<a))].append(('H',a,b))
for xs in combinations(range(N),7):
    m=mask(xs); columns[weight(m)].append(('G7',m))

def rank_certificate(rows,n):
    basis={}; selected=[]; pivots=[]
    for key,row in rows.items():
        v=[row.get(j,0)%P for j in range(n)]
        for k,b in sorted(basis.items()):
            if v[k]:
                f=v[k]; v=[(x-f*y)%P for x,y in zip(v,b)]
        pivot=next((j for j,x in enumerate(v) if x),None)
        if pivot is None: continue
        pivots.append(v[pivot]); inv=pow(v[pivot],-1,P)
        basis[pivot]=[(x*inv)%P for x in v]; selected.append(key)
        if len(basis)==n: break
    return {'rank':len(basis),'pivot_rows':selected,'pivot_columns':sorted(basis),'pivots_mod_101':pivots}

t0=time.time(); cert=[]
for w,cols in sorted(columns.items()):
    rows4=defaultdict(dict); rows7=defaultdict(dict)
    for j,col in enumerate(cols):
        if col[0]=='H':
            _,a,b=col
            for size,rows in ((3,rows4),(6,rows7)):
                for others in combinations([x for x in range(N) if x!=a],size-1):
                    I=mask(others)|(1<<a)
                    out,f=product(mask(others),b)
                    if out.bit_count() not in (1,2,5): continue
                    parity=sum(x<a for x in others)
                    rows[(size,I,out)][j]=((-1)**parity)*f % P
        else:
            _,g=col
            for a in range(N):
                if g & (1<<a):
                    I=g^(1<<a)
                    parity=(I>>a).bit_count()
                    rows7[(6,I,1<<a)][j]=(-1)**parity % P
    nh=sum(c[0]=='H' for c in cols)
    r4=rank_certificate(rows4,len(cols))
    both={**rows4,**rows7}; r=rank_certificate(both,len(cols))
    cert.append({'weight':w,'columns':cols,'g4_rank':r4['rank'],'g4_H_nullity':nh-r4['rank'],
      'g4_minor_rows':r4['pivot_rows'],'g4_minor_columns':r4['pivot_columns'],**r})

summary={'dimension':11,'field_prime':P,'image_of_i':IM,'blocks':len(cert),
 'total_columns':sum(len(x['columns']) for x in cert),
 'joint_rank':sum(x['rank'] for x in cert),
 'g4_H_kernel_dimension':sum(x['g4_H_nullity'] for x in cert),
 'rank_deficient_blocks':sum(x['rank']!=len(x['columns']) for x in cert),
 'block_size_distribution':dict(Counter(len(x['columns']) for x in cert)),
 'seconds':time.time()-t0}
root=Path(__file__).resolve().parent
root.mkdir(parents=True,exist_ok=True)
(root/'joint-kernel-certificate.json').write_text(json.dumps({'summary':summary,'blocks':cert},indent=2))
print(json.dumps(summary,indent=2))

