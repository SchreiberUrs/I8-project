"""Spin(2) contraction on the two possible four-plane label types of the first normal jet."""
from itertools import combinations,product
from collections import defaultdict
import json
import seven_hidden_jet_rotation as R
p=1009
def move(m,a,b):
    if not m>>b&1 or m>>a&1:return None,0
    n=m^(1<<b);return n|(1<<a),(-1)**((m%(1<<b)).bit_count()+(n%(1<<a)).bit_count())
def transform(z,perm):
    out={}
    for k,x in z.items():
        a=[perm[i] for i in range(24) if k>>i&1];ids=[i for i,c in a]
        c=(-1)**sum(i>j for d,i in enumerate(ids) for j in ids[d+1:])
        for _,v in a:c*=v
        R.add(out,sum(1<<i for i in ids),c*x)
    return out
def basis():
    a=[]
    for n in (3,3,2,2):
        rows=[]
        for t in combinations(range(6),n):
            rows.append((sum(1<<i for i in t),tuple(int(i in t)-int(i+3 in t) for i in range(3))))
        a.append(rows)
    return [sum(m<<(6*s) for s,(m,w) in enumerate(seq)) for seq in product(*a) if tuple(map(sum,zip(*(w for m,w in seq))))==(2,1,1)]
def highest():
    masks=basis();assert len(masks)==926
    gs=[[(6*f+i,6*f+i+1,1) for f in range(4)]+[(6*f+i+4,6*f+i+3,-1) for f in range(4)] for i in (0,1)]
    gs.append([(6*f+2,6*f+5,1) for f in range(4)])
    gs.extend([[(6*f+i,6*(f+1)+i,1) for i in range(6)] for f in range(3)])
    piv={}
    for gen in gs:
        rows=defaultdict(dict)
        for j,m in enumerate(masks):
            for a,b,c in gen:
                k,s=move(m,a,b)
                if s:rows[k][j]=c*s
        for rr in rows.values():
            while rr:
                j=min(rr);c=rr[j]%p
                if not c:del rr[j];continue
                if j not in piv:
                    piv[j]={i:(v*pow(c,-1,p))%p for i,v in rr.items() if v%p};break
                for i,v in piv[j].items():
                    vv=(rr.get(i,0)-c*v)%p
                    if vv:rr[i]=vv
                    elif i in rr:del rr[i]
    free=sorted(set(range(len(masks)))-piv.keys());assert len(free)==1
    v={free[0]:1}
    for j in sorted(piv,reverse=True):v[j]=-sum(v.get(i,0)*x for i,x in piv[j].items() if i!=j)%p
    z={m:v[i] for i,m in enumerate(masks) if v[i]};w=transform(z,[(6*((s+2)%4)+i,1) for s in range(4) for i in range(6)])
    for k,c in w.items():R.add(z,k,c)
    return z,len(piv)
def change(z,label):
    # Each (j,−) sends e_i to f_j and f_i to −e_j.
    mask=[]
    for s in range(4):
        for n in range(6):
            j,eps=label[n%3]
            pos=(j+(3 if (n>=3)^(eps<0) else 0))
            mask.append((6*s+pos,-1 if n>=3 and eps<0 else 1))
    return transform(z,mask)
def lower(z):
    out={}
    for k,c in R.broken().items():
        for m,x in z.items():
            if m&k==k:R.add(out,m^k,R.sg(k,m^k)*x*c)
    return {m:x%p for m,x in out.items() if x%p}
def run():
    z,r=highest();rows=[]
    for shape,l in [((2,-1,-1),[(0,1),(1,-1),(2,-1)]),((1,1,-2),[(2,-1),(0,1),(1,1)])]:
        v=change(z,l);a=lower(v);key=min(a) if a else None
        rows.append(dict(shape=shape,highest_support=len(v),contraction_support=len(a),mask=key,coefficient=a.get(key)))
    print('first normal jet tests',r,rows,flush=True)
    (R.root/'seven-first-jet-spin.json').write_text(json.dumps(dict(prime=p,raising_rank=r,rows=rows)))
if __name__=='__main__':run()
