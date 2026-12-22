"""Highest angular-three part of the internal rotation on all leading angular-two coefficients."""
from itertools import combinations,product
from functools import cache
from pathlib import Path
import json,sys
from B5_sixplane_11_sizes import ARCH
sys.path.insert(0,str(ARCH))
from seven_gram_even_fourier import parity
P=1009
def sign(m,j):return 1-2*((m&((1<<j)-1)).bit_count()%2)
def add(z,k,c):
    n=(z.get(k,0)+c)%P
    if n:z[k]=n
    elif k in z:del z[k]
def move(m,a,b):
    if m>>a&1 or not m>>b&1:return None
    k=m^(1<<b)
    return k|(1<<a),sign(m,b)*sign(k,a)
def reduce(rows,n):
    piv={}
    for source in rows:
        v=source.copy()
        while v:
            i=min(v);c=v[i]%P
            if not c:del v[i];continue
            if i not in piv:
                piv[i]={j:x*pow(c,-1,P)%P for j,x in v.items() if x%P};break
            for j,x in piv[i].items():add(v,j,-c*x)
    basis=[]
    for f in sorted(set(range(n))-piv.keys()):
        v={f:1}
        for i,w in sorted(piv.items(),reverse=True):
            c=-sum(x*v.get(j,0) for j,x in w.items())%P
            if c:v[i]=c
        basis.append(v)
    return basis
@cache
def choices(n):
    return [(sum(1<<(4*i) for i in c),tuple(int(i in c)-int(i+3 in c) for i in range(3))) for c in combinations(range(6),n)]
@cache
def head(occ,nu):
    rows=[]
    for a in choices(occ[0]):
        for b in choices(occ[1]):
            u=tuple(x+y for x,y in zip(a[1],b[1]));rows.append((u,a[0]|(b[0]<<1)))
    from collections import defaultdict
    db=defaultdict(list)
    for c in choices(occ[2]):
        for d in choices(occ[3]):db[tuple(x+y for x,y in zip(c[1],d[1]))].append((c[0]<<2)|(d[0]<<3))
    return [m|k for u,m in rows for k in db[tuple(x-y for x,y in zip(nu,u))]]
def basis(n,nu,h=2,even=None):
    k=(n-2*h)//4;occ=(k+h,k+h,k,k)
    masks=head(occ,nu);ix={m:i for i,m in enumerate(masks)}
    ops=[[(4*i+f,4*i+f+1,1) for i in range(6)] for f in range(3)]
    ops += [[(4*i+f,4*(i+1)+f,1) for f in range(4)]+[(4*(i+4)+f,4*(i+3)+f,-1) for f in range(4)] for i in range(2)]
    ops += [[(8+f,20+f,1) for f in range(4)]]
    rows={}
    for i,m in enumerate(masks):
        for a,op in enumerate(ops):
            for j,k,s in op:
                out=move(m,j,k)
                if out:add(rows.setdefault((a,out[0]),{}),i,s*out[1])
        if even is not None:
            k,s=parity(m);add(rows.setdefault((6,k),{}),i,s)
            add(rows.setdefault((6,m),{}),i,-even)
    return [{masks[j]:c for j,c in v.items()} for v in reduce(rows.values(),len(masks))]
def reflect(v):
    out={}
    for m,c in v.items():
        k,s=parity(m);add(out,k,c*s)
    return out
def extreme(v,eps):
    out={}
    for m,c in v.items():
        w=0;s=1
        for i in range(24):
            if not m>>i&1:continue
            h,f=divmod(i,4)
            if eps[h%3]<0:
                if h>=3:s=-s
                h=(h+3)%6
            j=4*h+f;s*=1-2*((w>>(j+1)).bit_count()%2);w|=1<<j
        add(out,w,s*c)
    return out
def higher(v):
    out={}
    for m,c in v.items():
        for r in range(3):
            for a,b,s in ((0,1,1),(1,0,-1)):
                i=4*r+a;j=4*(r+3)+b
                if not(m>>i&1 or m>>j&1):
                    k=m|(1<<j);add(out,k|(1<<i),c*s*sign(m,j)*sign(k,i))
                i+=2;j+=2
                if m>>i&1 and m>>j&1:
                    k=m^(1<<i);add(out,k^(1<<j),c*s*sign(m,i)*sign(k,j))
    return out
def fibre(nu):
    cols=[]
    for n in (4,8,12):
        bs=basis(n,nu,even=1 if n==12 else None)
        for v in bs:
            if n<12:v=dict(v,**{})|reflect(v)
            cols.append(v)
    return cols
def run():
    inp=json.loads((ARCH/'seven-gram-leading-exact.json').read_bytes())
    out=[]
    for record in inp['labels']:
        nu=tuple(record['shape']);size=record['dimension']
        vs=fibre(nu)
        if not vs:continue
        rec=dict(nu=nu,sections=size,columns=len(vs),extreme=[])
        seen=set()
        for eps in product((1,-1),repeat=3):
            sig=tuple(sorted((x*s for x,s in zip(nu,eps)),reverse=True))
            if sig in seen or sum(sig)%4:continue
            seen.add(sig)
            mat={}
            for j,v in enumerate(vs):
                for m,c in higher(extreme(v,eps)).items():mat.setdefault(m,{})[j]=c
            k=reduce(mat.values(),len(vs));rec['extreme'].append(dict(sig=sig,eps=eps,rank=len(vs)-len(k),kernel=k))
        out.append(rec);print(rec,flush=True)
    assert sum(r['sections']*r['columns'] for r in out)==2231
    return out
if __name__=='__main__':run()
