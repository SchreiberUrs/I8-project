"""Right chiral parity on middle-degree five-plane spherical multiplicities."""
from functools import cache
from itertools import combinations,product
from pathlib import Path
import json
import numpy as np
from geometric_trace_map import rr
from seven_hidden_jet_rotation import sg

P=1009
top=(1<<24)-1
chiral_vac=sum(1<<(4*h+a) for h in range(6) for a in (1,3))


def fourier(m):
    slots=[i for i in range(24) if m>>i&1]
    w=top
    phase=1
    for i in reversed(slots):
        h,a=divmod(i,4)
        j=1<<(4*((h+3)%6)+(a^1))
        phase*=sg(j,w^j)*(1 if h<3 else -1)*(1 if a%2==0 else -1)
        w^=j
    return w,phase


@cache
def parity(m):
    n,v=fourier(m)
    phase=fourier(chiral_vac)[1]
    assert fourier(chiral_vac)[0]==chiral_vac
    w=0
    for i in range(24):
        if n>>i&1:
            b=1<<(i^2)
            phase*=sg(w,b)
            w|=b
    return w,v*phase


def block(h,nu):
    k=(12-2*h)//4
    occ=(h+k,h+k,k,k)
    letters=[]
    for a,n in enumerate(occ):
        col=[]
        for s in combinations(range(6),n):
            charge=tuple(int(i in s)-int(i+3 in s) for i in range(3))
            col.append((sum(1<<(4*i+a) for i in s),charge))
        letters.append(col)
    masks=[]
    for row in product(*letters):
        if all(sum(v[1][i] for v in row)==nu[i] for i in range(3)):
            masks.append(sum(v[0] for v in row))
    ix={m:i for i,m in enumerate(masks)}
    ops=[[(4*p+a,4*p+a+1,1) for p in range(6)] for a in range(3)]
    for i in range(2):
        ops.append([(4*i+a,4*(i+1)+a,1) for a in range(4)]
                  +[(4*(i+4)+a,4*(i+3)+a,-1) for a in range(4)])
    ops.append([(8+a,20+a,1) for a in range(4)])
    rows={}
    signs={}
    for col,m in enumerate(masks):
        for j,op in enumerate(ops):
            for a,b,sign in op:
                x=1<<a;y=1<<b
                if m&x or not m&y:continue
                n=m^y;w=n|x
                row=rows.setdefault((j,w),{})
                row[col]=row.get(col,0)+sign*sg(y,n)*sg(x,n)
        n,sign=parity(m)
        assert n in ix and parity(n)==(m,sign)
        row=signs.setdefault(ix[n],{})
        row[col]=row.get(col,0)+sign
        row=signs.setdefault(col,{})
        row[col]=row.get(col,0)-1
    # Sparse exact unit pivots modulo P. Compare unprojected dimensions
    # with the independent characteristic-zero Weyl table in run().
    piv={}
    def insert(mat):
        for raw in mat.values():
            v={i:c%P for i,c in raw.items() if c%P}
            while v:
                i=min(v)
                if i not in piv:
                    inv=pow(v[i],-1,P)
                    piv[i]={j:c*inv%P for j,c in v.items()}
                    break
                n=v[i]
                for j,c in piv[i].items():
                    v[j]=(v.get(j,0)-n*c)%P
                    if not v[j]:del v[j]
    insert(rows);all_dim=len(ix)-len(piv)
    insert(signs);even_dim=len(ix)-len(piv)
    return all_dim,even_dim


def run():
    from seven_sixspan_hidden_contacts import mult
    root=Path(__file__).parent
    labels=json.loads((root/'seven-gram-leading-exact.json').read_text())['labels']
    out=[]
    for h in (2,4,6):
        k=(12-2*h)//4
        for row in labels:
            nu=tuple(row['shape'])
            n=mult((4,)*k+(2,)*h,nu)
            if not n:continue
            m,e=block(h,nu)
            assert m==n
            out.append(dict(angular=h,nu=nu,copies=n,even_bound=e,sections=row['dimension']))
    print(out)
    (root/'seven-gram-even-fourier.json').write_text(json.dumps(out))


if __name__=='__main__':
    run()
