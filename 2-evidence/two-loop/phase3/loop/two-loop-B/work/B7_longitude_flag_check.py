"""Independent verification of all determining minors by truncated polynomial multiplication."""
from collections import Counter
from functools import cache
from hashlib import sha256
from itertools import permutations
from pathlib import Path
import json,numpy as np
R=Path(__file__).parent;P=1009
def parity(p):return (-1)**sum(a>b for j,a in enumerate(p) for b in p[j+1:])
def determinant(a):
    a=[list(map(int,r)) for r in a];d=1
    for i in range(len(a)):
        k=next((k for k in range(i,len(a)) if a[k][i]%P),None)
        if k is None:return 0
        if k!=i:a[k],a[i]=a[i],a[k];d=-d
        u=a[i][i]%P;d=d*u%P
        for k in range(i+1,len(a)):
            z=a[k][i]*pow(u,-1,P)%P
            for j in range(i+1,len(a)):a[k][j]=(a[k][j]-z*a[i][j])%P
    return d%P
def matrix(z):
    n=z['n'];ps=list(permutations(range(n)));sg=np.array([parity(p) for p in ps],np.int64)
    for W in z['words']:
        counts=Counter(j for c in W for j in c);assert all(counts[j]>=3 for j in range(n))
        assert [sum(len(c)>i for c in W) for i in range(len(z['shape']))]==z['shape']
    a=[]
    for idx,degree in z['rows']:
        x,u=z['frames'][idx]
        assert all(sum(r)==0 for r in x+u)
        @cache
        def base(c):
            vals=[determinant([[x[i][j]+t*u[i][j] for j in c] for i in range(len(c))]) for t in range(3)]
            c2=(vals[2]-2*vals[1]+vals[0])*pow(2,-1,P)%P
            return vals[0],(vals[1]-vals[0]-c2)%P,c2
        @cache
        def orbit(c):
            vals=[]
            for pi in ps:
                t=tuple(pi[j] for j in c);v=base(tuple(sorted(t)));s=parity(t)
                vals.append(tuple(s*a for a in v))
            return np.array(vals,np.int64).T
        row=[]
        for W in z['words']:
            f=np.zeros((degree+1,len(ps)),np.int64);f[0]=sg
            for C in W:
                q=orbit(tuple(C));g=f*q[0]
                if degree:g[1:]+=f[:-1]*q[1]
                if degree>=2:g[2:]+=f[:-2]*q[2]
                f=g%P
            row.append(int(f[degree].sum()%P))
        a.append(row)
    assert a==z['matrix'];d=determinant(a);assert d==z['minor'] and d!=0
    return d
def main():
    inputs={};counts=[];ds=[]
    for n in (4,5,6):
        p=R/f'B7-all-longitude-flags-{n}.json';inputs[p.name]=sha256(p.read_bytes()).hexdigest()
        cases=json.loads(p.read_bytes())['cases'];ds.extend(matrix(z) for z in cases);counts.append([n,len(cases),sum(z['dimension'] for z in cases)])
        print('checked',counts[-1],flush=True)
    p=R/'B7-longitude-flag-check.json';inputs[Path(__file__).name]=sha256(Path(__file__).read_bytes()).hexdigest()
    p.write_text(json.dumps(dict(counts=counts,minors=ds,inputs=inputs),separators=(',',':'))+'\n');print(sha256(p.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':main()
