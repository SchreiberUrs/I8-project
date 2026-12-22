"""Independent exterior, metric-frame and polynomial replay of the rectangular compact sextic calculation."""
from pathlib import Path
from itertools import combinations
from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
import json,hashlib
from B8_nine_plane_d9 import W
from flint import fmpq,fmpq_mat,fmpq_poly

def bits(s):
    return sum(1<<i for i in s)
def inds(m):
    return [i for i in range(m.bit_length()) if m>>i&1]
def sign(seq):
    return (-1)**sum(x>y for i,x in enumerate(seq) for y in seq[i+1:])
def top(a,b,n=8):
    return sign(inds(a)+inds(b)) if a&b==0 and (a|b)==(1<<n)-1 else 0
def insert(a,j):
    return (a|(1<<j),(-1)**(a% (1<<j)).bit_count()) if not a>>j&1 else (a,0)
def remove(a,j):
    return (a^(1<<j),(-1)**(a% (1<<j)).bit_count()) if a>>j&1 else (a,0)
@cache
def replace(a,i,j):
    b,s=remove(a,j)
    if not s:return a,0
    c,t=insert(b,i);return c,s*t
def p6(c):
    return fmpq_poly([fmpq(x.numerator,x.denominator) for t in c for x in [Q(t)]])
def rm(a):
    return fmpq_mat([[str(x) for x in row] for row in a])
I=list(combinations(range(4),2));J={b:i for i,b in enumerate(I)}
F=[bits(s) for s in combinations(range(8),4)];UP={15:1};DN={240:1}
WW={bits((a,b,a+4,b+4)):1 for a,b in I}
GG=[[top(bits(i),bits(j),4) for j in I] for i in I]
N=[int(t in [(0,3),(1,2)]) for t in I]
def pairing(p,x):
    return top(255^p,p)*x.get(255^p,0)
def moment(p,x):
    d={}
    for j in range(8):
        for i in range(8):
            t=-Q(1,2)*pairing(p,x) if i==j else 0
            for m,v in x.items():
                a,b=replace(m,i,j)
                if b:t+=b*v*top(a,p)
            if t:d[j,i]=t
    return d
def wedge_mat(E):
    return [sum(v*replace(bits(inp),a,b)[1] for (a,b),v in E.items() if replace(bits(inp),a,b)[0]==bits(out)) for out in I for inp in I]
base4=[{(i,j):1} for i in range(4) for j in range(4) if i!=j]+[{(i,i):1,(3,3):-1} for i in range(3)]
embed=rm(list(zip(*map(wedge_mat,base4))))
solver=(embed.transpose()*embed).inv()*embed.transpose()
def angle(a,b):
    S=[[Q(int(i==a and j==b)+GG[i][b]*GG[a][j],2) for j in range(6)] for i in range(6)]
    v=[sum(c*n for c,n in zip(row,N)) for row in S];cov=[sum(v[i]*GG[i][j] for i in range(6)) for j in range(6)]
    K=rm([[Q(v[i]*N[j]-N[i]*cov[j],2)] for i in range(6) for j in range(6)])
    coords=solver*K;assert embed*coords==K
    out=defaultdict(Q)
    for u,vv in enumerate(base4):
        for (i,j),t in vv.items():
            out[i,j]+=t*Q(str(coords[u,0]));out[j+4,i+4]-=t*Q(str(coords[u,0]))
    return {k:v for k,v in out.items() if v}
@cache
def wedge_rows(soft,b,c):
    n=b.bit_count()
    if n==6:
        factor=top(b,255^b)*top(c,255^c)*top(soft,255^soft)
        return [( (6,j[1]),x*factor) for j,x in wedge_rows(255^soft,255^b,255^c)]
    if n==4:
        s=top(soft,b);return [((4,c),s)] if s else []
    out=[]
    for i in inds(b):
        q,sg=remove(b,i);u,k=insert(soft,i)
        # The contraction crosses the four soft variables before insertion.
        if k:out.append(((2,u|(q<<8)|(c<<16)),sg*k))
    return out
@cache
def operators(soft):
    p=255^soft;l=(p&15).bit_count();T=defaultdict(dict);sc=defaultdict(Q)
    if l==2:
        a=J[tuple(inds(p&15))];b=J[tuple(inds(p>>4))]
        sc['vol']=pairing(p,WW);sc['der']=Q(N[a]*N[b],2)
        T['ns']={ij:Q(v,2) for ij,v in moment(p,WW).items()};T['dir']=angle(a,b)
    elif l in (1,3):
        T['hi']=moment(p,UP);T['lo']=moment(p,DN)
    else:
        label='lo' if l==4 else 'hi';sc[label]=6;sc[label+'g']=-1
        T[label]={(i,i):Q((1 if i<4 else -1)*(-1 if l==4 else 1),4) for i in range(8)}
    return sc,T
def assemble(y):
    C=defaultdict(lambda:defaultdict(Q))
    for soft in F:
        sc,T=operators(soft);sg=top(soft,255^soft)
        for m,v in y.items():
            b,c=m&255,m>>8
            for k,co in sc.items():
                for key,f in wedge_rows(soft,b,c):C[key][k]+=f*sg*v*co
            for k,M in T.items():
                for (i,j),co in M.items():
                    for row,a in enumerate((b,c)):
                        ret,r=replace(a,i,j)
                        if not r:continue
                        for key,f in wedge_rows(soft,ret if row==0 else b,c if row==0 else ret):
                            C[key][k]+=f*sg*v*r*co
    return C
def main():
    source=W/'B9-compact-six.json';certificate=W/'B9-compact-modes.json'
    s=json.loads(source.read_bytes());mo=json.loads(certificate.read_bytes())
    C={}
    for sign_id,p in s['by_sign'].items():
        ys=[{int(m):Q(v) for m,v in y.items()} for y in p['candidates']]
        C[int(sign_id)]=[assemble(y) for y in ys if all((m&0xf0f).bit_count()%2==0 for m in y)]
    counts=defaultdict(int);Z=p6([0,1])
    for case in mo['cases']:
        X=C[case['sign']];g,d,eps=case['genus'],case['orientation'],case['angle']
        keys=set().union(*(q.keys() for q in X));M={}
        for key in keys:
            px=[x.get(key,{}) for x in X]
            def row(p):
                v=lambda s:p.get(s,0)
                return p6([v('lo')+g*v('log'),d*(g*v('vol')+v('ns')+eps*v('dir')),v('hi')+g*v('hig')])
            M[key]=[row(p) for p in px]+[p6([d*p.get('der',0)]) for p in px]
        polys=[];bad=[]
        for c in case['cert']:
            if 'det' in c:
                rows=[M[tuple(k)] for k in c['rows']];det=p6(c['det'])
                assert det.degree()<=8
                for i in range(1,10):
                    assert fmpq_mat([[p(i) for p in r] for r in rows]).det()==det(i)
                polys.append(det);counts['minor_values']+=9
            else:
                f=p6(c['phase']);k=[p6(v) for v in c['joint_kernel']]
                assert all(not sum((p*v for p,v in zip(r,k)),p6([]))%f for r in M.values())
                # Establish the 7-column lower bound independently by finding one 7-minor in the field.
                piv={}
                for row in M.values():
                    rr=[p%f for p in row]
                    for j,v in sorted(piv.items()):
                        multiple=rr[j];rr=[(x-multiple*y)%f for x,y in zip(rr,v)]
                    j=next((i for i,v in enumerate(rr) if v),None)
                    if j is not None:
                        one,inv,_=rr[j].xgcd(f);assert one==1;piv[j]=[w*inv%f for w in rr]
                assert len(piv)==7
                cuts=[(k[i]*k[4+j]-k[j]*k[4+i])%f for i,j in I]
                if c['power'] is None:assert any(cuts)
                else:assert all(not (k[i+4]-Z*p6(c['power'])*k[i])%f for i in range(4))
                bad.append(tuple(map(str,f.coeffs())));counts['exceptional_kernels']+=1
        common=polys[0]
        for p in polys[1:]:common=common.gcd(p)
        observed={tuple(map(str,f.coeffs())) for f,_ in common.factor()[1] if f!=Z}
        assert observed==set(bad)
    out=W/'B9-compact-modes-recheck.json'
    out.write_text(json.dumps(dict(**counts,inputs={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in
        (Path(__file__),source,certificate)}),separators=(',',':'))+'\n',encoding='utf-8')
    print(dict(counts),hashlib.sha256(out.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':main()
