"""Actual 4D six-wave anti-MHV-minus-four component. From MHV with hard
positives 0,1, remove a complete complex flavour pair on each of two
negative legs. The residual test has weights (c,c,c,d) on opposite pure
two-planes. Compute its Fischer lift directly. This is a six-wave input,
not itself a seven-wave source read.
"""
from A0010_sew import *
from functools import cache
from math import lcm
def recv(L,R,occ):
    Y=np.eye(12,dtype=int).astype(object)[[2*i+int(v) for i,v in enumerate(occ)]]
    W=M.A.M.L.J@R;JJ=np.kron(np.eye(6,dtype=int),J);N=Y@JJ@np.vstack((L,W)).T
    return [M.A.S.N.det(N[:,[0,1,2,3,4+a,4+b]]) for a,b in V.E.pairs]
def mono(vs,seq):
    # Extract ordered powers from linear forms, without adding factorials.
    return sum(prod(v[k] for v,k in zip(vs,order)) for order in set(__import__('itertools').permutations(seq)))
@cache
def fullcoeff():
    d=Path(__file__).resolve().parents[3]/'work/two-loop/chi9-seven'
    rows=[[F(v) for v in r] for r in json.loads((d/'SEXTIC-HOMOGENEOUS-KERNEL.json').read_bytes())['kernel']]
    sol,_=V.V.inputs();cols=[list(sol)]+rows
    ns=sum(len(q) for q in V.J.tables()[:2])
    return [([x[ns+i] for x in cols],d,[(k,V.C.pm(t)) for k,t in seq]) for i,(d,seq) in enumerate(V.J.tables()[2])]
def calc(l,t,changed=(3,4),source=True):
    G=M.hard(l,t);L=G[:4];R=G[4:]
    # Positive and negative refer to the occupied raw X index, i.e. the
    # chord before applying J. Three flavours stay on the original sheet.
    occ=[i not in (0,1) for i in range(6)]
    x=recv(L,R,occ);y=recv(L,R,[v^(i in changed) for i,v in enumerate(occ)])
    n=next(i for i,v in enumerate(x) if v);u=5-n
    assert n in (0,5) and all(not v for i,v in enumerate(x) if i!=n)
    assert y[u] and all(not v for i,v in enumerate(y) if i!=u)
    mul=x[n]**3*y[u]/20
    LI,dl=V.integers(L);RR,dr=V.integers(R)
    vv=[V.vectors(LI,RR,ab) for ab in V.E.pairs];js=V.js
    # Include the primitive T subtraction everywhere except in the exchange.
    forms={k:np.stack([v[k] for v in vv]) for k in 'TCDE'}
    forms['raw']=forms['T'].copy();tr=sum(a*v for a,v in zip(js,forms['T']))
    forms['T']=2*forms['T']-np.array(js,dtype=object)[:,None]*tr
    den={k:dl**p*dr**2 for k,p in zip('TCDE',(4,6,8,8))}
    den['raw']=den['T'];den['T']*=2
    pp=[momentum(L[:,2*i:2*i+2]) for i in range(6)]
    ss=[pf(a+b) for a in pp for b in pp];ZZ,den['s']=V.integers(np.array(ss,dtype=object));forms['s']=ZZ
    forms['tau']=np.array(js,dtype=object);mu=[(2,(n,n,n,u)),(1,(n,n,1,4)),(-1,(n,n,2,3))]
    def read(vs):return sum(s*mono(vs,q) for s,q in mu)
    vals=[F(0)]*9
    for coeff,d,word in fullcoeff():
        if not any(coeff):continue
        scal=1;denom=1;vs=[]
        for k,p in word:
            denom*=den[k]
            if k=='s':scal=scal*ZZ[p]
            else:vs.append(forms[k][:,p])
        vs+= [forms['tau']]*(4-d)
        val=F(sum(np.broadcast_to(scal*read(vs),720)),denom)
        for i,q in enumerate(coeff):vals[i]-=q*val
    if source:
        for A in V.J.tri[:10]:
            B=tuple(i for i in range(6) if i not in A)
            sides=[[ss[6*i+j] for i,j in combinations(w,2)] for w in (A,B)];m=sum(sides[0])
            assert m and m==sum(sides[1]);src=sum(2*prod(a)-m*sum(x*y for x,y in combinations(a,2)) for a in sides)
            vals[0]-=src*sum(read([forms['raw'][:,36*i+6*j+k]]*4) for i,j,k in (A,B))/(2*m*den['raw']**4)
    return [v*mul for v in vals]
def main():
    controls();out=[]
    for seed in [137,142]:
        l,t=M.m.frame(6,seed);rows=[]
        for changed in ((3,4),(2,5)):
            vals=calc(l,t,changed)
            other=[i for i in range(2,6) if i not in changed]
            norm=M.m.br(t[0],t[1])**6*M.m.br(l[other[0]],l[other[1]])**2
            rows.append([v/norm for v in vals])
        # For a U4 and Spin7 invariant six-wave vertex only the SO8 metric
        # square remains at four holes, so all pair placements have one value.
        assert rows[0][1:3]==rows[1][1:3]
        out.append([[str(q) for q in r] for r in rows])
    return dict(seeds=[137,142],normalized_rows=out)
if __name__=='__main__':print(json.dumps(main(),indent=2))
