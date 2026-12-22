"""Exact multi-Taylor restrictions of the complete one-origin sign sections."""
from B5_soft_longitudinal_probes import fmpz_mat
from B5_soft_hook_sections import Hook
from itertools import permutations,combinations,product
from math import gcd,prod
from functools import reduce
from pathlib import Path
from hashlib import sha256
import numpy as np,json,sys
W=Path(__file__).parent
def parity(p):return (-1)**sum(a>b for i,a in enumerate(p) for b in p[i+1:])
def det(a):
    return sum(parity(p)*prod(a[i][j] for i,j in enumerate(p)) for p in permutations(range(len(a))))
def brackets(cap,ls,aux):
    # The three hard labels receive the same compensator in each row.
    # Multiplying all four homogeneous rows by 3 clears every denominator.
    pp=np.zeros((4,2,6),dtype=np.int64);pp[0,:,:3]=[[3,0,-3],[0,3,-3]]
    for i,ray in enumerate(ls):
        for u,h in enumerate(ray):pp[1+i,u,:3]=-h;pp[1+i,u,3+i]=3*h
    aa=np.zeros((2,6),dtype=np.int64)
    for u,rs in enumerate(aux):aa[u,:3]=-sum(rs);aa[u,3:]=3*np.array(rs)
    family=Hook(6);cc=list(product(*(range(h+1) for h in cap)));ids={x:i for i,x in enumerate(cc)}
    def single(ss):
        out=np.zeros(len(cc),np.int64)
        for i,j in product(range(4),repeat=2):
            ex=tuple(int(i==t)+int(j==t) for t in (1,2,3))
            if ex not in ids:continue
            out[ids[ex]]+=det([pp[i,0,list(ss)],pp[j,1,list(ss)],*aa[:len(ss)-2,list(ss)]])
        return out
    ix=[family.i2,family.i3,family.i4];sg=[family.s2,family.s3,family.s4]
    tables=[]
    for p,s,sets in zip(ix,sg,(family.two,family.three,family.four)):
        tt=np.stack([single(q) for q in sets]);ts=[]
        for row,sign in zip(p,s):
            z=tt[row].T*sign
            ts.append([(c,x) for c,x in zip(cc,z) if np.any(x)])
        tables.append(ts)
    return cc,ids,tables,np.array(family.sg)
def evaluate(words,cap,ls,aux,mod=0):
    cc,ix,tt,sg=brackets(cap,ls,aux);steps={}
    for e in cc:
        a=[];b=[]
        for j,v in enumerate(cc):
            q=tuple(x+y for x,y in zip(v,e))
            if q in ix:a.append(ix[q]);b.append(j)
        steps[e]=np.array(a),np.array(b)
    rows=[]
    for ws,tri,quad in words:
        factors=[tt[2][quad],tt[1][tri],*[tt[0][q] for q in ws]]
        ar=np.zeros((len(cc),len(sg)),np.int64);ar[0]=sg
        for fs in factors:
            # Exact preflight bound, including the sum over monomials.
            if not mod and ar.dtype!=object:
                b=int(np.max(np.abs(ar)))*sum(int(np.max(np.abs(f))) for e,f in fs)
                if b>=2**62:ar=ar.astype(object)
            new=np.zeros_like(ar)
            for e,vec in fs:
                aa,bb=steps[e];new[aa]+=ar[bb]*vec
            ar=new%mod if mod else new
        rows.append(sum(map(int,ar[-1]))%(mod or 1) if mod else sum(map(int,ar[-1])))
    return rows
def main(mode,mod=0):
    p=W/'B5-one-soft-hook.json';doc=json.loads(p.read_bytes());assert doc['source_dimension']==len(doc['words'])==96
    ws=doc['words'];out={}
    def record(tag,cap,ls,aux):out[tag]=evaluate(ws,cap,ls,aux,mod)
    if mode in ('first','all'):
        record('one hard covector', (1,2,3), [(1,0)]*3, ((1,0,0),(0,1,0)))
    if mode=='all':
        for j,ls in enumerate([((1,0),(1,0),(0,1)),((1,0),(0,1),(1,1)),((0,1),(1,1),(1,-1)),((2,1),(1,-1),(1,2))]):
            record('3210 '+str(j),(1,2,3),ls,((1,0,0),(0,1,0)))
        ls=((1,3),(3,1),(-1,2))
        for j,aux in enumerate([((1,1,0),(0,0,1)),((1,0,0),(0,0,1)),((0,1,0),(0,0,1))]):
            record('polar '+str(j),(2,2,2),ls,aux)
        out['3111']=[a-b-c for a,b,c in zip(*(out.pop('polar '+str(j)) for j in range(3)))]
    rez=dict(prime=mod,input_sha256=sha256(p.read_bytes()).hexdigest(),rows=out)
    if not mod:rez['rank']=fmpz_mat(list(out.values())).rank()
    path=W/f'B6-one-origin-corners-{mode}-{mod}.json';path.write_text(json.dumps(rez,indent=1)+'\n')
    print({k:sum(bool(x) for x in row) for k,row in out.items()},rez.get('rank'),flush=True)
if __name__=='__main__':main(sys.argv[1],int(sys.argv[2]) if sys.argv[2:] else 0)

