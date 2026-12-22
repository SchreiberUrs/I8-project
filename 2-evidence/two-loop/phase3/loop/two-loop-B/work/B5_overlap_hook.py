"""Pull the q=6 pure-orbit term onto a rank-two ghost flag and pair its endpoint."""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations, permutations
from math import factorial,prod
from pathlib import Path
import json,sys
ARCH = Path(str(__import__('pathlib').Path(__file__).resolve().parents[3]/'vendor/Codex/2026-11-08/continue-the-i8-deformation-proof-project/work'))
sys.path.insert(0,str(ARCH))
import seven_noncartan_hooks as H
A,M,P = H.A,H.M,H.P
pairs=list(combinations(range(4),2))
dual=(2,3,0,1,4)
topce=sum(1<<i for i in (1,2,3,7,8,9))
assert topce==910
vac = sum(1<<i for i in (0,1,2,6,7,8,12,13,14))

def chi1(mask,i,a,b):
    return M.chi(mask,i,a,b)
def basis():
    out={}
    for a in (1,2,3):
        cc,dd=[k for k in (1,2,3) if k!=a]
        for i in range(4):
            s,c=chi1(vac,dual[i],cc,dd)
            c*=M.eps((0,a,cc,dd))
            assert chi1(s,i,0,a)==(vac,c)
            out[s]=(a,i,c)
    return out
basis1=basis()

@cache
def rot(mask):
    # exp(-Spin(N)), N e4=e2, N e0=-e4.
    cur={mask:F(1)}; out=cur.copy()
    for n in range(1,8):
        nx={}
        for s,v in cur.items():
            for aa,bb in pairs:
                cc,dd=[i for i in range(4) if i not in (aa,bb)]
                a=chi1(s,4,cc,dd)
                b=chi1(a[0],2,aa,bb) if a else None
                if b:M.add(nx,b[0],-v*M.eps((aa,bb,cc,dd))*a[1]*b[1]/n)
        if not nx:break
        for s,v in nx.items():M.add(out,s,v)
        cur=nx
    else:raise ArithmeticError('Unexpected flavour nilpotence')
    return out
def prod_poly(x,y):
    out={}
    for k,c in x.items():
        for j,v in y.items():M.add(out,tuple(sorted(k+j)),c*v)
    return out
def plus(x,y,scale=1):
    out=x.copy()
    for k,v in y.items():M.add(out,k,v*scale)
    return out
def coordinates(n):
    y=[[{(4*(a-1)+i,):F(1)} if i<4 and a else ({():F(1)} if (i,a)==(4,0) else {}) for a in range(4)] for i in range(5)]
    gy=[list(row) for row in y]
    for a in range(4):
        gy[2][a]=plus(plus(y[2][a],y[4][a]),y[0][a],F(-1,2))
        gy[4][a]=plus(y[4][a],y[0][a],-1)
    fs={22:(2,3,4),26:(2,3,4,1),30:(2,3,4,1,0)}[n]
    coord=[gy[i][a] for i in fs for a in range(4)]
    for a,b in M.gp:
        v={}
        for i in range(5):v=plus(v,prod_poly(y[i][a],y[dual[i]][b]))
        coord.append(v)
    return coord
@cache
def mono_restrict(e):
    co=coordinates(len(e));out={():F(1)}
    for k,n in enumerate(e):
        for _ in range(n):out=prod_poly(out,co[k])
        if not out:break
    return out

def column_block(index):
    dat=json.loads((ARCH/'seven-exact-target-8-1.json').read_bytes())['columns'][index]
    lam,pi,sig=[tuple(dat[k]) for k in ('lam','pi','sig')]
    if lam[0]<6:return []
    ps=P.highest(lam,pi,A.C.orbital(lam)[pi])
    s=A.highest(lam,sig,6,9)[dat['spin']];p=ps[dat['poly']]
    if dat['depth']:
        cs=H.K.highest_pairs(p,s,pi,sig,(8,1),A.C.tensor_char(pi,H.irr(sig))[(8,1)])[0]
        return H.K.paired_terms(cs[dat['cg']])
    return P.paired(p,s)

def terms(block):
    out={}
    for p,s,n in block:
        if not p or P.weight(next(iter(p)))[0]!=6:continue
        form={}
        for (mask,cm),v in s.items():
            if cm==topce:
                for r,w in rot(mask).items():
                    if r<4096:M.add(form,r,w*v/n)
        if not form:continue
        pol={}
        for e,z in p.items():pol=plus(pol,mono_restrict(e),z)
        assert all(len(m)==4 for m in pol)
        for mask,f in form.items():
            for a in (1,2,3):
                for i in range(4):
                    x=chi1(mask,i,0,a)
                    if not x:continue
                    r,sg=x
                    for b in (1,2,3):
                        r,h=chi1(r,4,b,0);sg*=h
                    if r not in basis1:continue
                    aa,j,sgn=basis1[r]
                    for mon,v in pol.items():
                        k=(aa,j,tuple(sorted(mon+(4*(a-1)+i,))))
                        M.add(out,k,f*sg*sgn*v)
    return out

def val(row,fl):return 4*(row-1)+fl
def harmonic(j,k):
    out={}
    for i in range(4):
        cols=[l for l in range(4) if l!=i]
        for p in permutations(cols):
            z=(-1)**i*M.eps(p)
            det=[val(a,f) for a,f in zip((1,2,3),p)]
            for a,b,c in permutations((1,2,3)):
                m=tuple(sorted(det+[val(b,j),val(c,k)]))
                M.add(out,(a,i,m),z*M.eps((a,b,c)))
    return out
def inner(x,y):
    return sum(c*y.get(key,0)*prod(factorial(v) for v in Counter(key[2]).values()) for key,c in x.items())
def main(index):
    w=terms(column_block(index));reads=[inner(harmonic(j,k),w) for j,k in pairs]
    print(index,len(w),[str(v) for v in reads],flush=True)
    return reads
if __name__=='__main__':
    for idx in map(int,sys.argv[1:] or ['0']):main(idx)
