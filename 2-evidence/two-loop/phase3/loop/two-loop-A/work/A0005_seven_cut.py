"""Strict four-plane two-loop cut from the CJS three-point Ward tensor and EH cubic."""
from fractions import Fraction as F
from itertools import combinations,product
from math import prod
from pathlib import Path
from hashlib import sha256
import json
from gravity_cubic_cost import cubic

def det(a,b): return a[0]*b[1]-a[1]*b[0]
def add(a,x,b,y): return tuple(x*v+y*w for v,w in zip(a,b))
def scale(a,s): return tuple(s*v for v in a)
def reverse(k): return scale(k[0],-1),k[1]
def dot(k,l): return F(1,2)*det(k[0],l[0])*det(k[1],l[1])

LA=[(1,0),(0,1),(1,1),(1,-1)]
ST=[(-3,-3),(1,3),(1,0),(2,3)]
EXT=list(zip(LA,ST))
# Internal indices 4..10. U-A-B-V and U-D-C-V with a seventh edge U-V.
VTX=[[(4,1),(7,1),(10,1)],[(0,1),(4,-1),(5,1)],[(1,1),(5,-1),(6,1)],
     [(3,1),(7,-1),(8,1)],[(2,1),(8,-1),(9,1)],[(6,-1),(9,-1),(10,-1)]]
TYPES=['M','A','M','A','M','A']

def cut(w):
    mom=EXT[:]
    for i,j in [(0,1),(3,2)]:
        a=F(det(ST[i],ST[j]),det(w,ST[j]))
        t=F(det(ST[i],w),det(w,ST[j]))
        mom += [(scale(LA[i],a),w),(scale(LA[i],t),ST[j]),(add(LA[i],t,LA[j],-1),ST[j])]
    mom += [(add(mom[4][0],-1,mom[7][0],-1),w)]
    return mom

def wedge(p,q):
    v={}
    for a,aa in p.items():
        for b,bb in q.items():
            if a&b:
                continue
            inversions=sum((b&((1<<i)-1)).bit_count() for i in range(a.bit_length()) if a>>i&1)
            key=a|b
            v[key]=v.get(key,0)+(-1)**inversions*aa*bb
    return {k:x for k,x in v.items() if x}

EH=cubic()[1]
def eh(p,negative):
    # Null polarization vectors are unnormalized by sqrt(2). Each carries a
    # spinor denominator; the CJS metric polarization is their symmetric square.
    qr=next((z,z+1) for z in range(1,12) if all(det((z,z+1),v[0]) for v in p))
    qs=next((z+3,z) for z in range(1,12) if all(det((z+3,z),v[1]) for v in p))
    es=[(k[0],scale(qs,F(1,det(k[1],qs)))) if i in negative else
        (scale(qr,F(1,det(qr,k[0]))),k[1]) for i,k in enumerate(p)]
    vec={t+str(i+1):x for t,arr in [('p',p),('u',es)] for i,x in enumerate(arr)}
    return sum(c*prod(dot(vec[x],vec[y]) for x,y in m) for m,c in EH.items())

def run(w,negative):
    allmom=cut(w)
    total={0:1}; denom=1; ehs=[]; terms=[]
    for legs,typ in zip(VTX,TYPES):
        p=[allmom[i] if s==1 else reverse(allmom[i]) for i,s in legs]
        for a,b in product(range(2),repeat=2):
            assert sum(k[0][a]*k[1][b] for k in p)==0
        m=0 if typ=='M' else 1
        brackets=[det(p[i][m],p[(i+1)%3][m]) for i in range(3)]
        assert all(brackets) and not any(det(p[i][1-m],p[(i+1)%3][1-m]) for i in range(3))
        denom*=prod(brackets)**2
        if typ=='M':
            local=wedge(*[{1<<i:particle[0][a] for (i,s),particle in zip(legs,p)} for a in range(2)])
            neg=[0,1]
            amp=F(brackets[0]**8,prod(brackets)**2)
        else:
            local={1<<i:brackets[(j+1)%3] for j,(i,s) in enumerate(legs)}
            neg=[2]
            amp=F(brackets[0]**8,prod(brackets)**2)
        ehs.append(eh(p,neg)/amp)
        total=wedge(total,local)
        terms.append(local)
    target=sum(1<<i for i in list(negative)+list(range(4,11)))
    value=F(total.get(target,0)**8,denom)
    k,l=sorted(set(range(4))-set(negative))
    i,j=negative
    K4=det(LA[i],LA[j])**4*det(ST[k],ST[l])**4
    s=2*dot(EXT[0],EXT[1])
    assert value==K4*s*s,(value,s,K4)
    # Each flavor term has an occupation choice at every trivalent vertex.
    surviving=0
    for choices in product(*(v.keys() for v in terms)):
        z=0
        for choice in choices:
            if z&choice:
                break
            z|=choice
        else:
            if z==target:
                surviving+=1
    return value,surviving,ehs

def main():
    runs=[]
    for w in [(0,1),(2,1),(1,-1)]:
        for neg in combinations(range(4),2):
            v,n,ratios=run(w,neg)
            assert len(set(ratios))==1 and ratios[0]
            runs.append((w,neg,str(v),n,str(ratios[0])))
    print(json.dumps(dict(script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
         input_EH_sha256=sha256(Path(__file__).with_name('gravity_cubic_cost.py').read_bytes()).hexdigest(),
         runs=runs),indent=2))

if __name__=='__main__':
    main()
