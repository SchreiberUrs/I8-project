"""Fix the phase and degree scale between the unit Gram and unnormalized Fourier fibres."""
from itertools import combinations,product
from fractions import Fraction as Q
import json
import numpy as np
import five_fourier_read as F
import five_angular_fibre as E
B=F.B

def star(m):
    ans=0;sign=1
    for species in range(4):
        w=(m>>(4*species))&15;v=15
        for i in range(4):
            if not w>>i&1:continue
            j=(i+2)%4;sign*=(-1)**((v% (1<<j)).bit_count())*(1 if i<2 else -1);v^=1<<j
        ans|=v<<(4*species)
    return ans,sign

def local(i,j,s):
    pairs=[i,j,i+8,j+8]
    w={1<<i:1,1<<j:1j*s};w8={1<<(i+8):1,1<<(j+8):1j*s}
    b={i:1,j:-1j*s}
    coeff={k:{} for k in range(16)}
    for state in range(16):
        z=B.wedge(w,w8)
        for a in range(4):
            if state>>a&1:
                op=F.slot([a%2==0,a%2==1],b)
                z=F.ins(op,z) if a<2 else B.wedge({1<<k:x for k,x in op.items()},z)
        for k,x in z.items():
            m=sum(1<<t for t,v in enumerate(pairs) if k>>v&1)
            coeff[m][state]=x
    return coeff

def transform(poly):
    out={};packs=[local(*r) for r in F.pairs]
    for mask,c in poly.items():
        choices=[];seq=[]
        for rule,(i,j,s) in zip(packs,F.pairs):
            pos=(i,j,8+i,8+j);ids=[k for k in pos if mask>>k&1];seq+=ids
            m=sum(1<<a for a,k in enumerate(pos) if mask>>k&1);choices.append(rule[m].items())
        sg=F.W.H.parity(seq)
        for tup in product(*choices):
            m=0;x=complex(sg)
            for k,(st,y) in enumerate(tup):m|=st<<(4*k);x*=y
            B.add(out,m,c*int(x.real) if not x.imag else c*x)
    res={}
    for m,x in out.items():
        if not x:continue
        if isinstance(x,complex):assert not x.imag and int(x.real)==x.real;x=int(x.real)
        res[m]=Q(x,2**m.bit_count())
    return res

def main():
    phi=B.phi
    pol={a|(b<<8):x*y for a,x in phi.items() for b,y in phi.items()}
    res=transform(pol);p=1009
    assert res[0] and res[65535] and set(m.bit_count() for m in res)=={0,4,8,12,16}
    old=[np.zeros((65536,1),dtype=np.int32) for i in range(5)]
    for k,x in res.items():old[k.bit_count()//4][k]=int(x.numerator%p)*pow(int(x.denominator%p),-1,p)%p
    broken=[E.broken(x,p)[:,0] for x in old]
    scales=[]
    for factor in range(1,p):
        if not np.any(sum(pow(factor,i,p)*v for i,v in enumerate(broken))%p):scales.append(factor)
    assert scales==[4]
    rr=np.zeros((65536,1),dtype=np.int32)
    for k,x in res.items():
        s=x*4**(k.bit_count()//4);assert s.denominator==1
        rr[k]=int(s)
    assert not E.broken(rr,1000003).any() and np.max(abs(rr))<1000003//16
    body=json.loads((F.P.root/'six-five-plane-all-states-428.json').read_text());par=[]
    for sector in ('seed','exchange'):
        f={int(m):Q(x)*4**(int(m).bit_count()//4) for m,x in body[sector].items()}
        vals={}
        for m,x in f.items():
            k,s=star(m);kk,ss=star(k);assert kk==m and s*ss==1
            vals.setdefault(m.bit_count(),set()).add(str(Q(s*f.get(k,0),x)))
        par.append({k:sorted(z) for k,z in vals.items()})
    print('dense order-two normalized conjugacy ratios',par,flush=True)
    print('rescaled order-four blocks for unit broken generator',scales,'old Fourier reads',res[0],res[65535],flush=True)
    data=dict(unit_scale_per_fourier_quartet_mod_1009=scales,extremes=[str(res[0]),str(res[65535])],support=len(res),dense_conjugacy=par)
    (F.P.root/'seven-fock-calibration.json').write_text(json.dumps(data,indent=1))

if __name__=='__main__':main()
