"""Prime part of ten-plane jumps and the soft CJS gravitino symbol on the physical screen."""
from collections import Counter
from fractions import Fraction as F
from itertools import permutations
from math import factorial, prod
from hashlib import sha256
from pathlib import Path
import json
import sys
import hard_raw_line as raw
import passive_flux as phys

HERE = Path(__file__).resolve().parent

def reduce(f,p):
    f=F(f)
    return f.numerator*pow(f.denominator,-1,p)%p

def parts(n,m):
    if m==1:
        yield (n,)
        return
    for j in range(n+1):
        for rest in parts(n-j,m-1):
            yield (j,)+rest

def gaussian(power):
    # Wick with density exp(-u^2).
    if power%2:
        return F(0)
    r=power//2
    return F(factorial(2*r),4**r*factorial(r))

def rising(a,n):
    return prod(a+i for i in range(n))

def shell():
    checks=0
    for p in (7,11,13,17,19,23,29):
        for s in range(5):
            I=p+1+s
            for r in range(I-5):
                for a in range(r+1):
                    wik=gaussian(2*a)*gaussian(2*(r-a))
                    direct=F(p*factorial(I-6-r),factorial(I-1))*wik
                    sphere=F((-1)**(s+r),factorial(s)*factorial(4-s)*rising(5-s,r))*wik
                    assert reduce(direct,p)==reduce(sphere,p)
                    checks+=1
    return checks

def shuffle(a,b):
    if not a or not b:
        yield a+b
        return
    for c in shuffle(a[1:],b):
        yield a[:1]+c
    for c in shuffle(a,b[1:]):
        yield b[:1]+c

def word(w,order,p):
    prefix=0
    den=1
    for i in order[:-1]:
        prefix+=w[i]
        den=den*prefix%p
    return pow(den,-1,p)

def lie_shuffle():
    n=0;p=11;m=5
    for alpha in parts(p-m,m):
        w=tuple(a+1 for a in alpha)
        for L in range(1,5):
            for a in permutations(range(L)):
                for b in permutations(range(L,m)):
                    assert sum(word(w,o,p) for o in shuffle(a,b))%p==0
                    n+=1
    return n

def soft_spin():
    # All 352 external vector-spinor columns and all redundant physical boson basis columns.
    basis=[z for odd,z in phys.basis() if not odd]
    p=tuple(F(i==4) for i in range(11))
    tested=active=0
    for mu in range(11):
        for mask in range(32):
            if (HERE/'STOP').exists():
                raise SystemExit('STOP')
            psi=((32*mu+mask,1),)
            for z in basis:
                J=raw.lin(z,((4,1),),lambda a,b:raw.mcol(psi,a,b,False))
                result=phys.screen(raw.lin(J,((4,1),),raw.r.prop),True)
                target=phys.s.add((648,phys.charge(z,False,{mask:1},1))) if mu==9 else {}
                assert result==target,(mu,mask,z)
                active+=bool(result)
                tested+=1
    return tested,active

def archived():
    results={}
    for name in ('hard-first-rarita.json','hard-first-marked.json','hard-first-twice-marked.json'):
        tab=json.loads((HERE/name).read_text())
        census=Counter()
        example=None
        for *index,x in tab['components']:
            q=F(x)
            pole=0
            while q.denominator%11==0:
                q*=11
                pole+=1
            census[pole]+=1
            if pole and example is None:
                example=dict(index=index,value=x,leading=reduce(q,11))
        results[name]=dict(counts=dict(census),first=example)
    return results

def main():
    a=shell()
    b=lie_shuffle()
    print('shell',a,'shuffle',b,flush=True)
    c,d=soft_spin()
    out=dict(shell=a,shuffle=b,spin_columns=c,spin_nonzero=d,archived=archived())
    files=(Path(__file__),HERE/'hard_raw_line.py',HERE/'hard_field_transfer.py',HERE/'passive_flux.py',
           HERE/'bottom_susy.py',HERE/'rs_null_flux.py',*(HERE/n for n in out['archived']))
    out['input_sha256']={f.name:sha256(f.read_bytes()).hexdigest() for f in files}
    print(json.dumps(out,indent=2),flush=True)
    if '--save' in sys.argv:
        (HERE/'prime-shell-transport.json').write_text(json.dumps(out,indent=2)+'\n',encoding='ascii')
if __name__=='__main__':
    main()
