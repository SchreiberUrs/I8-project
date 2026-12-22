"""First-prime Lie word on actual CJS field indices, including a moving transverse four-form source."""
from collections import defaultdict,Counter
from itertools import combinations
from pathlib import Path
from hashlib import sha256
import sys,json
import hard_pauli as hp
raw,B,r=hp.raw,hp.B,hp.r
HERE=Path(__file__).resolve().parent
PRIME=11

def mod(z):
    return {j:a%PRIME for j,a in z.items() if a%PRIME}

def scale(z,t):
    return {j:(a*t)%PRIME for j,a in z.items() if (a*t)%PRIME}

def sumvec(*zs):
    a=defaultdict(int)
    for z in zs:
        for j,x in z.items():a[j]+=x
    return mod(a)

def step(fields,label,odd,P,z,dz):
    kind,F,fd=fields[label]
    if kind:
        assert not odd
        M=lambda X,V:raw.lin(X,V,lambda a,b:raw.mcol(F,a,b,False))
        J=M(z,P)
        dJ=sumvec(M(dz,P),M(z,raw.normal))
        v=raw.lin(J,P,r.prop)
        dv=sumvec(raw.lin(dJ,P,r.prop),raw.lin(J,raw.normal,r.prop))
        den=324*fd
    elif odd:
        V=lambda X:r.operate(X,lambda b:raw.vcol(F,b))
        J=V(z)
        v=raw.lin(J,P,r.prop)
        dv=sumvec(raw.lin(V(dz),P,r.prop),raw.lin(J,raw.normal,r.prop))
        den=-324*fd
    else:
        v=raw.bos(z,F,P,P)
        dv=sumvec(raw.bos(dz,F,P,P),raw.bos(z,F,raw.normal,raw.normal))
        den=6*fd
    return scale(v,pow(den,-1,PRIME)),scale(dv,pow(den,-1,PRIME))

def source(P,blade):
    z=defaultdict(int)
    for a,c in P:
        for j,b in B.interior(a,blade): z[j]+=b*c
    return mod(z)

def current(fields,labels,w,P,blade):
    state={0:(source(P,blade),source(raw.normal,blade))}
    for mask in range(1,1<<len(labels)):
        num=[];dnum=[]
        for i,label in enumerate(labels):
            if not mask>>i&1:continue
            rem=mask^(1<<i)
            z,dz=state[rem]
            odd=any(rem>>j&1 and fields[l][0] for j,l in enumerate(labels))
            v,dv=step(fields,label,odd,P,z,dz)
            num.append(v);dnum.append(dv)
        wt=sum(w[i] for i in range(len(labels)) if mask>>i&1)%PRIME
        factor=pow(wt,-1,PRIME) if wt else 1
        state[mask]=(scale(sumvec(*num),factor),scale(sumvec(*dnum),factor))
    return state[(1<<len(labels))-1]

def test(z,dz,P):
    p=dict(P)
    k=p[4]%PRIME
    lam={m:z.get(4*32+m,0)*pow(k,-1,PRIME)%PRIME for m in range(32)}
    dlam={m:dz.get(4*32+m,0)*pow(k,-1,PRIME)%PRIME for m in range(32)}
    for i in range(11):
        for m in range(32):
            if (z.get(32*i+m,0)-p.get(i,0)*lam[m])%PRIME:
                return False
            if (dz.get(32*i+m,0)-p.get(i,0)*dlam[m]-int(i==10)*lam[m])%PRIME:
                return False
    return True

def main():
    h,fields=raw.prepare(0,0,0)
    data=Counter();examples=[]
    labels=hp.D
    for coords in ((1,2,3,4,2),(2,1,4,3,1)):
        P=tuple(enumerate(coords))
        for w in ((3,2,2,2,2),(7,1,1,1,1),(1,3,2,4,1)):
            for blade in combinations(range(11),4):
                if (HERE/'STOP').exists(): raise SystemExit('STOP')
                z,dz=current(fields,labels,w,P,blade)
                ok=test(z,dz,P)
                data['tested']+=1
                data['nonzero_value']+=bool(z)
                data['nonzero_derivative']+=bool(dz)
                data['longitudinal_to_first_order']+=ok
                if (z or dz) and len(examples)<3:
                    examples.append(dict(p=coords,w=w,blade=blade,value=list(z.items())[:3],slope=list(dz.items())[:3],longitudinal=ok))
            print(coords,w,dict(data),flush=True)
    out=dict(counts=data,examples=examples,inputs={f.name:sha256(f.read_bytes()).hexdigest() for f in
        (Path(__file__),HERE/'prime_shell_transport.py',HERE/'hard_pauli.py',HERE/'hard_raw_line.py')})
    print(json.dumps(out,indent=2))
    if '--save' in sys.argv:
        (HERE/'prime-mixed-gauge.json').write_text(json.dumps(out,indent=2)+'\n',encoding='ascii')
if __name__=='__main__':main()
