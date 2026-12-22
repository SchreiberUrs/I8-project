"""Direct gamma-traced gravitino equation on the explicitly reconstructed wave, using the background supercovariant derivative."""
from charged_spin_reconstruction import *
@lru_cache(None)
def blade3(a,b,c):
    t=r.dual(a);seq=(t,b,c)
    if len(set(seq))<3:return ()
    sg=(-1)**sum(i>j for k,i in enumerate(seq) for j in seq[k+1:])
    return ((1<<t|1<<b|1<<c,sg),)

def rs_term(D):
    out=defaultdict(Q)
    for (b,c),eps in D.items():
        for a in range(11):
            for m,t in blade3(a,b,c):
                for u,x in G['slash']({m:t},eps).items():out[a,u]+=x
    return clean(out)

def rs_components(spin):
    return {k:row for k in range(11) if (row:={u:v for (i,u),v in spin.items() if i==k})}
def kinetic(q,R):
    return rs_term({(b,c):{u:t*x for u,x in row.items()} for b,t in enumerate(q) if t for c,row in rs_components(R).items()})
def pauli(F,R):
    D={}
    for c,row in rs_components(R).items():
        T=fluxT(F,row)
        for b,rw in rs_components(T).items():D[b,c]=rw
    return rs_term(D)
def test(idx,ori,axis):
    d=json.loads((hc.HERE/'clebsch-regular-detector.json').read_bytes());rho=d['charged_recoil']['covector']
    W=list(fields(d,idx));mom=[h+(0,)*6 for h,c in W];F=[wedge(q,c) for q,(h,c) in zip(mom,W)]
    E=[tuple(int(k==i or k==3+j) for k in range(6)) for i,j in product(range(3),repeat=2)]
    spin=solve_spin(idx,ori,axis,2);k=rotmom(hc.geom()[9-ori],rho)
    cnt=Counter();zero=(0,)*6
    for z,R in spin.items():
        deg=sum(z[:3])
        if not deg:q=k
        else:
            i=next(i for i,ez in enumerate(E) if sub(z,ez) in spin)
            if deg==1:q=momentum(k,mom[i],1)
            else:
                j=E.index(sub(z,E[i]));q=momentum(momentum(k,mom[i],1),mom[j],1)
        lin=kinetic(q,R);cur=defaultdict(Q)
        for i,ez in enumerate(E):
            zi=sub(z,ez)
            if zi in spin and spin[zi]:inc(cur,pauli(F[i],spin[zi]))
        cur=clean(cur);rem=sums((1,lin),(1,cur))
        if rem:raise ArithmeticError((deg,z,next(iter(rem.items())),len(lin),len(cur)))
        cnt[deg,'keys']+=1;cnt[deg,'kinetic']+=bool(lin);cnt[deg,'pauli']+=bool(cur)
    print('direct gamma-traced Rarita equation [keys,kinetic,Pauli] at degrees 0,1,2',[[cnt[j,k] for k in ('keys','kinetic','pauli')] for j in range(3)],flush=True)
if __name__=='__main__':
    import sys
    test(*map(int,sys.argv[1:4]))

