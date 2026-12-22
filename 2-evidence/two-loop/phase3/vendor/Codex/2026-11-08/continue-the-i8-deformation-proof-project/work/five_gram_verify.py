"""Deterministic rational Gram certificate by exact height and all-component prime replay."""
from fractions import Fraction as Q
from math import lcm,prod,ceil
import json,sys,numpy as np
import five_final_frames as F
import five_complete_jets as J
import geometric_trace_solve as GS
E=J.E;root=J.root
def inputs():
    rr=json.loads((root/'five-gram-solution.json').read_text());sol=[Q(0)]*139
    for k,v in zip(rr['columns'],rr['solution']):sol[k]=Q(v)
    inj=json.loads((root/'five-final-injection.json').read_text());degrees={i:0 for i in inj['used']['0']}
    degrees.update({i:1 for i in inj['used']['1']});return sol,degrees
def height(seed,d,sol,tabs):
    U,K,D,A,T,_=F.frame(seed);R0=D.T@J.K.Ji.T
    iv=np.array([[1,-1,0,0],[0,1,0,0],[0,0,1,-1],[0,0,0,1]],dtype=object)
    assert np.array_equal(U[0]@K@iv,np.eye(4,dtype=int))
    R1=(-K@iv@U[1]@D).T@J.K.Ji.T
    ell=int((abs(U[0])+d*abs(U[1])).max());r=int((abs(R0)+d*abs(R1)).max())
    assert min(ell,r)>=1
    sm=48*ell**4
    bd={'s':sm,'V':120*(2*ell**2)**5}
    for k,h in zip('TCDE',(0,1,2,2)):bd[k]=2*5760*16**h*ell**(4+2*h)*r**2
    for k,h in zip('YZ',(0,1)):bd[k]=6*120**2*32*16**h*ell**(8+2*h)*r**2
    n=0;ct=0
    for b,sect in enumerate(tabs):
        for _,tab in sect:
            vel=prod(bd[k] for k,_ in tab)
            if b in (1,3):vel*=8**(sum(k in 'TCDE' for k,_ in tab)//2)
            ct+=720*ceil(abs(sol[n]))*vel;n+=1
    src=220*sm**3*bd['T']**4*(1+3*sm if d else 1)
    br=lambda m:m[0,:,None]*m[1,None,:]-m[1:,None,:].reshape(6,1)*m[0,None,:].reshape(1,6)
    # Standard angle-square product and the physical pair Pfaffian differ by one common sign.
    s=br(A)*br(T);mass=lcm(*(abs(int(sum(s[e] for e in J.combinations(z,2)))) for z in J.tri[:10]))
    den=2*16*1920*lcm(*(x.denominator for x in sol))*mass**(d+1)
    # 8 bounds harmonic projection; the broken operator has at most 8 summands per mask.
    h=den*8*(544 if d else 8)*(ct+src)
    return h,den,ell,r
def op(p):
    dat={};bs=[]
    for b,n in enumerate((1,35,105,35,1)):
        v,q,iv=E.point_basis(b,n,p);idx,mat=E.fock(b,v,p);bs.append((idx,mat,iv));dat[f'q{b}']=q
    return dat,bs
def raw(a,bs,p):
    z=np.zeros((65536,1),dtype=np.int32);pos=0
    for inds,mat,iv in bs:
        n=len(iv);co=iv@a[pos:pos+n]%p;pos+=n;z[inds,0]=mat.astype(np.int64)@co%p
    return z
def run(worker,stride,limit):
    sol,ds=inputs();tabs=J.tables();bounds={seed:height(seed,d,sol,tabs) for seed,d in ds.items()}
    fp=root/f'five-gram-replay-{worker}.json';out=json.loads(fp.read_text()) if fp.exists() else {}
    strengths={k:1 for k in ds}
    for f in root.glob('five-gram-replay-*.json'):
        for pp,seeds in json.loads(f.read_text()).items():
            for seed in seeds:strengths[seed]*=int(pp)
    pp=[1009] if limit==1 else GS.primes()
    for j,p in enumerate(pp):
        if limit!=1 and (j%stride!=worker or str(p) in out):continue
        needed=[s for s in ds if strengths[s]<=2*bounds[s][0] and bounds[s][1]%p]
        if not needed:break
        operator,bs=op(p);c=np.array([x.numerator*pow(x.denominator,-1,p)%p for x in sol],dtype=np.int64);passed=[]
        for seed in needed:
            try:
                input0=tuple(np.array(v%p,dtype=np.int64) for v in F.frame(seed)[:3])
                w=J.calc(tabs,operator,input0,p,ds[seed])
            except (AssertionError,ValueError,StopIteration):continue
            for d in range(ds[seed]+1):
                v=raw((w[d,:,:139]@c-w[d,:,139])%p,bs,p);z=E.broken(v,p)
                if d:z=(E.broken(E.broken(z,p),p)-4*z)%p
                if np.any(z):raise RuntimeError((seed,p,d,np.flatnonzero(z)[:5]))
            strengths[seed]*=p;passed.append(seed)
        out[str(p)]=passed;tmp=fp.with_suffix('.tmp');tmp.write_text(json.dumps(out,separators=(',',':')));tmp.replace(fp)
        print('worker',worker,'prime',p,'all-component frames',len(passed),flush=True)
        if limit==1 or len(out)>=limit:break
        # Refresh across workers on the fixed cadence of one prime.
        strengths={k:1 for k in ds}
        for f in root.glob('five-gram-replay-*.json'):
            for prime,seeds in json.loads(f.read_text()).items():
                for seed in seeds:strengths[seed]*=int(prime)
def report():
    sol,ds=inputs();tabs=J.tables();rows=[]
    for seed,d in ds.items():
        h,den,ell,r=height(seed,d,sol,tabs)
        primes=sorted({int(prime) for f in root.glob('five-gram-replay-*.json') for prime,seeds in json.loads(f.read_text()).items() if seed in seeds})
        assert all(den%p for p in primes)
        m=prod(primes);rows.append(dict(seed=seed,d=d,ell=ell,r=r,height=str(h),denominator_multiple=str(den),primes=primes,modulus=str(m),verified=m>2*h))
    ok=all(v['verified'] for v in rows)
    print('frames',len(rows),'verified',sum(v['verified'] for v in rows),'max bits',max(int(v['height']).bit_length() for v in rows),'min modulus bits',min(int(v['modulus']).bit_length() for v in rows))
    if ok:(root/'five-gram-global-rational-certificate.json').write_text(json.dumps(dict(all_verified=True,rows=rows),indent=1))
if __name__=='__main__':
    if sys.argv[1]=='report':report()
    else:run(*map(int,sys.argv[1:4]))
