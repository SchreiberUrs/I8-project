"""Exact ranks for generic primary and primitive product portfolios on one nine-plane.

The full raw Euler calculation up to nine legs is also an independent check on
B15_raw_euler.py. At ten legs a chosen several-degree summand survives the
rank-nine momentum restriction. All reconstruction bounds are explicit.
"""
from itertools import combinations
from math import comb, isqrt
from pathlib import Path
from time import process_time
import argparse
import json
import numpy as np

ROOT=Path(__file__).resolve().parent
DEG=21
CAP=10
HIST=[(h,c,n-h-c) for n in range(1,CAP+1) for h in range(n+1) for c in range(n-h+1)]
RIGID=[x for x in HIST if sum(x)>=2 and x[2]%2==0]
TOP=[x for x in HIST if sum(x)==10]


def prime(n):
    return n>=2 and all(n%j for j in range(2,isqrt(n)+1))


def primes_for(n):
    for k in range(max(1,10000//n),100000//n):
        v=k*n+1
        if prime(v):yield v


def root_of_unity(n,p):
    factors=[k for k in range(2,n+1) if n%k==0 and prime(k)]
    for i in range(2,p):
        a=pow(i,(p-1)//n,p)
        if all(pow(a,n//k,p)!=1 for k in factors):return a
    raise ArithmeticError('root of unity')


def stats(letters,b,p):
    states=np.zeros((CAP+1,DEG+1,b),dtype=np.int64)
    states[0,0]=1
    for n in range(1,CAP+1):
        for k in range(1,n+1):
            for d,a in enumerate(letters[k]):
                j=k*d
                states[n,j:]+=a*states[n-k,:DEG+1-j]
        states[n]=states[n]%p*pow(n,-1,p)%p
    return states


def assignments(hist):
    rest=list(hist);chosen=[]
    for _ in range(4):
        s=max(range(3),key=lambda i:(rest[i],-i))
        assert rest[s]
        chosen.append(s);rest[s]-=1
    f=hist[-1];d=21-(f+1)//2
    return tuple(rest),tuple(chosen),(1,2,3,d-6)


def one_mod(n,p,undifferentiated=False):
    t=process_time()
    coords=list(combinations(range(1,(n+1)//2),5))
    root=root_of_unity(n,p);T=np.asarray([pow(root,i,p) for i in range(n)],dtype=np.int64)
    euler=np.zeros((len(HIST),3),dtype=np.int64);primitive=np.zeros(len(RIGID),dtype=np.int64)
    control=np.zeros(7,dtype=np.int64)
    for start in range(0,len(coords),768):
        if any((d/k).is_file() for d in (ROOT.parent,ROOT.parents[1]) for k in ('STOP','PAUSE')):
            raise RuntimeError('control file')
        x=np.asarray(coords[start:start+768],dtype=np.int64).T;b=x.shape[1]
        measure=np.ones(b,dtype=np.int64)
        for i,a in enumerate(x):
            for u in [a]+[a+v for v in x[:i]]+[a-v for v in x[:i]]:
                measure=measure*(1-T[u%n])%p*(1-T[(-u)%n])%p
        vexp=np.vstack((np.zeros((1,b),dtype=np.int64),x,-x))
        raw=[{} for _ in range(3)];sta=[{} for _ in range(3)]
        for k in range(1,CAP+1):
            ev=T[k*vexp%n];cap=DEG//k;V=ev.sum(axis=0)%p
            ext=np.zeros((12,b),dtype=np.int64);ext[0]=1
            sym=np.zeros((cap+1,b),dtype=np.int64);sym[0]=1
            for a in ev:
                ext[1:]=(ext[1:]+a*ext[:-1])%p
                for j in range(1,cap+1):sym[j]=(sym[j]+a*sym[j-1])%p
            S=np.ones(b,dtype=np.int64)
            for a in x:
                w=k*a*pow(2,-1,n)%n;S=S*(T[w]+T[(-w)%n])%p
            H=(V*V-ext[2])%p;C=ext[3];J=V*S%p
            def shifted(j):
                out=np.zeros_like(sym)
                if j<=cap:out[j:]=sym[:cap+1-j]
                return out
            k2,k3,k4,k5=(shifted(j) for j in (2,3,4,5))
            kinetic=((k2*H-k3*V)%p,(k2*C-k3*ext[2]+k4*V-k5)%p,(shifted(1)*J-k2*S)%p)
            for s,v in enumerate((H,C,J)):
                sign=-1 if s==2 and k%2==0 else 1
                raw[s][k]=sign*(sym*v%p)
                sta[s][k]=sign*((sym*v-kinetic[s])%p)
            if k==1:
                conserved=ext.copy();marks=(V,ext[2],S);letter=(H,C,J)
                ejet=kinetic;hd=sym.copy()
                test=(np.ones(b,dtype=np.int64),V*V%p,C*C%p,S*S%p,
                      ((H-1)*(H-1))%p,ext[2]*ext[2]%p,hd[2]*H%p)
                for j,w in enumerate(test):control[j]+=int((w*measure%p).sum())%p
        R=[stats(z,b,p) for z in raw];E=[stats(z,b,p) for z in sta]
        def families(z):
            F={}
            for c in range(CAP+1):
                for f in range(CAP+1-c):
                    d=DEG-(f+1)//2
                    v=np.zeros((d+1,b),dtype=np.int64)
                    for j in range(d+1):v[j:]+=z[1][c,j]*z[2][f,:d+1-j]
                    F[c,f]=v%p
            return F
        if undifferentiated:
            for letters in [*raw,*sta]:
                for row in letters.values():row[0]=0
            rp=[stats(z,b,p) for z in raw];ep=[stats(z,b,p) for z in sta]
            fr,fs,frp,fsp=map(families,(R,E,rp,ep))
            for i,(h,c,f) in enumerate(HIST):
                if h+c+f!=10:continue
                d=DEG-(f+1)//2
                val=(R[0][h,:d+1]*fr[c,f][::-1]-E[0][h,:d+1]*fs[c,f][::-1]
                     -rp[0][h,:d+1]*frp[c,f][::-1]+ep[0][h,:d+1]*fsp[c,f][::-1]).sum(axis=0)%p
                weighted=val*measure%p
                for j in ([2] if f%2 else [0,1]):euler[i,j]+=int((weighted*marks[j]%p).sum())%p
            continue
        rf,ef=families(R),families(E)
        for i,(h,c,f) in enumerate(HIST):
            g=[2] if f%2 else [0,1]
            if h+c+f<10:
                d=DEG-(f+1)//2
                a=((R[0][h,:d+1]*rf[c,f][::-1]-E[0][h,:d+1]*ef[c,f][::-1]).sum(axis=0))%p
            else:
                undiff,ordered,dd=assignments((h,c,f))
                a=np.ones(b,dtype=np.int64)
                for s,count in enumerate(undiff):a=a*R[s][count,0]%p
                for s,j in zip(ordered[:3],dd[:3]):a=(a*letter[s]%p)*hd[j]%p
                a=a*ejet[ordered[-1]][dd[-1]]%p
            aw=a*measure%p
            for j in g:euler[i,j]+=int((aw*marks[j]%p).sum())%p
        # Multiplication by the Koszul numerator implements the independent total
        # momentum equations modulo translations on n labelled unconstrained jets.
        pf=R[2].copy()
        for j in range(1,12):pf[:,j:]+=(-1)**j*conserved[j]*R[2][:,:DEG+1-j]
        pf%=p
        grouped=families((R[0],R[1],pf))
        for i,(h,c,f) in enumerate(RIGID):
            d=20-f//2
            a=(R[0][h,:d+1]*grouped[c,f][d::-1]).sum(axis=0)%p
            primitive[i]+=int((a*measure%p).sum())%p
    inv=pow(n**5,-1,p)
    red=lambda a:(a%p*inv%p).tolist()
    result=dict(grid=n,prime=p,controls=red(control),euler=red(euler),primitive=red(primitive),
                seconds=round(process_time()-t,4))
    assert result['controls']==[1,1,1,1,1,1,2]
    return result


def bound():
    return 55*352**10*comb(110+DEG-1,DEG)


def main():
    p=argparse.ArgumentParser();p.add_argument('--replay',action='store_true');p.add_argument('--first',action='store_true');p.add_argument('--ten',action='store_true')
    a=p.parse_args();blocks=ROOT/('B15-undifferentiated-shards' if a.ten else 'B15-portfolio-shards')
    if not a.replay:blocks.mkdir(exist_ok=True)
    grid=53;limit=bound();mod=1;e=np.full((len(HIST),3),0,dtype=object);v=np.full(len(RIGID),0,dtype=object)
    receipts=[]
    def get(N,p):
        path=blocks/f'{N}-{p}.json'
        if path.exists():return json.loads(path.read_bytes())
        assert not a.replay
        z=one_mod(N,p,undifferentiated=a.ten);temp=path.with_suffix('.tmp');temp.write_bytes((json.dumps(z,separators=(',',':'))+'\n').encode())
        temp.replace(path);return z
    for p in primes_for(grid):
        row=get(grid,p)
        assert row['controls']==[1,1,1,1,1,1,2]
        dig=lambda k:np.asarray(row[k],dtype=object)
        e+=mod*((dig('euler')-e)*pow(mod,-1,p)%p);v+=mod*((dig('primitive')-v)*pow(mod,-1,p)%p)
        receipts.append([grid,p,row['seconds']]);mod*=p
        print(grid,p,len(receipts),row['seconds'],flush=True)
        if a.first:return
        if mod>2*limit:break
    assert mod>2*limit and max(e.ravel())<=limit and max(v)<=limit
    p=next(primes_for(55));other=get(55,p)
    assert np.array_equal(e%p,other['euler']) and np.array_equal(v%p,other['primitive'])
    receipts.append([55,p,other['seconds']])
    ez=[[*k,*list(map(int,row))] for k,row in zip(HIST,e)]
    vz=[[*k,int(z)] for k,z in zip(RIGID,v)]
    def smallest(n):
        return min([r[3+i],r[:3],i] for r in ez if sum(r[:3])==n for i in ([2] if r[2]%2 else [0,1]))
    ds={n:smallest(n) for n in range(1,11)}
    ps={n:min([r[-1],r[:3]] for r in vz if sum(r[:3])==n) for n in range(2,11)}
    out={'primary_euler_histograms':ez,'ordinary_primitive_histograms':vz,'minimum_primary_by_arity':ds,
         'minimum_primitive_by_arity':ps,'coordinate_exponent_bound':51,'CRT_bound':str(limit),
         'CRT_product':str(mod),'independent_grid':55,'prime_receipts':receipts,
         'ten_field_multidegrees':{','.join(map(str,r)):assignments(r) for r in TOP}}
    if a.ten:
        out={'visible_ten_field_euler_ranks':[r for r in ez if sum(r[:3])==10],
             'scope':'at least one zero individual derivative degree; one local primary ghost',
             'prime_receipts':receipts,'CRT_bound':str(limit),'CRT_product':str(mod),'independent_grid':55}
    path=ROOT/('B15-undifferentiated-ten.json' if a.ten else 'B15-portfolio-ranks.json')
    if a.replay:assert json.loads(path.read_bytes())==json.loads(json.dumps(out))
    else:path.write_bytes((json.dumps(out,sort_keys=True,indent=2)+'\n').encode())
    print('direct',ds[10] if a.ten else ds,'ordinary',None if a.ten else ps,flush=True)


if __name__=='__main__':main()
