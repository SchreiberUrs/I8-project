"""Rank of the Euler-ideal calibration at each ordinary field/primary-ghost histogram.

Dimensions are over Q via carry-free integral cyclic characters. No sampling prime is used.
"""
from functools import lru_cache
from itertools import combinations
from math import comb
from pathlib import Path
from time import process_time
import argparse
import json
from B14_primary_spin import (BITS,N,ONE,ZERO,PackedInt,add,adams,combine,fold,interrupted,
                             mul,pack,shift,symdegree,unpack,wedge)

ROOT=Path(__file__).resolve().parent
CAP=21
MAXN=9
HIST=[(h,c,n-h-c) for n in range(1,MAXN+1) for h in range(n+1) for c in range(n-h+1)]


@lru_cache(None)
def orbits():
    remaining=set(combinations(range(1,(N+1)//2),5));rs=[]
    for x in sorted(remaining.copy()):
        if x not in remaining:continue
        orbit={tuple(sorted(min(k*i%N,-k*i%N) for i in x)) for k in range(1,(N+1)//2)}
        assert orbit<=remaining
        remaining-=orbit;rs.append((x,len(orbit)))
    assert not remaining and sum(m for _,m in rs)==comb(26,5)
    return rs


def fields(x):
    T=[0]+[s*i for i in x for s in (1,-1)]
    V=wedge(T,1);A=wedge(T,2);C=wedge(T,3)
    H=combine((1,mul(V,V)),(-1,A))
    S=ONE.copy()
    for v in x:
        y=v*pow(2,-1,N)%N;S=add(shift(S,y),shift(S,-y))
    F=mul(V,S)
    h=symdegree(T,CAP)
    prodrows={k:[mul(j,z) for j in h] for k,z in zip('vhacsf',(V,H,A,C,S,F))}
    def term(k,i):
        return prodrows[k][i] if i>=0 else ZERO
    raw=[prodrows[k] for k in 'hcf']
    sta=[[],[],[]]
    for i in range(CAP+1):
        sta[0].append(combine((1,term('h',i)),(-1,term('h',i-2)),(1,term('v',i-3))))
        sta[1].append(combine((1,term('c',i)),(-1,term('c',i-2)),(1,term('a',i-3)),
                              (-1,term('v',i-4)),(1,h[i-5] if i>=5 else ZERO)))
        sta[2].append(combine((1,term('f',i)),(-1,term('f',i-1)),(1,term('s',i-2))))
    weyl=ONE.copy()
    for i,a in enumerate(x):
        for alpha in [a]+[a+s*b for b in x[:i] for s in (1,-1)]:
            weyl=[2*v-u-w for v,u,w in zip(weyl,shift(weyl,alpha),shift(weyl,-alpha))]
    def measure(ch):
        return [sum(v*weyl[(-i-j)%N] for j,v in enumerate(ch)) for i in range(N)]
    weights=[measure(z) for z in (V,A,S)]
    ctrl=[weyl[0]]+[sum(v*w for v,w in zip(ch,wt)) for ch,wt in zip((V,A,S),weights)]
    return raw,sta,weights,ctrl


def powers(letters,odd):
    hs=[[1]+[0]*CAP]
    ak=[None]+[[(-1 if odd and k%2==0 else 1)*adams(letters[d],k) for d in range(CAP//k+1)] for k in range(1,MAXN+1)]
    for n in range(1,MAXN+1):
        row=[0]*(CAP+1)
        for k in range(1,n+1):
            for d,x in enumerate(ak[k]):
                j=k*d
                if k==n:row[j]+=x
                else:
                    for l in range(CAP-j+1):
                        row[j+l]+=x*hs[n-k][l]
        row=[fold(v) for v in row]
        assert all(v%n==0 for v in row)
        hs.append([v//n for v in row])
    return hs


def assign(letters,weights):
    H,C,F=[powers(z,i==2) for i,z in enumerate(letters)]
    out=[]
    @lru_cache(None)
    def bosons(h,c):
        if h==0:return C[c]
        if c==0:return H[h]
        a,b=H[h],C[c]
        return [fold(sum(a[k]*b[w-k] for k in range(w+1))) for w in range(CAP+1)]
    for h,c,f in HIST:
        b=bosons(h,c)
        d=21-(f+1)//2
        x=unpack(fold(sum(b[k]*F[f][d-k] for k in range(d+1)))) if f else unpack(b[d])
        if f%2:out.append([0,0,sum(i*j for i,j in zip(x,weights[2]))])
        else:out.append([sum(i*j for i,j in zip(x,weights[0])),sum(i*j for i,j in zip(x,weights[1])),0])
    return out


def single(x):
    raw,sta,wt,ctrl=fields(x)
    a,b=assign(raw,wt),assign(sta,wt)
    return ctrl,[[i-j for i,j in zip(l,r)] for l,r in zip(a,b)]


def counts(start,end):
    t=process_time();out=[[0]*3 for _ in HIST];c=[0]*4
    for i in range(start,end):
        if interrupted():raise RuntimeError('STOP or PAUSE')
        x,m=orbits()[i]
        z,rr=single(x)
        c=[a+m*b for a,b in zip(c,z)]
        out=[[a+m*b for a,b in zip(aa,bb)] for aa,bb in zip(out,rr)]
    return dict(start=start,end=end,controls=c,rows=out,CPU_seconds=round(process_time()-t,4))


def merge(parts):
    den=(N-1)*N**4
    rows=[[0]*3 for _ in HIST];ctrl=[0]*4;k=0;cpu=0
    for b in sorted(parts,key=lambda j:j['start']):
        assert b['start']==k and b['end']>k;k=b['end'];cpu+=b['CPU_seconds']
        ctrl=[i+j for i,j in zip(ctrl,b['controls'])]
        rows=[[a+b for a,b in zip(l,r)] for l,r in zip(rows,b['rows'])]
    assert k==len(orbits()) and ctrl==[den]*4
    assert all(v>=0 and v%den==0 for r in rows for v in r)
    exact=[[x//den for x in r] for r in rows]
    minima={}
    for n in range(1,MAXN+1):
        eligible=[(x,hist,g) for hist,row in zip(HIST,exact) if sum(hist)==n for g,x in enumerate(row)
                  if (g==2)==(hist[2]%2==1)]
        minima[n]=min(eligible)
    one=[352*comb(10+d,10) for d in range(CAP+1)];z=[1]+[0]*CAP
    for _ in range(MAXN):z=[sum(one[i]*z[d-i] for i in range(d+1)) for d in range(CAP+1)]
    bits=(16*max(z)).bit_length()
    assert bits<BITS
    return {'N':N,'exponent_bound':49,'packing_bits':BITS,'majorant_bits':bits,'orbit_count':k,
            'controls':[x//den for x in ctrl],'histogram_legend':['gravitons','forms','gravitini','vector','two_form','spinor'],
            'by_histogram':[list(h)+r for h,r in zip(HIST,exact)],'minimum_by_grade':minima,
            'CPU_seconds':round(cpu,4)}


def main():
    p=argparse.ArgumentParser();p.add_argument('--start',type=int,default=0);p.add_argument('--end',type=int)
    p.add_argument('--size',type=int,default=10);p.add_argument('--sample',action='store_true');p.add_argument('--merge',action='store_true')
    a=p.parse_args();end=min(a.end or len(orbits()),len(orbits()))
    dst=ROOT/'B15-euler-shards'
    if a.sample:
        t=process_time();c,r=single(orbits()[a.start][0]);print(len(orbits()),len(r),c,r[-1],process_time()-t,flush=True);return
    if a.merge:
        z=merge([json.loads(f.read_bytes()) for f in dst.glob('block-*.json')])
        (ROOT/'B15-raw-euler.json').write_bytes((json.dumps(z,indent=2,sort_keys=True)+'\n').encode())
        print(json.dumps(z['minimum_by_grade']),z['CPU_seconds'],flush=True);return
    dst.mkdir(exist_ok=True)
    for i in range(a.start,end,a.size):
        f=dst/f'block-{i:05d}.json'
        if f.exists():
            assert json.loads(f.read_bytes())['end']==min(i+a.size,end)
            continue
        z=counts(i,min(i+a.size,end));tmp=f.with_suffix('.tmp')
        tmp.write_bytes((json.dumps(z,separators=(',',':'))+'\n').encode());tmp.replace(f)
        print(i,z['end'],z['CPU_seconds'],flush=True)


if __name__=='__main__':main()
