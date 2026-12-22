"""Rational 3330 ordered exchange. Use B's independent integer jet and
unprojected Pluecker-current multiplication on A's rational coherent row.
Record each of the ten physical partitions before angular interpolation."""
from A0010_Qgeom import oneleg_weights
from A0010_flags import W,shortlist,XI,FLAGS
from A0010_resume import robust
from A0010_wallshift import interp
from A0006_benchmark import controls
from pathlib import Path
from functools import cache
from math import lcm,prod
from fractions import Fraction as Q
from time import perf_counter
from itertools import combinations
import numpy as np,json,sys
sys.path.append(str(W.parents[1]/'two-loop-B/work'))
import B6_Q_pole as B
from flint import fmpq

@cache
def probe(j):
    weights=oneleg_weights(j)[2]
    den=lcm(*(x.denominator for _,x in weights))
    wds=sorted({x for s,_ in weights for x in s});ix={x:i for i,x in enumerate(wds)}
    seq=[(tuple(ix[x] for x in sorted(w,key=lambda x:((x>>(2*(j-3)))&3)!=2)),int(v*den)) for w,v in weights]
    l=sorted({s[:2] for s,v in seq});r=sorted({s[2:] for s,v in seq})
    C=np.zeros((len(l),len(r)),dtype=object)
    for s,v in seq:C[l.index(s[:2]),r.index(s[2:])]+=v
    return wds,[np.array(l).T,np.array(r).T],C,840*den

def pick(j,i,th,fi,direction):
    spin=4 if j==3 else 3
    trips=list(combinations(range(6),3));B.cut.alpha={3:3,4:0,5:0,6:0}
    zero=[fmpq(0)]*10
    with B.ring(j,(3,4,5,6)) as meta:
        L,R,rf,pre,s=B.cut.frame(j,i,spin,th,XI,FLAGS[fi],direction)
        words,pp,C,dc=probe(j)
        Z,dw,fac=B.wordminors(j,i,rf,s,words,2)
        if not np.any(Z):return zero
        z,dz=B.triplets(L,R)
        masses={p:B.J.const(B.cut.mass(L[:,2*p[0]:2*p[0]+2],L[:,2*p[1]:2*p[1]+2])) for p in combinations(range(6),2)}
        f=B.J.const(pre)*B.J.const(fac)**4;den=4*dc*(dw*dz)**4
        out=[];target=(spin-2,*meta['box'][1:])
        for k,T in enumerate(trips[:10]):
            U=tuple(h for h in range(6) if h not in T)
            m1,m2=[[masses[p] for p in combinations(t,2)] for t in (T,U)]
            m=sum(m1);assert m==sum(m2)
            src=sum(2*prod(v)-m*sum(a*b for a,b in combinations(v,2)) for v in (m1,m2))
            pref=np.array((-f*src).v,dtype=object)
            if not np.any(pref):out.append(fmpq(0));continue
            v=0
            for idx in (k,trips.index(U)):
                w=z[:,idx,:]
                v+=B.current(Z,pp,C,w)+B.current(Z,pp,C,B.star(w))
            out.append(B.quotient(B.smul(v,pref),m,target,meta)/den if np.any(v) else fmpq(0))
        return out

def run(fi):
    from hashlib import sha256
    from A0010_chart import install
    install();B.cut.alpha={3:3,4:0,5:0,6:0}
    base=W.parents[1]/'two-loop-B/work'
    inputs=[W/(n+'.py') for n in ['A0010_Qpoles','A0010_Qgeom']]+[base/(n+'.py') for n in ['B6_Q_pole','B6_Q_order','B6_exact_pull','B6_exact_ops','B6_ratjet']]
    sig=sha256(b''.join(p.read_bytes() for p in inputs)).hexdigest()
    fp=W/f'A0010-3330-rational-poles-{fi}.json';ref=json.loads((W/f'A0010-3330-reference-{fi}.json').read_bytes())
    z=json.loads(fp.read_bytes()) if fp.exists() else dict(source=sig,values={},summary={})
    assert sig==z['source']
    def save():
        t=fp.with_suffix('.partial');t.write_text(json.dumps(z,separators=(',',':')));robust(t,fp)
    for j in (4,5,6,3):
        ths=sorted({int(k.split('-')[1]) for k in ref['values'] if k.startswith(str(j)+'-')})
        ys=[]
        for th in ths:
            d=shortlist(j,th,fi);assert d
            val=Q(0)
            for i in range(7):
                if i==j:continue
                controls();key=f'{j}-{th}-{i}'
                if key not in z['values']:
                    st=perf_counter();a=pick(j,i,th,fi,d);v=sum(a)
                    assert int(v.p)*pow(int(v.q),-1,65537)%65537==ref['values'][key][1],(key,str(v),ref['values'][key])
                    z['values'][key]=dict(parts=list(map(str,a)),total=str(v),seconds=round(perf_counter()-st,3));save()
                    print(key,str(v),z['values'][key]['seconds'],flush=True)
                val+=Q(z['values'][key]['total'])
            ys.append(val/(th if j!=3 else 1))
        z['summary'][str(j)]=str(interp([v*v for v in ths],ys,2 if j==3 else 0));save()
    a,b=FLAGS[fi][0];z['normalized']=str(sum(map(Q,z['summary'].values()))/((-b)*a*(b-a)));save()
    return z['normalized']
if __name__=='__main__':print(run(int(sys.argv[1]) if len(sys.argv)>1 else 0))

