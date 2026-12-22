"""Read B10's unchanged open neutral packet at a new rank-two slope and check physical charged currents."""
from collections import Counter,defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
from math import lcm,prod
from pathlib import Path
from time import perf_counter
import json,sys
import A0021_ranktwo as pen
from A0019_eleven_volume import wedge,blade
from A0012_boson_response import stress,cs_source,divergence,hs_source,trh,hact,cmpadd,dual
from A0013_angular_transfer import controls
B=Path(__file__).resolve().parents[2]/'two-loop-B/work';sys.path.append(str(B))
from B10_upper_branches import read_packet,tensor_frame,SYM,M3,source
from flint import fmpq,fmpq_mat
def pack(h,c):
    return {**{SYM.index((i,j)):v for (i,j),v in h.items() if i<=j and v},**{66+M3.index(m):v for m,v in c.items() if v}}
def direct(mom,H0,C0,F,legs):
    cur={0:(H0,C0,wedge(blade({i:v for i,v in enumerate(mom) if v}),C0))}
    for size in range(1,len(legs)+1):
        for sub in combinations(legs,size):
            m=sum(1<<i for i in sub);q=list(mom)
            for i in sub:
                for j,v in enumerate(pen.H[i]):q[j]+=v
            den=sum(v*q[dual(i)] for i,v in enumerate(q));assert den
            th={};jc={}
            for i in sub:
                h,c,f=cur[m^(1<<i)]
                if f:cmpadd(th,1,stress(F[i],f));cmpadd(jc,1,cs_source(F[i],f))
                if h:
                    flow={};cmpadd(flow,Q(trh(h),2),F[i]);cmpadd(flow,-1,hact(h,F[i]))
                    cmpadd(jc,1,divergence(q,flow))
            for i,j in combinations(sub,2):
                h=cur[m^(1<<i)^(1<<j)][0]
                if h:cmpadd(th,1,hs_source(h,F[i],F[j]))
            assert not divergence(q,jc)
            assert all(not sum(q[dual(i)]*th.get((i,j),0) for i in range(11)) for j in range(11))
            t=Q(trh(th),9)
            for i in range(11):
                if t:th[i,dual(i)]=th.get((i,dual(i)),0)-t
            h={k:-v/den for k,v in th.items() if v};c={k:-v/den for k,v in jc.items() if v}
            cur[m]=(h,c,wedge(blade({i:v for i,v in enumerate(q) if v}),c))
    return {m:pack(h,c) for m,(h,c,_) in cur.items()}
def run(row,which):
    st=perf_counter();base,rows,_=pen.dirs();i,s,t,c,_=rows[which];seed=[[],[]];pm=None
    for o in range(8):
        z,h=pen.site(row,o,s,t,base);mom,fs,_,b,m=z
        seed[b-8].append((o,'positive-C',{},fs[b]))
        for tag,g,cc in [('marked-H',h,{}),('marked-C',{},fs[m])]:seed[m-8].append((o,tag,g,cc))
        if pm is None:
            pm=[tuple(p.get(j,0) for j in range(11)) for p in mom[8:]]
            F=[wedge(blade(p),f) for p,f in zip(mom[:8],fs[:8])]
    H,BF=source(row);assert list(BF)==F
    z=lcm(*(Q(a).denominator for k in pm for a in k));big=[[int(a*z) for a in k] for k in pm]
    ell=[k[5:9] for k in big];boost=[k[4] for k in big];d=[{},{}]
    for n in range(2):
        for m in range(1,255):d[n][m]=2*z*sum(sum(a*b for a,b in zip(h,ell[n])) for j,h in enumerate(H) if m>>j&1)
        assert all(d[n].values())
    den=[{},{}];allops=[defaultdict(dict),defaultdict(dict)];flags=0;stored=0
    for blocks,items in read_packet('boson',row):
        flags+=1;m=0;ac=[]
        for b in blocks:m|=b;ac.append(m)
        rhs=[j for j in range(1,m+1) if not j&~m];r=m.bit_count()
        for n in range(2):
            dest=allops[n][m];den[n][m]=18**r*prod(d[n][j] for j in rhs)
            pre=boost[n]**r*z**r*prod(d[n][j] for j in rhs if j not in ac)
            for sig,idx,vals in items:
                scale=pre*z**sig[0]*prod(v**a for a,v in zip(sig[2:],ell[n]))
                for j,v in zip(idx,vals):
                    dest[j]=dest.get(j,0)+scale*v
                stored+=len(idx)
    matrix_sec=perf_counter()-st;digest=sha256();rows=[];tests=0;parts=0;checks=0
    for n in (0,1):
        controls();q=big[n];T=fmpq_mat(tensor_frame(q)[0].toarray().tolist())
        seeds=[pack(h,c) for o,t,h,c in seed[n]]
        v=(T*fmpq_mat([[fmpq(str(data.get(i,0))) for data in seeds] for i in range(231)])).tolist()
        inds=[sum(1<<i for i in S) for r in range(1,5) for S in combinations(range(8),r)]
        out=[]
        for m in inds:
            vectors=[[0]*len(seeds) for _ in range(231)];op=allops[n].get(m,{})
            for idx,val in op.items():
                if not val:continue
                i,j=divmod(idx,231)
                for b,vv in enumerate(v[j]):
                    if vv:vectors[i][b]+=vv*val
            out.extend(map(list,zip(*vectors)))
        values=(fmpq_mat(out)*T.inv().transpose()).tolist()
        for b,(o,tag,h,cc) in enumerate(seed[n]):
            direct0=direct(pm[n],h,cc,F,(0,2,4,7));ctr=Counter();supp=Counter()
            for j,m in enumerate(inds):
                div=den[n].get(m,1);a={i:Q(str(x))/div for i,x in enumerate(values[len(seeds)*j+b]) if x}
                if m in direct0:assert a==direct0[m],(row,n,o,tag,m);checks+=1
                for f,lo,hi in [('H',0,66),('C',66,231)]:
                    count=sum(lo<=i<hi for i in a)
                    if count:ctr[(f,m.bit_count())]+=1;supp[(f,m.bit_count())]+=count;parts+=count
                digest.update(str((n,o,tag,m,[(i,str(x)) for i,x in sorted(a.items())])).encode());tests+=1
            rows.append(dict(leg=n,orientation_axis=o,seed=tag,nonzero_by_species_degree={str(k):v for k,v in sorted(ctr.items())},
                exact_component_support={str(k):v for k,v in sorted(supp.items())}))
    return dict(fixture=row,slope=pen.dirs()[1][which][0],cleared_momentum_scale=z,packet_flags=flags,packet_integer_entries_read_across_two_charges=stored,
        complete_open_source_actions=tests,component_support=parts,independent_full_tensor_checks=checks,exact_payload_sha256=digest.hexdigest(),
        compile_new_slope_seconds=matrix_sec,by_seed=rows,seconds=perf_counter()-st)
if __name__=='__main__':
    if 'short' in sys.argv[3:]:
        from A0021_pole_upper import pencil,W
        _,_,_,grid,weights,_,_=pencil(True)
        pen.dirs=lambda:(W,grid,weights)
    print(json.dumps(run(int(sys.argv[1]),int(sys.argv[2])),indent=2))

