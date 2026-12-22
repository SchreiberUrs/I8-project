"""Whole open-path charge feasibility for the bare worst-class readings, with every external label retained."""
from collections import defaultdict,Counter
from functools import cache
from itertools import product
from math import factorial,prod
from time import perf_counter
import json,sys
from A0012_ordinary_species import ordinary,FP,insert,BASE
from A0019_primitive_price import load,key
from A0013_angular_transfer import controls
from A0021_portfolio import phases,geometry
from flint import fmpz_mpoly_ctx
W={'H':4,'C':2,'S':3,'v':2,'w':1}
def read_hist(word,weights,tight=False):
    n=len(word);cnt=Counter(zip(word,weights));typ=tuple(sorted(cnt));limits=tuple(cnt[k] for k in typ)
    R=fmpz_mpoly_ctx.get(tuple('t'+str(i) for i in range(len(typ)))+('e',));I=R.constant(1);O=R.constant(0)
    allv=[(u,tuple(sum(q for q,(s,w) in zip(u,typ) if s==a) for a in 'HCS'),sum(q*w for q,(s,w) in zip(u,typ)),
        BASE**sum(u)//prod(map(factorial,u))) for u in product(*(range(v+1) for v in limits))]
    @cache
    def detailed(s,fam):
        sector=defaultdict(dict);deg=int(len(s)==2)
        for u,z,charge,num in allv:
            if deg and not sum(u):continue
            if not (ordinary(s,z) if fam=='P' else FP(s[0],s[1],insert(s[2:],z))):continue
            if tight:
                # For external physical transverse traceless metrics, gamma.Omega at first order
                # is a linear combination of the divergence and trace, with zero value.
                # Pure-metric ghost vertices put their sole derivative on a tangent background.
                if fam=='F' and s=='ww' and z[0] and not (z[1] or z[2]):
                    if z[0]==1 or abs(charge)>2:continue
                # Every same-sign extreme graviton is a multiple of the same a-a tensor.
                # Both the exterior Maxwell metric and densitized RS derivative are affine
                # in a transverse Kerr-Schild profile, including the torsion-free connection.
                if fam=='P' and s in ('CC','SS') and z[0]>=2 and not (z[1] or z[2]) and abs(charge)==4*z[0]:continue
            # The two-derivative FP ceiling permits all mixed ghost-sector vertices.
            d=2-(s.count('S')+z[2])//2 if fam=='P' else 2
            if tight and fam=='F' and s.startswith('ww'):d=max(0,1-(s[2:].count('S')+z[2])//2)
            if abs(charge)>sum(W[i] for i in s)+2*d:continue
            sector[charge,d][(*u,deg)]=num
        return {k:R.from_dict(v) for k,v in sector.items()}
    @cache
    def v(s,f):return sum(detailed(s,f).values(),O)
    def cut(p):return R.from_dict({x:z for x,z in p.terms() if all(a<=b for a,b in zip(x,limits))})
    def mul(*ps):
        z=I
        for p in ps:z=cut(z*p)
        return z
    def paths(letters,fam):
        result=[]
        for s in letters:
            controls();out={a:O for a in letters};stage={(s,-W[s],W[s]):I}
            for length in range(n+1):
                dest={}
                for (a,lo,hi),z in stage.items():
                    out[a]+=z
                    if length==n:continue
                    for b in letters:
                        extra=2 if b in 'Sw' else 0
                        for (charge,d),part in detailed(a+b,fam).items():
                            vl=max(-W[b],-charge-2*d-hi);vh=min(W[b],-charge+2*d-lo)
                            if vl>vh:continue
                            kl=max(-W[b],-vh-extra);kh=min(W[b],-vl+extra)
                            # Weights in every input interval have the same parity.
                            assert (kl-W[b])%2==0 and (kh-W[b])%2==0
                            x=(b,kl,kh);dest[x]=dest.get(x,O)+part*z
                stage={k:q for k,x in dest.items() if (q:=cut(x))}
            result.append([out[a] for a in letters])
        return result
    p='HCS';g='vw';P=paths(p,'P');F=paths(g,'F')
    C={k:v(''.join(p[i] for i in k),'P') for k in product(range(3),repeat=3)}
    K={(i,a,b):v(g[a]+g[b]+p[i],'F') for i,a,b in product(range(3),range(2),range(2))}
    def end(tops,paths,kind):
        A=tops
        for i,M in enumerate(paths):A={k:cut(sum((A[k[:i]+(j,)+k[i+1:]]*M[j][k[i]] for j in range(len(M))),O)) for k in tops}
        return cut(sum((A[k]*tops[k if kind=='P' else (k[0],k[2],k[1])] for k in A),O))
    base=end(C,[P]*3,'P');ghost=end(K,[P,list(zip(*F)),F],'F')
    const=lambda q:q.to_dict().get((0,)*(len(limits)+1),0)
    trans=cycle=rev=both=crev=fg=O
    for a,b,c in product(p,repeat=3):
        trans+=mul(v(a+a+b,'P'),P[p.index(b)][p.index(c)],v(a+a+c,'P'))
        if const(v(a+b+c,'P')):rev+=mul(*(I+v(k+k,'P') for k in (a,b,c)))
    for a in p:
        cycle+=mul(v(a*3,'P'),v(a*3,'P'));crev+=const(v(a*3,'P'))
        for b in p:
            if const(v(a+a+b,'P')):both+=I+v(b+b,'P')
        for b in g:
            if const(v(b+b+a,'F')):fg+=I+v(a+a,'P')
    bare=P[1][1]-I+v('CC','P');fixed=[(base+3*trans+2*cycle+rev+3*both+2*crev-18*bare,12),(ghost+fg-bare,2),(bare,2)]
    data=[];historical=load('A0021-orbits')['units'][key(tuple(word.count(s) for s in 'HCS'))]
    for E,_,_,ops in historical['by_E']:
        r=[]
        for poly,s in fixed:
            z=int(poly.to_dict().get(limits+(E-3,),0))*prod(map(factorial,limits));t=s*BASE**n
            assert z%t==0;r.append(z//t)
        old=list(map(sum,zip(*ops)))
        assert all(0<=x<=y for x,y in zip(r,old)),(E,r,old)
        data.append([E,r,old])
    price=phases()[max(4,n+n%2)];gr=load('A0012-grouped-price')['grouped_rate'][str(max(4,n+n%2))]
    total=list(map(sum,zip(*(r for _,r,_ in data))))
    packet=sum(min(r[0]+r[1],geometry(n,E-3)) for E,r,old in data)
    cost=total[0]*price['physical']+total[1]*price['FP']+total[2]*gr+packet*price['common']
    return dict(weights=weights,orbits=total,by_E=data,period_packets=packet,seconds_per_read=min(historical['seconds'],cost))
def main():
    st=perf_counter();src=load('A0020-weighted-trees')['rows'];tag=sys.argv[1].replace('-',',') if len(sys.argv)>1 and sys.argv[1]!='tight' else '5,0,4'
    word=''.join(s*n for s,n in zip('HCS',map(int,tag.split(','))))
    rows=[]
    for k,w,ops in src:
        if k==tag:rows.append(read_hist(word,w,'tight' in sys.argv))
    print(json.dumps(dict(hist=tag,rows=rows,seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()

