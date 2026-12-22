"""Literal contact and merged-current controls for the rational one-pole normal projector; exact reduced-node dual."""
from fractions import Fraction as Q
from itertools import product
from random import Random
from time import process_time
from unittest.mock import patch
import json
from linear_normal_pencil import normal,COST,check_stop,read
from bench_b21_join import single_core
from flint import fmpq as F,fmpq_poly as P
import clebsch_pencil_physical as phys

def rational_weights(roots,K,xs):
    X=P([0,1]);D=P([1])
    for a,m in roots.items():D*=(X-F(str(a)))**m
    M=(X+1)**K;G,I,J=D.xgcd(M);assert G==P([1])
    def L(f):return Q(str(((f*I)%M)(0)))
    W=P([1])
    for a in xs:W*=X-F(str(a))
    weights=[]
    for a in xs:
        t=F(str(a));lag=(W//(X-t))/W.derivative()(t)
        weights.append(L(lag)*Q(str((D*M)(t))))
    return L,weights
def shortened(roots,K,excluded=()):
    N=K+sum(roots.values());X=P([0,1]);L,_=rational_weights(roots,K,[]);bad=set(roots)|set(excluded)|{-1}
    for shift in range(1,25):
        safe=[Q(i) for i in range(shift,shift+N+len(bad)+6) if i not in bad];xs=safe[:N-2];W=P([1])
        for a in xs:W*=X-F(str(a))
        v=L(W)
        if not v:continue
        t=L(X*W)/v
        if t in xs or t in bad:continue
        xs.append(t);_,ws=rational_weights(roots,K,xs)
        for p,n in [(Q(-1),K),*roots.items()]:
            for j in range(1,n+1):assert sum(w/(a-p)**j for w,a in zip(ws,xs))==int(p==-1)
        return xs,ws
    raise ValueError('No distinct regular rational replacement node')
def main():
    single_core();check_stop();st=process_time();cen=read(COST/'linear-normal-pencil.json');cs=cen['centers'][1]['geometry']
    from joint_upper_currents import pencil,choices,plus
    from single_site_tensor import PAT
    root=pencil(cs);rr={}
    for a in choices(PAT,4):
        for b in choices(tuple(v-w for v,w in zip(PAT,a)),2):
            for q,n in plus(root(a),root(b)).items():rr[q]=max(rr.get(q,0),n)
    dirs=[]
    for r in [rr,{1/q:k for q,k in rr.items()}]:
        xx,ww=shortened(r,10);dirs.append(dict(nodes=list(map(str,xx)),weights=list(map(str,ww)),nonzero=sum(bool(x) for x in ww),
            extra_node_bits=[xx[-1].numerator.bit_length(),xx[-1].denominator.bit_length()]))
    rng=Random(682723);orig=phys.at;outputs=[]
    def projected(z,j,o=0):
        k,l,B,Y,u,v=orig(Q(z),j,o);return k,l,B,Y,u,normal(Q(z))
    with patch.object(phys,'at',projected):
        for mode in (10,9):
            for it in range(700):
                if it%15==0:check_stop()
                i=rng.choice((0,37,124,184,213));g,_=phys.data['support'][i];tab=rng.randrange(len(phys.data['occupation_tables'][str(g)]));j=rng.randrange(4)
                try:f=phys.fixture(rng,i,tab,j,mode)
                except ValueError:continue
                if mode==10:
                    target=f(Q(0))
                    if target==0:continue
                    for z in (Q(1),Q(-3,2),Q(2,3),Q(7,4)):assert f(z)*(1+z)==target
                    outputs.append(dict(mode=10,ensemble=i,table=tab,axis=j,nonzero=str(target),ordinary_node='1',value=str(f(Q(1))),weight='2'));break
                a,b,c=f(Q(0));a1,b1,c1=f(Q(1))
                if not a or not b or c==c1:continue
                r=-c/(c1-c)
                if r==-1 or r==0:continue
                ap,bp,cp=f(r)
                if cp or not bp or b==bp:continue
                ns=[Q(i0) for i0 in range(1,5) if i0!=r][:2];_,w=rational_weights({r:1},1,ns);vals=[f(n) for n in ns]
                am=sum(k*x/z for (x,y,z),k in zip(vals,w));pl=sum(k*y/z for (x,y,z),k in zip(vals,w))
                assert am==0 and a==ap and pl==(b-bp)/c
                outputs.append(dict(mode=9,ensemble=i,table=tab,axis=j,mass_pole=str(r),raw_ambient=str(a/c),projected_ambient=str(am),
                  raw_plane=str(b/c),projected_plane=str(pl),nodes=list(map(str,ns)),weights=list(map(str,w))));break
    assert len(outputs)==2;out=dict(physical=outputs,shortened_directions=dirs,checked_basis_functions=80,cpu_s=process_time()-st)
    check_stop();(COST/'linear-normal-controls.json').write_text(json.dumps(out,separators=(',',':'))+'\n','ascii')
    print('physical',outputs,'short normal profiles',[(len(x['nodes']),x['extra_node_bits']) for x in dirs],'cpu',out['cpu_s'],flush=True)
if __name__=='__main__':main()
