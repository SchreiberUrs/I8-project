"""Check the full contact functional of every distinct paired-chart rule, plus literal ambient and plane tensor rows."""
from functools import cache
from fractions import Fraction as Q
from itertools import product
from random import Random
from time import process_time
from unittest.mock import patch
import argparse,json
from linear_normal_controls import rational_weights,shortened,COST,read,check_stop,phys
from one_center_upper import A
from projected_poles import RHO
from charged_killing_born import dot as lorentz
from bench_b21_join import single_core
def main():
    ap=argparse.ArgumentParser();ap.add_argument('tag');z=ap.parse_args();assert z.tag.isalnum();single_core();check_stop();st=process_time()
    src=f'paired-normal-support-{z.tag}.json';data=read(COST/src);bad=[set(map(Q,v)) for v in data['excluded_mass_roots']]
    rules=[];count=0;bits=0
    @cache
    def get(j,K,L,s):
        nonlocal bits
        pole=Q(s);rx={pole:L};nodes,weights=shortened(rx,K,bad[j]);assert len(nodes)==K+L-1
        assert not any(x in bad[j]|{pole,-1} for x in nodes) and len(nodes)==len(set(nodes))
        for r,m in [(Q(-1),K),(pole,L)]:
            for n in range(1,m+1):
                assert sum(w/(q-r)**n for q,w in zip(nodes,weights))==int(r==-1)
        bits=max(bits,*(abs(c).bit_length() for n in nodes for c in (n.numerator,n.denominator)))
        rules.append(dict(j=j,K=K,L=L,control_pole=s,nodes=list(map(str,nodes)),weights=list(map(str,weights))))
        return 2*len(nodes)
    for entry in data['rows']:
        for k,r in enumerate(entry):
            check_stop();K,L=r['K'],r['L']
            count+=0 if K==0 else 2 if L==0 else get(k//2,K,L,r['control_pole'])
    rng=Random(682723);orig=phys.at;controls=[]
    def chart(z,j,o,v):
        k,l,B,Y,u,_=orig(Q(z),j,o);eta=tuple(x+z*y for x,y in zip(RHO[j//2],RHO[1-j//2]));scale=sum(x*y for x,y in zip(eta,v));assert scale
        n=tuple(int(i==9)-(Q(v[i],scale) if i<4 else 0) for i in range(11));assert lorentz(n,n)==lorentz(k,n)==lorentz(l,n)==0 and lorentz(n,u)==1
        return k,l,B,Y,u,n
    for mode in (10,9):
        for it in range(700):
            if it%20==0:check_stop()
            i=rng.choice((0,37,124,184,213));g,_=phys.data['support'][i];tab=rng.randrange(len(phys.data['occupation_tables'][str(g)]));j=rng.randrange(4)
            try:f=phys.fixture(rng,i,tab,j,mode)
            except ValueError:continue
            def fval(t,v):
                with patch.object(phys,'at',lambda z,axis,o=0:chart(z,axis,o,v)):return f(Q(t))
            b=(2,1,3,1);rho,sigma=RHO[j//2],RHO[1-j//2];rb=-Q(sum(x*y for x,y in zip(rho,b)),sum(x*y for x,y in zip(sigma,b)))
            if rb in (-1,0):continue
            tar=fval(0,A);forbid={rb,Q(-1)}
            if mode==9:
                a,p,c=tar
                if not a or not p:continue
                _,_,c1=fval(1,A)
                if c1==c:continue
                forbid.add(-c/(c1-c))
            elif not tar:continue
            ns=[Q(n) for n in range(1,9) if n not in forbid][:2];_,ww=rational_weights({rb:1},1,ns)
            va=[fval(t,A) for t in ns];vb=[fval(t,b) for t in ns]
            if mode==10:
                got=sum(w*(x-y) for w,x,y in zip(ww,va,vb));assert got==tar
                controls.append(dict(mode=10,target=str(tar),paired=str(got),control_pole=str(rb),nodes=list(map(str,ns))));break
            assert all(v[0]==u[0] and v[2]==u[2] for v,u in zip(va,vb))
            am=sum(w*(x[0]-y[0])/x[2] for w,x,y in zip(ww,va,vb));pl=sum(w*(x[1]-y[1])/x[2] for w,x,y in zip(ww,va,vb))
            if not pl:continue
            assert am==0;controls.append(dict(mode=9,raw_ambient=str(tar[0]/tar[2]),paired_ambient=str(am),paired_plane_tail=str(pl),
                  control_pole=str(rb),nodes=list(map(str,ns))));break
    assert len(controls)==2 and count<=data['nodes']
    out=dict(source=src,regular_ordinary_occurrences=count,before=data['nodes'],reduced_rules=rules,contact_basis_tests=sum(r['K']+r['L'] for r in rules),
             all_mass_roots_excluded=True,max_node_bits=bits,physical=controls,cpu_s=process_time()-st)
    check_stop();(COST/f'paired-normal-controls-{z.tag}.json').write_text(json.dumps(out,separators=(',',':'))+'\n','ascii')
    print(z.tag,'certified ordinary readings',count,'distinct quadratures',len(rules),'basis tests',out['contact_basis_tests'],'max node bits',bits,'physical',controls,'CPU',round(out['cpu_s'],2),flush=True)
if __name__=='__main__':main()
