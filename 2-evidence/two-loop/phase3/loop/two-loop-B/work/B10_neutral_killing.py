"""The CJS Killing equation for the actual rigid A12 spinor on all 231 neutral backgrounds."""
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
from pathlib import Path
from time import perf_counter
from zipfile import ZipFile
import json
from B9_weighted_contact import G,PACK,SEP,D2,form,W
from B10_neutral_transport import columns
from B10_normal_trace import fmpq_mat
from B10_adapted_contact import A
spin=G['slash'];delta=G['q_even'];eps={0:1}
def plus(*x):
    return G['spinadd'](*x)
def psi(F,s):
    fs=spin(F,s);out={}
    for a in range(11):
        val=plus((Q(1,12),G['gamma'](G['dual'](a),fs)),(Q(-1,4),spin(G['formcontract'](F,a),s)))
        for m,q in val.items():out[a,m]=q
    return out
def outer(p,s):
    return {(i,m):a*b for i,a in enumerate(p) if a for m,b in s.items() if b}
def wedge(x,y):
    out={}
    for a,c in x.items():
        for b,d in y.items():
            w=G['wedge'](a,b)
            if w:out[w[0]]=out.get(w[0],0)+w[1]*c*d
    return {m:q for m,q in out.items() if q}

def potential(h,a):
    return form(h,tuple(a)+(0,))
def freemap(F):
    cells={}
    for j in range(32):
        for (a,k),c in psi(F,{j:1}).items():
            cells.setdefault(32*a+k,[0]*32)[j]=int(12*c)
    return list(cells.values())
def nullspace(rows):
    red,r=fmpq_mat(rows).rref()
    piv=[next(j for j in range(32) if red[i,j]) for i in range(r)]
    basis=[]
    for q in range(32):
        if q in piv:continue
        v={str(q):'1'}
        for i,j in enumerate(piv):
            if red[i,q]:v[str(j)]=str(-red[i,q])
        basis.append(v)
    return basis

def main():
    start=perf_counter()
    with ZipFile(PACK) as z:hard=json.loads(z.read('d9-ordinary-cut-coverage.json'))['geometries'][0]['center'][:8]
    with ZipFile(SEP) as z:fx=json.loads(z.read('compact-fixed-reference-tests.json'))['fixtures']
    with ZipFile(D2) as z:weights=list(map(int,json.loads(z.read('d2-source-only-dual.json'))['raw_integer_covector']))
    charged=json.loads((A/'A0012-onepoint-contact.json').read_bytes())['charged']
    prev=W/'B10-rank-five-contact.json';contact=json.loads(prev.read_bytes())['results']
    keep=[i for i,v in enumerate(weights) if v]
    universal=nullspace([r for F in columns() for r in freemap(F)])
    profile={};classes={};checks=0;source_checks=0;sample=None;first_null=None
    for ix,j in enumerate(keep):
        C=[potential(h,a) for h,a in zip(hard,fx[j][2][:8])]
        p=[{i:v for i,v in enumerate(h) if v} for h in hard]
        F=[G['formwed_vec'](x,y) for x,y in zip(p,C)]
        chi=[plus((Q(1,4),spin(c,eps))) for c in C]
        for i in range(8):
            assert plus((1,psi(F[i],eps)),(1,outer(hard[i],chi[i])))=={}
            assert delta(p[i],eps,{},C[i])==psi(F[i],eps);source_checks+=1
        # Strip the common f5 on a pure-creation neutral potential. The other two
        # occupied directions are the negative K-duals, represented by masks 5..8.
        alpha=[G['formcontract'](c,9) for c in C]
        bad=[]
        for i,k in combinations(range(8),2):
            rr=plus((1,psi(F[i],chi[k])),(1,psi(F[k],chi[i])))
            hard_sum=tuple(c+d for c,d in zip(hard[i],hard[k]))
            vol=wedge(alpha[i],alpha[k])
            tangential={}
            for a,v in enumerate(hard_sum[:4]):
                if v:tangential=plus((1,tangential),(v,G['formcontract'](vol,5+a)))
            expect=plus((Q(-1,8),G['gamma'](9,spin(tangential,eps))))
            assert rr=={(9,m):v for m,v in expect.items()},(j,i,k,rr,expect)
            assert bool(rr)==(any(hard_sum) and bool(vol))
            if rr:
                bad.append([i,k,next(iter(vol.values()))])
                if sample is None:
                    sample=dict(row=j,pair=[i,k],momentum_sum=hard_sum,alpha_volume=next(iter(vol.values())),
                           residual={str(a)+','+str(k):str(t) for (a,k),t in rr.items()})
            checks+=1
        if not ix:first_null=nullspace([v for f in F for v in freemap(f)])
        classes[j]=bool(bad);profile[j]=len(bad)
    sums={}
    for ps,R in contact.items():
        p=int(ps);sub=[0,0];nz=[0,0]
        for ix,j in enumerate(keep):
            c=int(classes[j])
            for k,r in enumerate(charged):
                v=Q(r['trace_over_lift_volume'])*weights[j];w=v.numerator*pow(v.denominator,-1,p)%p
                q=R['fixture_values'][8*ix+k];sub[c]=(sub[c]+w*q)%p;nz[c]+=bool(q)
        assert sum(sub)%p==R['raw'];sums[ps]=dict(raw_compensated_Killing_and_obstructed=sub,nonzero_products=nz)
    dst=W/'B10-neutral-killing.json'
    src=(Path(__file__),PACK,SEP,D2,A/'A0012-onepoint-contact.json',prev,W/'B10-neutral-inverse.json',
         W.parents[3]/'I8/2-evidence/two-loop/gateA/A2-clifford-lab.py')
    dst.write_text(json.dumps(dict(fixed_spinor_mask=0,first_order_checks=source_checks,all_second_order_checks=checks,
         backgrounds_admitting_fixed_rigid_spinor=sum(not v for v in classes.values()),total_backgrounds=len(keep),
         first_obstruction_sample=sample,obstructed_pair_counts=profile,constant_spinors_all_twenty_fluxes=universal,
         constant_spinors_fixture_zero=first_null,rank_five_contact_split=sums,
         inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in src}),indent=2)+'\n',encoding='utf-8')
    print('fixed epsilon',sum(not v for v in classes.values()),'/',len(keep),'common constant',universal,'fixture0',first_null,
          'sample',sample,'split',sums,round(perf_counter()-start,2),sha256(dst.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':
    main()

