"""Time true cleared Maxwell/CS source jets at repeated real propagator poles on the harmonic recoil pencil."""
from fractions import Fraction as Q
from itertools import product
from time import process_time,perf_counter
from functools import cache
import json
from one_center_upper import COST,ULTRA,check_stop,read,centered,fmatrix,image,vertices,primitive,hc,pad,wedge,stress,cs
from single_site_tensor import FREQ,PAT
from rank_three_quadratic_center import RHO,dot as pairing
from charged_killing_born import upper_pull,rotmom,dot
from clebsch_pencil_physical import at
from bench_b21_join import single_core

def add(x,y):return tuple(a+b for a,b in zip(x,y))
def minus(x,y):return tuple(a-b for a,b in zip(x,y))
def plus(A,B):return {k:v for k in A.keys()|B.keys() if (v:=A.get(k,0)+B.get(k,0))}
def generator(form,sigma):
    out={}
    for m,k in form.items():
        ids=[i for i in range(11) if m>>i&1]
        for j,i in enumerate(ids):
            v={1<<9:-sigma[i]} if i<4 and sigma[i] else {1<<(5+t):v for t,v in enumerate(sigma) if v} if i==4 else {}
            if not v:continue
            term={0:k}
            for u,z in enumerate(ids):term=hc.ct.exterior(term,v if u==j else {1<<z:1})
            out=plus(out,term)
    return out
def hr(F,G):
    t=stress(F,G);trace=sum(t.get((i,hc.r.dual(i)),0) for i in range(11))/Q(9)
    return {k:v for i in range(11) for j in range(11) if (v:=-t.get((i,j),0)+int(i==hc.r.dual(j))*trace) for k in [(i,j)]}
def lagrange(xs,ys):
    from flint import fmpq_poly as P,fmpq as F
    out=P([0]);x=P([0,1])
    for j,a in enumerate(xs):
        v=P([F(str(ys[j]))])
        for k,b in enumerate(xs):
            if k!=j:v=v*(x-b)/(a-b)
        out+=v
    return out
def main():
    import argparse
    ap=argparse.ArgumentParser();ap.add_argument('--period',action='store_true');z0=ap.parse_args()
    check_stop();single_core();st=process_time();hard=read(ULTRA/'rank-three-angular-rule.json')['hard_pairs']
    cs0=[centered()['old'][4],read(COST/'projected-poles.json')['centers'][0]];results=[]
    for ic,cen in enumerate(cs0):
        T=fmatrix(cen['center']);hs=vertices(cen);options=[]
        for i,h in enumerate(hs):
            for dst in range(5):
                if dst==[0,1,2,3,4,4][i]:continue
                b=image(T,FREQ[dst]);k=pad(h);fi=wedge(k,hc.form(k[:5],b+(0,)));assert fi
                options.append((i,dst,h,fi))
        for j in (0,1):
            check_stop();rho,sigma=RHO[j],RHO[1-j]
            roots={i:-Q(pairing(rho,h),pairing(sigma,h)) for i,h in enumerate(hs)};seen=set()
            def harddata(z,ax,leg,deriv):
                eta=add(rho,tuple(z*x for x in sigma));k0=hc.geom()[8+leg]
                seed=upper_pull({int(m):Q(v) for m,v in hard[j][ax][leg].items()},tuple(-x for x in rho))
                field=upper_pull(seed,eta);k=rotmom(k0,eta);F=wedge(k,field)
                if not deriv:return k,F,None
                dk=minus(rotmom(k0,sigma),rotmom(k0,(0,)*4))
                return k,F,plus(wedge(dk,field),wedge(k,generator(field,sigma)))
            @cache
            def atpole(z,ax,leg):return harddata(z,ax,leg,False)
            for ax in (0,1):
                for ii,di,h,F in options:
                    alpha=roots[ii]
                    for jj,dj,h2,G in options:
                        if roots[jj]!=alpha or (ii==jj and (PAT[ii]<2 or di!=dj)) or (j,ax) in seen:continue
                        k,L,_=atpole(alpha,ax,0);l,R,_=atpole(alpha,ax,1)
                        assert dot(k,pad(h))==dot(l,pad(h2))==0
                        pair0=next(((typ,op,non) for typ,op in [('metric',hr),('form',cs)] if (non:=op(L,F))),None)
                        pair1=next(((typ,op,non) for typ,op in [('metric',hr),('form',cs)] if (non:=op(R,G))),None)
                        if not pair0 or not pair1:continue
                        name0,op0,n0=pair0;name1,op1,n1=pair1;a0=max(n0,key=lambda s:abs(n0[s]));a1=max(n1,key=lambda s:abs(n1[s]))
                        bb=Q(-(-1)**j,6);a=Q(1,21);period=None;pa={}
                        if z0.period:
                            from integrated_pole_period import make
                            rawk=[hc.geom()[k0] for k0 in (8,9)]
                            ds=[minus(rotmom(k0,sigma),rotmom(k0,(0,)*4)) for k0 in rawk]
                            period,pa=make(hs,ii,jj,k,l,ds[0],ds[1],alpha)
                            if period is None:continue
                        def calculate(z,deriv):
                            K,A,Ad=harddata(z,ax,0,deriv);L,B,Bd=harddata(z,ax,1,deriv)
                            u=op0(A,F).get(a0,0);v=op1(B,G).get(a1,0);n=-(a+bb*z)/(1+z*z)
                            _,_,_,_,nu,nv=at(z,2*j)
                            assert n==nu[4]*nv[0]+nv[4]*nu[0]
                            slope=4*pairing(sigma,h)*(-pairing(sigma,h2))
                            assert 4*dot(K,pad(h))*dot(L,pad(h2))==slope*(z-alpha)**2
                            period_val,period_der=(period(K,L,deriv) if period else (1,0))
                            val=n*u*v/slope
                            if not deriv:return val*period_val
                            nd=(-bb*(1+z*z)+2*z*(a+bb*z))/(1+z*z)**2
                            return val*period_val,period_val*(nd*u*v+n*(op0(Ad,F).get(a0,0)*v+u*op1(Bd,G).get(a1,0)))/slope+val*period_der
                        if not calculate(alpha,False):continue
                        count=17 if period else 10
                        xs=[z for z in range(1,count+3) if Q(z)!=alpha][:count]
                        wt=perf_counter();ct=process_time()
                        vals=[calculate(Q(z),False)*(1+z*z) for z in xs];pol=lagrange(xs,vals)
                        tc=process_time()-ct;wc=perf_counter()-wt
                        wt=perf_counter();ct=process_time();target=calculate(Q(0),False)/alpha**2
                        c,d=calculate(alpha,True);tj=process_time()-ct;wj=perf_counter()-wt
                        evalp=lambda pp,t:Q(str(pp(__import__('flint').fmpq(str(t)))))
                        D=1+alpha**2
                        assert evalp(pol,alpha)/D==c and (evalp(pol.derivative(),alpha)-2*alpha*c)/D==d
                        assert evalp(pol,Q(0))/alpha**2==target
                        for v in (Q(-1),Q(2,5),Q(17,3)):assert evalp(pol,v)==calculate(v,False)*(1+v*v)
                        principal=c/alpha**2-d/alpha
                        measured={}
                        if period:
                            sw=perf_counter();sc=process_time();short=xs[:pol.degree()+1]
                            p2=lagrange(short,[calculate(Q(z),False)*(1+z*z) for z in short]);assert p2==pol
                            measured=dict(actual_degree_regular_cpu_s=process_time()-sc,actual_degree_regular_wall_s=perf_counter()-sw)
                        results.append(dict(center=ic,recoil=j,hard_axis=ax,neutral=[ii,jj],destinations=[di,dj],branches=[name0,name1],
                            open_components=[a0,a1],pole=str(alpha),double=str(c),single=str(d),raw_target=str(target),
                            real_principal_at_target=str(principal),regular_degree=pol.degree(),regular_points=count,period_audit=pa,**measured,regular_wall_s=wc,jet_plus_target_wall_s=wj,
                            regular_cpu_s=tc,jet_plus_target_cpu_s=tj))
                        seen.add((j,ax))
    assert results and all(Q(r['double']) for r in results)
    out=dict(rows=results,cpu_s=process_time()-st);check_stop()
    (COST/('physical-double-pole-period.json' if z0.period else 'physical-double-pole.json')).write_text(json.dumps(out,indent=2)+'\n','ascii')
    print('physical double poles',len(results),'wall regular / jet',[(round(r['regular_wall_s'],3),round(r['jet_plus_target_wall_s'],3)) for r in results],'CPU',round(out['cpu_s'],2),flush=True)
if __name__=='__main__':main()
