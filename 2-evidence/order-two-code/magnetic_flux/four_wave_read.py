"""Four-wave amplitudes of the complete physical multiplet through order two.

All labels are incoming, on shell and conserved. Polarizations are frame,
coordinate three-form and gravitino components in the classical action chart.
The two local reads are polynomials even when a Mandelstam invariant vanishes.
"""
from component_action import *
from field_euler import local_euler
from classical_superforms import Classical
from metric_flux import hodge,metric
from wave_jets import scalar_tensor
from itertools import combinations
import json

def bosonic_euler(W,h,C):
    geo=Classical(W,h,C,{});_,iv,det=frame_data(W,h)
    Ric=defaultdict(list)
    for (a,b),f in geo.connection_curvature.items():
        for m,v in f.items():
            i,j=axes(m)
            for x,y,sg in ((a,b,1),(b,a,-1)):
                if x==i:Ric[y,j].append(scale(v,sg*ETA[x]))
                if x==j:Ric[y,i].append(scale(v,-sg*ETA[x]))
    Ric={k:add(*vs) for k,vs in Ric.items()};sc=add(*(scale(Ric.get((a,a),{}),ETA[a]) for a in range(11)))
    F=geo.F;adj=defaultdict(list)
    for m,v in F.items():
        I=axes(m)
        for i,a in enumerate(I):
            J=I[:i]+I[i+1:];adj[J].append((a,scale(v,(-1)**i)))
    T=[]
    for J,terms in adj.items():
        for a,p in terms:
            for b,q in terms:T.append(((a,b),scale(W.mul(p,q),Q(prod(ETA[j] for j in J),2))))
    fn=add(*(scale(W.mul(v,v),prod(ETA[a] for a in axes(m))) for m,v in F.items()))
    low=merge(Ric,{a:scale(v,-1) for a,v in total(T).items()},
              {(a,a):scale(add(scale(sc,Q(-1,2)),scale(fn,Q(1,4))),ETA[a]) for a in range(11)})
    eh=total(((mu,a),scale(W.product(det,iv.get((b,mu),{}),v),-2*ETA[b])) for (b,a),v in low.items()
             for mu in range(11))
    bare=d(W,C);H=hodge(W,bare,metric(W,iv,True),det)
    form=merge({m:scale(v,-1) for m,v in d(W,H).items()},
               {m:scale(v,Q(1,2)) for m,v in wedge(W,bare,bare).items()})
    from metric_flux import sign
    return eh,{2047^m:scale(v,sign(2047^m,m)) for m,v in form.items()}

def select(fields,mask,exact=False):
    def keep(k):return (k>>1)==mask if exact else not ((k>>1)&~mask)
    return tuple({i:q for i,p in d0.items() if (q:={k:v for k,v in p.items() if keep(k)})} for d0 in fields)

def summed(W,mask):return W.momentum(mask)
def square(p):return sum(ETA[a]*v*v for a,v in enumerate(p))
def slashed(W,k,v):
    return total((j,scale(p,num)) for a,num in enumerate(k) if num for j,p in act(W,(a,),v).items())

def sources(W,fields,mask):
    h,C,p=select(fields,mask)
    # Mixed fermion parity has only a vector-spinor current. On a same-parity
    # pair the bosonic current follows from the actual action or its compact
    # bosonic Euler expression.
    if (mask&W.odd).bit_count()%2:
        eh,ec={},{};ep=rs(W,h,C,p)
    elif p:
        from fermion_pair_source import currents
        eh,ec=currents(W,p);ep={}
    else:
        eh,ec=bosonic_euler(W,h,C);ep={}
    return select((eh,ec,ep),mask,True)

def numerator_current(W,fields,mask,verify=True):
    S,T,U=sources(W,fields,mask);k=summed(W,mask);v2=square(k)
    # Linear de Donder graviton, transverse three-form and gamma-traceless
    # gravitino inverses, with the common propagator 1/k^2 removed.
    bar={(a,b):scale(v,-ETA[a]) for (a,b),v in S.items()}
    tr=add(*(scale(bar.get((a,a),{}),ETA[a]) for a in range(11)))
    full=merge(bar,{(a,a):scale(tr,Q(-ETA[a],9)) for a in range(11)})
    h={(a,b):scale(v,Q(ETA[b],2)) for (a,b),v in full.items()}
    C={m:scale(v,-prod(ETA[a] for a in axes(m))) for m,v in T.items()}
    by=by_leg(U)
    gt=total((j,scale(x,ETA[a])) for a,sp in by.items() for j,x in act(W,(a,),sp).items())
    p={}
    for a in range(11):
        f=merge({j:scale(v,-1) for j,v in by.get(a,{}).items()},
                {j:scale(z,Q(1,9)) for j,z in act(W,(a,),gt).items()})
        for j,z in slashed(W,k,f).items():p[a,j]=scale(z,ETA[a])
    fields2=(h,C,p)
    if verify:
        for a,b in pairs:
            if bar.get((a,b),{})!=bar.get((b,a),{}):raise ArithmeticError('Lorentz current')
        eh,ec=bosonic_euler(W,h,C);ep=rs(W,h,C,p)
        for lhs,rhs in zip((eh,ec,ep),(S,T,U)):
            if merge(lhs,{i:scale(v,v2) for i,v in rhs.items()}):raise ArithmeticError('amputated kinetic inverse')
    return fields2

def scalar(p,mask):
    return tuple(p.get(2*mask+j,Q(0)) for j in (0,1))

def amplitude(W,fields,lam_over_t=Q(1),verify=True):
    if len(W.momenta)!=4 or any(summed(W,15)):raise ValueError('expect four conserved incoming momenta')
    for i,k in enumerate(W.momenta):
        if square(k):raise ValueError('mass shell')
        h,C,p=select(fields,1<<i)
        e,c=bosonic_euler(W,h,C)
        if e or c or rs(W,h,C,p):raise ValueError('linearized Euler equation')
    channels=(3,5,9)
    chan={m:square(summed(W,m)) for m in channels};P=prod(chan.values())
    contact=scalar(L(W,*fields),15);local=list(scale0(contact,P));exchange={};eff=[]
    for m in (3,5,9,6,10,12):
        v=numerator_current(W,fields,m,verify);other=select(fields,15^m)
        z=scalar(L(W,*(merge(a,b) for a,b in zip(other,v))),15)
        ref=m if m in chan else 15^m;factor=prod(c for a,c in chan.items() if a!=ref)
        for i in range(2):local[i]+=z[i]*factor/2
        exchange[m]=z
        if chan[ref]:eff.append(tuple(scalar_tensor(t,1/chan[ref]) for t in v))
    if verify:
        if any(exchange[m]!=exchange[15^m] for m in channels):raise ArithmeticError('sewing adjoint')
        if P:
            dressed=tuple(merge(f,*(q[j] for q in eff)) for j,f in enumerate(fields))
            if scalar(L(W,*dressed),15)!=tuple(x/P for x in local):raise ArithmeticError('effective action')
    return dict(s=chan[3],t=chan[5],u=chan[9],P=P,M0=tuple(x/P for x in local) if P else None,
                M1=scale0(local,lam_over_t),M2=scale0(local,Q(3,10)*P*lam_over_t**2),contact=contact,
                exchange=exchange)
def scale0(v,c):return tuple(x*c for x in v)
def inputs(waves):
    W=Waves([x['p'] for x in waves],[i for i,x in enumerate(waves) if x['kind']=='psi'])
    sets={s:[] for s in ('frame','C','psi')}
    for i,x in enumerate(waves):
        k=x['kind']
        for *I,v in x['entries']:
            if k=='C':
                if len(I)!=3 or I!=sorted(set(I)):raise ValueError('ordered 3-form axes')
                I=sum(1<<a for a in I)
            else:I=tuple(I)
            re,im=v if isinstance(v,list) else (v,0)
            sets[k].append((I,add(unit(1<<i,Q(re)),unit(1<<i,Q(im),1))))
    return W,tuple(total(sets[k]) for k in ('frame','C','psi'))
def encode(v):
    if isinstance(v,dict):return {str(k):encode(z) for k,z in v.items()}
    if isinstance(v,(tuple,list)):return [encode(z) for z in v]
    return None if v is None else str(v)
if __name__=='__main__':
    import sys
    data=json.load(open(sys.argv[1]));W,fields=inputs(data['waves'])
    print(json.dumps(encode(amplitude(W,fields,Q(data.get('lambda_over_t',1))))))
