"""Classical component closure with the field-dependent parameters and open term.

The two SUSY parameters are independent odd external waves. The returned
diffeomorphism vector acts by the positive Lie derivative in the project
chart. Indices in the theta two-form are coordinate indices.
"""
from component_laws import *
from metric_flux import d
def interior(W,X,f):
    return total((m^(1<<a),scale(W.mul(X.get(a,{}),v),(-1)**axes(m).index(a)))
                 for m,v in f.items() for a in axes(m))
def negate(t):return {k:scale(v,-1) for k,v in t.items()}
def form_lie(W,X,f):return merge(d(W,interior(W,X,f)),interior(W,X,d(W,f)))
def oneform_lie(W,X,f):
    components=defaultdict(dict)
    for (mu,i),v in f.items():components[i][1<<mu]=v
    return {(axes(m)[0],i):v for i,w in components.items() for m,v in form_lie(W,X,w).items()}
def parameters(W,h,C,psi,s1,s2):
    e,iv,omega,F=hatted(W,h,C,psi)
    eps={a:im(W,q,Q(1,4)) for a in range(11) if (q:=bil(W,s1,(a,),s2))}
    X=total((mu,W.mul(v,eps[a])) for (a,mu),v in iv.items() if a in eps)
    susy=total((j,W.mul(X[mu],v)) for (mu,j),v in psi.items() if mu in X)
    lam=total(((a,b),scale(W.mul(z,eps[c]),-1)) for (c,a,b),z in omega.items() if c in eps)
    extra=[]
    for a,b in pairs:
        bits=(1<<a)|(1<<b)
        for m,f in F.items():
            ix=axes(m)
            first=scale(bil(W,s1,(a,b)+ix,s2),24*ETA[a]*ETA[b])
            second={}
            if m&bits==bits:
                rem=axes(m^bits);second=scale(bil(W,s1,rem,s2),48*sgn((a,b)+rem))
            extra.append(((a,b),im(W,W.mul(f,add(first,second)),Q(-1,576))))
    lam=merge(lam,total(extra))
    raw={(1<<a)|(1<<b):im(W,v,Q(1,4)) for a,b in pairs if (v:=bil(W,s1,(a,b),s2,True))}
    theta=merge(interior(W,X,C),convert_form(W,e,raw))
    return negate(X),lam,susy,theta
def ordinary(W,h,C,psi,X,lam,eps,theta):
    e,_,_=frame_data(W,h)
    dh,dc,dp=supersymmetry(W,h,C,psi,eps) if eps else ({},{},{})
    le=total(((mu,i),scale(W.mul(L,v),sg*ETA[i]))
             for (a,b),L in lam.items() for i,j,sg in ((a,b,1),(b,a,-1))
             for (mu,t),v in e.items() if t==j)
    lp=total(((mu,k),scale(W.mul(L,v),Q(1,2))) for mu,part in by_leg(psi).items()
             for ix,L in lam.items() for k,v in act(W,ix,part).items())
    return merge(dh,le,oneform_lie(W,X,e)),merge(dc,d(W,theta),form_lie(W,X,C)),merge(dp,lp,oneform_lie(W,X,psi))
def commutator(W,h,C,psi,s1,s2):
    def next_(first,second):
        a,b,c=supersymmetry(W,h,C,psi,first)
        return supersymmetry(W,merge(h,a),merge(C,b),merge(psi,c),second)
    A=next_(s1,s2);B=next_(s2,s1)
    # Both substitutions have their original one-parameter terms. Subtract
    # those before reading the mixed term, even for general coefficient data.
    a=supersymmetry(W,h,C,psi,s1);b=supersymmetry(W,h,C,psi,s2)
    return tuple(merge(X,negate(Y),Z,negate(T)) for X,Y,Z,T in zip(A,B,a,b))
@lru_cache(None)
def word(indices):
    mask=0;sg=1
    for a in indices:
        sg*=(-1)**((mask>>(a+1)).bit_count())
        if mask&(1<<a):sg*=ETA[a]
        mask^=1<<a
    return axes(mask),sg
def open_rs(W,e,E,s1,s2):
    """Apply Michishita (2.27) to an arbitrary tangent vector-spinor E^a."""
    parts=by_leg(E);acc=[]
    for n,den in ((1,16),(2,32),(5,384)):
        for A in combinations(range(11),n):
            B=im(W,bil(W,s1,A,s2),Q(1,den))
            if not B:continue
            def emit(mu,l,c,idx):
                if not c:return
                reduced,s=word(idx)
                for j,p in act(W,reduced,parts[l],True).items():
                    v=W.mul(B,p)
                    if v:acc.append(((mu,j),scale(v,s*c)))
            for mu in range(11):
                for l in parts:
                    if n==1:
                        a=A[0]
                        if mu==a:emit(mu,l,Q(-5*ETA[a],12),(l,))
                        if l==a:emit(mu,l,Q(-5*ETA[a],12),(mu,))
                        if mu==l:emit(mu,l,Q(3*ETA[l],2),(a,))
                        emit(mu,l,Q(29,144),(mu,a,l))
                    elif n==2:
                        if mu in A and l in A and mu!=l:emit(mu,l,Q(7*ETA[mu]*ETA[l]*sgn((mu,l)),2),())
                        if mu==l:emit(mu,l,Q(-ETA[l],2),A)
                        if l in A:
                            t=A[1-A.index(l)];emit(mu,l,Q(ETA[l]*sgn((l,t)),3),(mu,t))
                        if mu in A:
                            t=A[1-A.index(mu)];emit(mu,l,Q(-ETA[mu]*sgn((mu,t)),3),(t,l))
                        emit(mu,l,Q(7,72),(mu,)+A+(l,))
                    else:
                        if mu in A and l in A and mu!=l:
                            tail=tuple(j for j in A if j not in (mu,l))
                            emit(mu,l,-6*ETA[mu]*ETA[l]*sgn((mu,l)+tail),tail)
                        if mu in A:
                            tail=tuple(j for j in A if j!=mu)
                            emit(mu,l,-2*ETA[mu]*sgn((mu,)+tail),tail+(l,))
                        if l in A:
                            tail=tuple(j for j in A if j!=l)
                            emit(mu,l,-2*ETA[l]*sgn((l,)+tail),(mu,)+tail)
                        emit(mu,l,Q(5,6),(mu,)+A+(l,))
    return oneform_components(W,e,total(acc))
