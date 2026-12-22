"""C equation from actual metric and potential plane jets.

Computes the complete classical bosonic contribution and the explicit
beta*X8(LC) source. The invariant corrections -Kbar and L2 enter with
their separate variational derivatives. Minkowski signature is (-,+,...,+).
"""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, permutations
from functools import cache
import argparse,json
from wave_jets import Waves, add, scale, unit, merge, ONE, frame_data

N=11
ETA=(-1,)+(1,)*10
TOP=(1<<N)-1


@cache
def sign(a,b):
    if a&b:
        return 0
    return (-1)**sum((b%(1<<i)).bit_count() for i in range(N) if a&(1<<i))


def collected(terms):
    rows=defaultdict(list)
    for k,p in terms:
        if p:
            rows[k].append(p)
    return {k:v for k,parts in rows.items() if (v:=add(*parts))}


def wedge(W,A,B):
    return collected((i|j,scale(W.mul(x,y),s)) for i,x in A.items() for j,y in B.items()
                     if (s:=sign(i,j)))


def d(W,A):
    return collected((mask|(1<<i),scale(W.d(i,v),s)) for mask,v in A.items()
                     for i in range(N) if (s:=sign(1<<i,mask)))


def mm(W,A,B):
    adj=defaultdict(list)
    for (j,k),q in B.items():
        adj[j].append((k,q))
    forms=defaultdict(list)
    for (i,j),p in A.items():
        for k,q in adj[j]:
            w=wedge(W,p,q)
            if w:
                forms[i,k].append(w)
    return {k:f for k,parts in forms.items() if (f:=merge(*parts))}


def curvature(W,conn):
    D={k:f for k,p in conn.items() if (f:=d(W,p))}
    sq=mm(W,conn,conn)
    return {k:f for k in sorted(set(D)|set(sq)) if (f:=merge(D.get(k,{}),sq.get(k,{})))}


def characteristic(W,R):
    R2=mm(W,R,R)
    tr2=merge(*(p for (i,j),p in R2.items() if i==j))
    # Trace of R² R² needs only reverse tangent entries.
    tr4=merge(*(wedge(W,p,R2[j,i]) for (i,j),p in R2.items() if (j,i) in R2))
    tr22={m:scale(v,Q(-1,4)) for m,v in wedge(W,tr2,tr2).items()}
    return merge(tr4,tr22)


def metric(W,e,inverse=False):
    # e[mu,a] or inverse[a,mu]. Both products contract the tangent leg.
    rows=defaultdict(list)
    for key,p in e.items():
        mu,a=key[::-1] if inverse else key
        rows[a].append((mu,p))
    return collected(((i,j),scale(W.mul(x,y),ETA[a])) for a,row in rows.items()
                     for i,x in row for j,y in row)


def connection(W,g,gi):
    upper=defaultdict(list)
    for (i,s),p in gi.items():
        upper[s].append((i,p))
    comps=defaultdict(list)
    # Three derivatives in the first-kind Christoffel formula.
    for (b,c),p in g.items():
        for axis in range(N):
            dp=W.d(axis,p)
            if not dp:
                continue
            for a,v in upper[c]:
                term=scale(W.mul(v,dp),Q(1,2))
                if term:
                    comps[a,b,axis].append(term)
                    comps[a,axis,b].append(term)
            for a,v in upper[axis]:
                term=scale(W.mul(v,dp),Q(-1,2))
                if term:
                    comps[a,b,c].append(term)
    conn=defaultdict(dict)
    for (a,b,axis),parts in comps.items():
        if p:=add(*parts):
            conn[a,b][1<<axis]=p
    return dict(conn)


def hodge(W,F,gi,det):
    # Exterior fourth power of the inverse metric applied to each basis
    # covector. The wedge product generates the correct signed minors.
    raised_columns=defaultdict(dict)
    for (a,i),p in gi.items():
        raised_columns[i][1<<a]=p
    terms=[]
    for mask,p in F.items():
        form={0:p}
        for i in range(N):
            if mask&(1<<i):
                form=wedge(W,form,raised_columns[i])
        for A,c in form.items():
            terms.append((TOP^A,scale(W.mul(det,c),sign(A,TOP^A))))
    return collected(terms)


def source(W,frame,C):
    e,ei,det=frame_data(W,frame)
    g,gi=metric(W,e),metric(W,ei,True)
    F=d(W,C)
    current=hodge(W,F,gi,det)
    classical=merge({m:scale(v,-1) for m,v in d(W,current).items()},
                    {m:scale(v,Q(1,2)) for m,v in wedge(W,F,F).items()})
    X=characteristic(W,curvature(W,connection(W,g,gi)))
    return classical,X


def basis_vec(*indices):
    return [int(i in indices) for i in range(N)]


def polarized_example(extra_frame=False):
    # Lower h=2 sym(frame fluctuation) = a tensor a at linear order.
    momenta=[basis_vec(2*i,8) for i in range(4)]
    vs=[basis_vec(2*i+1,9) for i in range(4)]
    if extra_frame:
        momenta.append(basis_vec(1,2,10))
        vs.append(basis_vec(0,5,9))
    W=Waves(momenta)
    h=collected(((u,a),unit(1<<j,Q(v[u]*v[a]*ETA[a],2)))
                for j,v in enumerate(vs) for u in range(N) for a in range(N) if v[u] and v[a])
    return W,h,vs


def linear_expected(W,vs):
    # Independent factorization R_(i) = (-1/2)(p_i wedge a_i) tensor
    # (p_i^sharp a_i - a_i^sharp p_i); four factors remove the sign.
    ps=W.momenta[:4]
    def dot(a,b):
        return sum(ETA[i]*x*y for i,(x,y) in enumerate(zip(a,b)))
    def tr(indices):
        result=0
        for bits in range(1<<len(indices)):
            factors=[(vs[i],ps[i]) if bits&(1<<j) else (ps[i],vs[i]) for j,i in enumerate(indices)]
            term=(-1)**bits.bit_count()
            for j,(_,right) in enumerate(factors):
                term*=dot(right,factors[(j+1)%len(indices)][0])
            result+=term
        return result
    scalar=sum(tr(order)-Q(tr(order[:2])*tr(order[2:]),4) for order in permutations(range(4)))/16
    product={0:ONE}
    for p,v in zip(ps,vs):
        for vec in (p,v):
            product=wedge(W,product,{1<<i:scale(ONE,c) for i,c in enumerate(vec) if c})
    return {mask:unit(15,scalar*c[0]) for mask,c in product.items() if scalar*c[0]}


def check():
    W,h,vs=polarized_example()
    E,X=source(W,h,{})
    expected=linear_expected(W,vs)
    assert E=={} and expected and X==expected
    W2=Waves([basis_vec(0),basis_vec(4)])
    C={14:unit(1),224:unit(2)}
    E2,X2=source(W2,{},C)
    assert X2=={} and E2[255][6]==1
    return dict(four_metric_X8_volume_0_to_7=str(expected[255][30]),
                nonzero_eight_form_components=len(X),two_C_flux_square=1)


def main():
    args=argparse.ArgumentParser(description=__doc__)
    args.add_argument('--fifth',action='store_true',help='include a fifth nonconstant metric perturbation')
    args.add_argument('--input',help='JSON array of waves with momentum and optional frame and C entries')
    q=args.parse_args()
    if q.input:
        with open(q.input,encoding='utf-8') as stream:
            rows=json.load(stream)
        W=Waves([row['momentum'] for row in rows])
        frame=collected(((int(i),int(a)),unit(1<<j,c)) for j,row in enumerate(rows)
                        for i,a,c in row.get('frame',[]))
        C=collected((int(mask),unit(1<<j,c)) for j,row in enumerate(rows)
                    for mask,c in row.get('C',[]))
        if any(mask<0 or mask>TOP or mask.bit_count()!=3 for mask in C):
            raise ValueError('C components must have three distinct exterior axes')
        if any(i not in range(N) or a not in range(N) for i,a in frame):
            raise ValueError('frame components use axes 0 through 10')
        classical,X=source(W,frame,C)
        read=2*((1<<len(rows))-1)
        def packed(form):
            return {str(m):str(p[read]) for m,p in sorted(form.items()) if read in p}
        print(json.dumps(dict(classical=packed(classical),X8=packed(X))))
    elif q.fifth:
        W,h,vs=polarized_example(True)
        _,X=source(W,h,{})
        data={str(m):str(p[62]) for m,p in X.items() if 62 in p}
        assert data
        print(json.dumps(data,sort_keys=True))
    else:
        print(json.dumps(check()))


if __name__=='__main__':
    main()
