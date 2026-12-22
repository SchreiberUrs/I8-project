"""Soft pure-gauge span and the two independently normalized six-state data."""
from fractions import Fraction as Q
from itertools import combinations, product
from pathlib import Path
from B9_rank3_strict import W, Mat, sha256, json


def axis(i):
    return tuple(int(i==j) for j in range(10))


def add(a,b,v=1):
    return tuple(i+v*j for i,j in zip(a,b))


def inner(a,b):
    return sum(a[j]*b[(j+5)%10] for j in range(10))


def nulls():
    yield from (axis(i) for i in range(10))
    for i,j in combinations(range(10),2):
        for sign in (-1,1):
            q=add(axis(i),axis(j),sign)
            if inner(q,q)==0:
                yield q
    for i,j in combinations(range(5),2):
        for signs in product((-1,1),repeat=2):
            a,b=signs
            yield add(add(axis(i),axis(j),a),add(axis(5+i),axis(5+j),-a),b)


def perpendicular(k):
    f=tuple(k[(i+5)%10] for i in range(10))
    j=next(i for i in range(10) if f[i])
    assert abs(f[j])==1
    return [add(axis(i),axis(j),-f[i]*f[j]) for i in range(10) if i!=j]


def wave(k,p,indices,states):
    if p==1:
        return k
    if p==2:
        u=states[0]
        return [k[i]*u[j]-k[j]*u[i] for i,j in indices]
    u,v=states
    return [k[i]*(u[j]*v[z]-u[z]*v[j])+k[j]*(u[z]*v[i]-u[i]*v[z])+
            k[z]*(u[i]*v[j]-u[j]*v[i]) for i,j,z in indices]


def span():
    ks=list(nulls())
    assert all(inner(k,k)==0 for k in ks)
    bil=Mat([[k[i]*k[j] for i in range(10) for j in range(i,10)] for k in ks])
    dims=dict(traceless_symmetric=bil.rank())
    assert dims["traceless_symmetric"]==54
    for p in (1,2,3):
        inds=list(combinations(range(10),p))
        rows=[]
        for k in ks:
            per=perpendicular(k)
            rows.extend(wave(k,p,inds,s) for s in combinations(per,p-1))
        rank=Mat(rows).rank()
        assert rank==len(inds)
        dims["potential_"+str(p)]=rank
    return dict(dimensions=dims,null_directions=len(ks))


def fixture():
    r4=9**4*15**4
    o2=6*(-47781576)
    m_state=Q(3,131072)
    primary=Q(155957909666711625,8192)+r4*o2*m_state*(-Q(1,135))
    secondary=Q(2321263938497625,57344)+r4*o2*m_state*Q(1,14175)
    assert primary==Q(1219454416688625,64) and secondary==Q(9032995679175,224)
    return dict(g2_div_pi4=str(primary),g3_div_pi6=str(secondary),
                c2_over_genus1_squared=str(Q(1,30720)/Q(1,96)**2))


def run():
    m=W.parents[2]/"work"
    f=W/"B9-lower-physical.json"
    data=dict(ten_dimensional_soft_span=span(),six_state=fixture(),inputs={p.name:sha256(p.read_bytes()).hexdigest()
              for p in (Path(__file__),m/"six-particle-check"/"SIX-PARTICLE-CHECK.md",
                        m/"six-particle-check"/"FOLLOWUP-NORMALIZATION.md",m/"two-loop-strategy"/"verify_six_wave_lift.py")})
    f.write_text(json.dumps(data,separators=(",",":"))+"\n",encoding="utf-8")
    print(data["ten_dimensional_soft_span"],data["six_state"],sha256(f.read_bytes()).hexdigest())


if __name__=="__main__":
    run()
