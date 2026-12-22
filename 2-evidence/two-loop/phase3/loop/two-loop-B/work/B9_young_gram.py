"""Single-degeneration angular tests by the ninth row of the momentum partition."""
from fractions import Fraction as Q
from math import factorial,prod
from pathlib import Path
from hashlib import sha256
import json
W=Path(__file__).resolve().parent

def shapes(n,cap=9,bound=None):
    if not n:
        yield ();return
    if cap:
        for k in range(min(n,bound or n),0,-1):
            for rest in shapes(n-k,cap-1,k):yield (k,)+rest

def dimension(part,d):
    la=part+(0,)*(d-len(part))
    return int(prod(Q(la[i]-la[j]+j-i,j-i) for i in range(d) for j in range(i+1,d)))

def casimir_column(power,i):
    # Invariant monomials z^(power-2i) (x^2+y^2)^i. C=d(d+1)-|x|^2 Laplace.
    a=power-2*i
    v={i:power*(power+1)-a*(a-1)-4*i*i}
    if i:v[i-1]=-4*i*i
    if a>1:v[i+1]=-a*(a-1)
    return v

def act(m,vec):
    s={}
    for i,v in vec.items():
        for j,q in casimir_column(m,i).items():s[j]=s.get(j,0)+q*v
    return {i:v for i,v in s.items() if v}
def angular(m,ell):
    # Solid zonal polynomial with leading monomial z^ell, then multiply by |x|^(m-ell).
    d={0:Q(1)}
    for i in range(ell//2):
        a=ell-2*i;d[i+1]=-d[i]*Q(a*(a-1),4*(i+1)**2)
    for k in range((m-ell)//2):
        d={i:d.get(i,0)+d.get(i-1,0) for i in range(max(d)+2)}
    assert act(m,d)=={i:v*ell*(ell+1) for i,v in d.items() if v*ell}
    return d

def profile(k,m,ell):
    return prod(ell*(ell+1)-j*(j+1) for j in range(m,-1,-2))

def main():
    pr={}
    for k in (3,7,8,9,10):
        by={}
        for d in range(22):
            parts=[v for v in shapes(d, min(9,k))]
            by[d]=[sum((v[8] if len(v)==9 else 0)==j for v in parts) for j in range(3)]
            assert sum(by[d])==len(parts)
            # Complete Cauchy count at k<=9. At k=10, rank-9 is automatic for the tangent space.
            from math import comb
            H=sum(dimension(v,9)*dimension(v,k) for v in parts)
            assert H==comb(9*k+d-1,d)
        pr[k]=by
    modes=[]
    for tensor_degree in range(23):
        for ell in range(tensor_degree,-1,-2):
            h=angular(tensor_degree,ell)
            for m in range(3):
                if (ell-m)%2:continue
                v=h
                for j in range(m,-1,-2):
                    cv=act(tensor_degree,v);v={i:cv.get(i,0)-j*(j+1)*v.get(i,0) for i in set(v)|set(cv)}
                    v={i:q for i,q in v.items() if q}
                mul=profile(tensor_degree,m,ell)
                assert v=={i:q*mul for i,q in h.items() if q*mul}
                assert bool(v)==(m<ell)
                modes.append((tensor_degree,ell,m,ell-m,mul))
    # Ten normal-metric scalars: det_9^2 times sum p_i^2 times their ten traces.
    # e_i orthonormal i<=8, ninth v+t u, tenth minus sum; choose all metric testers u tensor u.
    # The exact direct Laurent expression is t^(-9)/32+t^(-8)/128.
    for t in (Q(1,3),Q(2),Q(3)):
        det2=2*t;p2=16+4*t;normal=-1/(2*t)
        exact=det2*p2*normal**10
        assert exact==Q(1,32)*t**-9+Q(1,128)*t**-8
    control=dict(slots=10,degree=20,ninth_row=2,spin=20,casimir=420,quartic_casimir=profile(20,2,20),
                 pole={'-9':'1/32','-8':'1/128'},lowest_recoil=2)
    out=W/'B9-young-gram.json'
    out.write_text(json.dumps(dict(shape_counts=pr,multipole_cases=len(modes),control=control,
        inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),W/'B8-manifest.json')}),
        separators=(',',':'))+'\n',encoding='utf-8')
    print('D=20',pr[9][20],'D=21',pr[10][21],'modes',len(modes),control,sha256(out.read_bytes()).hexdigest())
if __name__=='__main__':main()
