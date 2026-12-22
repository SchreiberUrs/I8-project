"""Check a new plane-only lower column independently by orthogonal projection.
Uses the inverse nine-momentum Gram matrix, no chosen normal, cofactor, spin
frame or B implementation. All projected form contractions are rational.
"""
from fractions import Fraction as Q
from itertools import combinations, permutations
from math import lcm, prod
from zipfile import ZipFile
import json
from audit_evidence import B, RELEASE, eliminate, read, mod

ARCHIVE = RELEASE/"2-evidence/provenance/collab/certificates/order3-diagnostics/ordinary-transfer/D9-ordinary-ten-wave.zip"

def dot(x,y):
    return sum(a*b for a,b in zip(x,y,strict=True))

def witt(x,y):
    return dot(x[:5],y[5:])+dot(y[:5],x[5:])

def mm(x,y):
    cols = list(zip(*y,strict=True))
    return [[dot(row,col) for col in cols] for row in x]

def solve(m,rhs):
    a,piv,_ = eliminate([list(x)+list(y) for x,y in zip(m,rhs,strict=True)],len(m))
    assert len(piv)==len(m)
    return [row[len(m):] for row in a]

def sample(data,e):
    hard = [[p+e*d for p,d in zip(row,v,strict=True)]
            for row,v in zip(data["center"],data["hard_velocity"],strict=True)]
    x = list(map(list,zip(sum(data["at_one_dual_a"],[]),sum(data["at_one_dual_b"],[]),strict=True)))
    c = [[int(i==j)*hard[i][k] for j in range(10) for k in range(5)] for i in range(10)]
    c.extend([[int(k==a) for j in range(10) for k in range(5)] for a in range(5)])
    ct = list(zip(*c,strict=True))
    delta = mm(ct,solve(mm(c,ct),mm(c,x)))
    y = [[a-b for a,b in zip(v,d,strict=True)] for v,d in zip(x,delta,strict=True)]
    assert not any(z for row in mm(c,y) for z in row)
    scale = lcm(*(q.denominator for row in y for q in row))
    rays = [[[int(y[5*i+j][k]*scale) for j in range(5)] for i in range(10)] for k in (0,1)]
    return hard,*rays

def triple_minors(columns,targets):
    v = [[witt(a,b) for b in targets] for a in columns]
    signed = [(p,(-1)**sum(i>j for i,j in combinations(p,2))) for p in permutations(range(3))]
    out = []
    for omit in range(4):
        r = [z for i,z in enumerate(v) if i!=omit]
        out.append((-1)**omit * sum(s*prod(r[i][p[i]] for i in range(3)) for p,s in signed))
    return out

def symbol(sample,record,t,s):
    hard,a,b = sample
    zeros = (0,)*5
    p = [tuple(x)+tuple(t*y0+s*y1 for y0,y1 in zip(l0,l1,strict=True))
         for x,l0,l1 in zip(hard,a,b,strict=True)]
    assert not any(witt(x,x) for x in p) and not any(map(sum,zip(*p,strict=True)))
    gram = [[witt(x,y) for y in p[:9]] for x in p[:9]]
    inv = solve(gram,[[int(i==j) for j in range(9)] for i in range(9)])
    def normal(x,y):
        vx = [witt(x,q) for q in p[:9]]
        vy = [witt(y,q) for q in p[:9]]
        return witt(x,y)-dot(vx,[dot(row,vy) for row in inv])
    u = [zeros+tuple(x) for x in record["scalar_vectors"]]
    col = [[p[j+8]]+[zeros+tuple(x) for x in row] for j,row in enumerate(record["form_vectors"])]
    f = [[normal(x,y) for y in col[1]] for x in col[0]]
    assert not any(f[0]) and not any(row[0] for row in f)
    v = Q(0)
    for I in combinations(p[:8],3):
        left,right = [triple_minors(z,I) for z in col]
        v += dot(left,[dot(row,right) for row in f])
    common = witt(p[8],p[9])**6 * prod(normal(x,x) for x in u[:7])*v
    return (common*normal(u[7],zeros+tuple(b[7])),
            common*normal(u[7],tuple(hard[7])+zeros))

def at(poly,x):
    out = 0
    for a in reversed(poly):
        out = x*out+a
    return out

def run():
    with ZipFile(ARCHIVE) as z:
        data = json.loads(z.read("d9-ordinary-cut-coverage.json"))
    geo = data["geometries"][0]
    records = read(B/"B9-plane-contact.json")["results"]
    trace_data = read(B/"B9-contact-replay.json")
    field = []
    for r in records:
        kin = sample(geo,r["epsilon"])
        bos,rigid = Q(r["bosonic_s_minus_one"]),Q(r["rigid_s_zero"])
        assert bos!=0 and rigid==-bos
        for s in (1,2):
            assert symbol(kin,r,0,s) == (bos/s,rigid)
        if r["epsilon"] == 1:
            den = list(map(int,r["angular_gram"]))
            num = list(map(int,r["angular_numerator"]))
            wnum = list(map(int,r["rigid_angular_numerator"]))
            assert len(den)==10 and len(num)==81 and len(wnum)==82
            for s in (-1,3):
                divisor = at(den,s)**9
                assert symbol(kin,r,1,s) == (Q(at(num,s),divisor),Q(at(wnum,s),divisor))
            slopes = geo["slopes"]
            assert len(slopes)==501 and all(b and at(den,Q(-a,b))!=0 for a,b in slopes)
            # Trace of the field element by Newton sums of all nine algebraic roots.
            n = len(den)-1
            coeff = [Q(den[n-k],den[n]) for k in range(n+1)]
            power = [n]
            for k in range(1,n):
                power.append(-k*coeff[k]-sum(coeff[j]*power[k-j] for j in range(1,k)))
            tr = dot(power,list(map(Q,trace_data["local_residue_coefficients"])))
            assert tr == Q(num[-1],den[-1]**9) == bos == Q(trace_data["trace_of_nine_G_union"])
        field.append([r["epsilon"],mod(bos),mod(rigid)])
    assert field == [[1,26608,38929],[0,43987,21550]]
    return {"nine_plane_regular_contact": True,"samples_epsilon_bosonic_rigid_mod65537":field,
            "ordinary_factorization_roots_avoiding_Gram":501,"Gram_field_degree":9,
            "finite_Gram_residue_sum_equals_infinity_coefficient_Q":True}

if __name__ == "__main__":
    print(json.dumps(run(),indent=2))
