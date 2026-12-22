"""A regular absolute ten-field counterterm with an angular Gram residue at precisely D9 radial order.
All values use the polarized symbol with the common factorials of identical legs removed.
"""
from B8_nine_plane_d9 import W,PACK,ZipFile,json,sha256,fmpz_mat
from fractions import Fraction as Q
from itertools import combinations
from math import prod
from pathlib import Path
from random import Random
from flint import fmpq_mat,fmpz_poly

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))

def sample(g,epsilon):
    h=[[a+epsilon*b for a,b in zip(x,y)] for x,y in zip(g['center'],g['hard_velocity'])]
    if epsilon==1:
        return h,g['at_one_dual_a'],g['at_one_dual_b']
    C=fmpq_mat([[int(i==j)*h[i][k] for j in range(10) for k in range(5)] for i in range(10)]
               +[[int(k==a) for j in range(10) for k in range(5)] for a in range(5)])
    X=fmpq_mat([[a,b] for a,b in zip(sum(g['at_one_dual_a'],[]),sum(g['at_one_dual_b'],[]))])
    Y=X-C.transpose()*(C*C.transpose()).solve(C*X)
    # Apply a common slope scale (separate from every release normalization).
    from math import lcm
    scale=lcm(*(int(x.q) for row in Y.tolist() for x in row))
    aa,bb=([[int(Y[5*i+j,k]*scale) for j in range(5)] for i in range(10)] for k in (0,1))
    return h,aa,bb

def testers(h):
    rng=Random(12317)
    def trans(p):
        j=next(i for i,v in enumerate(p) if v)
        v=[rng.randint(-4,4)*p[j] for i in range(5)]
        v[j]-=dot(v,p)//p[j]
        assert dot(v,p)==0
        return v
    u=[trans(p) for p in h[:8]]
    triples=[[trans(p) for j in range(3)] for p in h[8:]]
    assert all(fmpz_mat(x).rank()==3 for x in triples)
    return u,triples

def cofactor(h,v):
    M=[y+x for x,y in zip(h[:9],v[:9])]
    return [(-1)**j*int(fmpz_mat([r[:j]+r[j+1:] for r in M]).det()) for j in range(10)]

def form(H,v,pair,inds,fi,N):
    # F_i(N,p_r,p_s,p_t) = det of four covectors on four vectors.
    # First covector is p_i (through the Witt pairing), remaining are the three pure dual polarizations.
    # p_i dot N = 0. The first nine external momenta determine N, and conservation includes the tenth.
    matrix=[[0]+[pair[fi][k] for k in inds]]
    for e in v:
        matrix.append([dot(e,N[:5])]+[dot(e,H[k]) for k in inds])
    return int(fmpz_mat(matrix).det())

def numerator(h,v,u,triples,b8):
    n=cofactor(h,v);D=2*dot(n[:5],n[5:])
    assert all(dot(n[:5],y)+dot(n[5:],x)==0 for x,y in zip(h,v))
    P=[[dot(x,b)+dot(y,a) for y,b in zip(h,v)] for x,a in zip(h,v)]
    assert all(P[i][i]==0 for i in range(10))
    ff=sum(form(h,triples[0],P,I,8,n)*form(h,triples[1],P,I,9,n) for I in combinations(range(8),3))
    common=P[8][9]**6*prod(dot(x,n[:5])**2 for x in u[:7])*dot(u[7],n[:5])*ff
    # Wave eight in A is u sym b8. The constant rigid variation is u sym h8;
    # these differ modulo the linearized gauge wave u sym p8 by -u sym v8.
    ward=common*dot(h[7],n[5:])
    assert ward==-common*dot(v[7],n[:5])
    return common*dot(b8,n[:5]),ward,D

def at(h,a,b,t,s,u,tri):
    v=[[t*x+s*y for x,y in zip(aa,bb)] for aa,bb in zip(a,b)]
    raw,ward,d=numerator(h,v,u,tri,b[7])
    assert d
    return Q(raw,d**9),Q(ward,d**9)

def interpolation(values):
    # Newton forward differences on 0,1,..., with integer-coefficient reconstruction.
    from math import factorial
    v=list(values);levels=[];f=fmpz_poly([1]);poly=fmpz_poly([])
    for n in range(len(v)):
        a,r=divmod(v[0],factorial(n));assert r==0
        poly+=a*f;f*=fmpz_poly([-n,1])
        v=[y-x for x,y in zip(v,v[1:])]
    return poly

def main():
    with ZipFile(PACK) as z:
        raw=z.read('d9-ordinary-cut-coverage.json');g=json.loads(raw)['geometries'][0]
    results=[]
    for epsilon in (1,0):
        h,a,b=sample(g,epsilon);u,tri=testers(h)
        amp,ward=at(h,a,b,0,1,u,tri);assert amp and ward==-amp
        for s in (-3,2,4):
            x,y=at(h,a,b,0,s,u,tri)
            assert x*s==amp and y==ward
        d=dict(epsilon=epsilon,bosonic_s_minus_one=str(amp),rigid_s_zero=str(ward),
               scalar_vectors=u,form_vectors=tri)
        if epsilon==1:
            vals=[];gvals=[];wards=[]
            for z in range(82):
                v=[[x+z*y for x,y in zip(aa,bb)] for aa,bb in zip(a,b)]
                f,w,G=numerator(h,v,u,tri,b[7]);vals.append(f);gvals.append(G);wards.append(w)
            num=interpolation(vals);den=interpolation(gvals[:10]);wnum=interpolation(wards)
            assert num.degree()==80 and den.degree()==9 and wnum.degree()==81
            assert num.gcd(den).degree()==wnum.gcd(den).degree()==0
            assert Q(int(num[80]),int(den[9])**9)==amp
            assert Q(int(wnum[81]),int(den[9])**9)==ward
            known=json.loads((W/'B8-angular-gram.json').read_bytes())
            assert den==-int(known['content'])*fmpz_poly(list(map(int,known['primitive_coefficients'])))
            d.update(angular_numerator=list(map(str,num.coeffs())),rigid_angular_numerator=list(map(str,wnum.coeffs())),
                angular_gram=list(map(str,den.coeffs())),gram_pole_order=9,regular_at_all_ordinary_cuts=501)
        results.append(d)
    out=W/'B9-plane-contact.json';out.write_text(json.dumps(dict(results=results,script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
       input_sha256=sha256(raw).hexdigest()),separators=(',',':'))+'\n')
    for r in results:print('epsilon',r['epsilon'],'bosonic and opposite rigid coefficient',r['bosonic_s_minus_one'][:100],flush=True)
    print(sha256(out.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':
    main()
