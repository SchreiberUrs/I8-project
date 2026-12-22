"""Spin(7) pure-spinor sheaf and invariant bounds for the two-plane first-normal complex."""
from functools import cache
from itertools import product, permutations, combinations
from math import comb
from pathlib import Path
from B9_rank3_strict import Mat,E,gamma,axis,join,ker,W,sha256,json


def clifford_samples():
    ids=tuple(4*i for i in range(8))
    vac=join([axis(32,i) for i in ids])
    gm=[]
    for x in (E[2],E[3],E[4],E[7],E[8],E[9],E[10]):
        full=gamma(x)*vac
        a=Mat([[full[i,j] for j in range(8)] for i in ids])
        assert full==vac*a
        gm.append(a)
    B=Mat(8,8)
    for i in range(8):
        k=i.bit_count()
        inv=sum(1 for a in range(3) for b in range(a) if i & 1<<a and not i & 1<<b)
        B[i,7^i]=(-1)**(k*(k+1)//2+inv)
    assert B.transpose()==B and all(g.transpose()*B==-B*g for g in gm)
    g=axis(8,0)
    n=axis(8,7)
    T=join([x*g for x in gm])

    assert T.rank()==4 and join([x*g for x in gm]+[x*n for x in gm[:3]]).rank()==7
    assert (g.transpose()*B*n)[0,0]==1
    assert join([x*(g+n) for x in gm]).rank()==7
    # Plane five-dimensional tangent Clifford map; use two missing orthogonal normals
    # from the last transverse null pair and the eleventh line respectively.
    tangent=gm[:2]+gm[3:5]+[gm[2]-gm[5]]
    found={}
    for ii in range(8):
        for jj in range(ii,8):
            for s in (0,1,-1):
                v=axis(8,ii)+s*axis(8,jj)
                if not any(v.entries()):
                    continue
                norm=(v.transpose()*B*v)[0,0]
                r=join([x*v for x in tangent]).rank()
                found.setdefault((int(bool(norm)),r),[str(z) for z in v.entries()])
    assert set(found)=={(1,5),(0,3),(0,4)}
    return dict(ambient_rank=[4,7],transverse_jacobian_rank=3,
                plane_samples={str(k):v for k,v in sorted(found.items())})


def half_weight(negative):
    rho=(5,3,1)
    tgt=sorted([(-x if (x+1)//2 in negative else x) for x in rho],reverse=True)
    return tuple((a-b)//2 for a,b in zip(tgt,rho))


@cache
def sym_ext(M,j,k,x):
    if min(x)<0 or sum(x)!=j+k:
        return 0
    total=0
    for i in range(min(k,x[0],M)+1):
        for y in range(max(0,k-i-min(x[2],M)),min(k-i,x[1],M)+1):
            z=k-i-y
            total+=comb(M,i)*comb(M,y)*comb(M,z)*comb(M+x[0]-i-1,x[0]-i)*comb(M+x[1]-y-1,x[1]-y)*comb(M+x[2]-z-1,x[2]-z)
    return total


def hookchar(M,a,e,x):
    return sum((-1)**j*sym_ext(M,a+j,e-j,x) for j in range(e+1))


def hookmult(M,a,e,x):
    rho=(2,1,0)
    total=0
    for perm in permutations(range(3)):
        sign=(-1)**sum(i>j for i,j in combinations(perm,2))
        y=tuple(x[i]+rho[i]-rho[perm[i]] for i in range(3))
        total+=sign*hookchar(M,a,e,y)
    return total


def run():
    rec={}
    for m in range(4,11):
        M=m-3
        groups=[]
        for D in range(32):
            for q in range(4):
                for neg in combinations((1,2,3),q):
                    k=sum(neg)
                    a=D-k
                    e=3*m-48+2*D+k
                    if a<=0 or not 0<=e<3*M:
                        continue
                    d=1-k-M-e
                    assert not d%2
                    lam=tuple(u-d//2 for u in half_weight(neg))
                    if min(lam)<0 or sum(lam)!=a+e:
                        continue
                    assert k+q==30-3*m
                    mult=hookmult(M,a,e,lam)
                    assert mult>=0
                    if mult:
                        groups.append(dict(k=k,D=D,a=a,e=e,GL3=lam,label_multiplicity=mult))
        rec[m]=groups
    # A spin-zero component at a=0 is handled separately by the ordinary line on P^7.
    assert {m:sorted({r['k'] for r in rows}) for m,rows in rec.items()}=={4:[],5:[],6:[],7:[6],8:[4],9:[2],10:[0]}
    f=W/"B9-rank2-ambient.json"
    data=dict(geometry=clifford_samples(),positive_c_first_page=rec,zero_c_strict=[9,7],
              inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),W/"B9-rank2-strict.json")})
    f.write_text(json.dumps(data,separators=(",",":"))+"\n",encoding="utf-8")
    print({m:[(r["D"],r["label_multiplicity"]) for r in rows] for m,rows in rec.items()},
          sha256(f.read_bytes()).hexdigest(),flush=True)


if __name__=="__main__":
    run()
