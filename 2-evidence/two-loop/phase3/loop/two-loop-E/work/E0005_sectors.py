"""All seven labeled planar multisets. Uses one contraction in each triple
path and a direct complementary exterior coefficient on the shared edge.
"""
import argparse
from collections import defaultdict,Counter
from functools import lru_cache
from itertools import combinations,product
from math import comb
import json
from E0004_faces import candidates
from E0005_jets import JetFrame,np
from E0005_planar import expand_shared,middle
from E0005_symbols import AX,RCOUNT,SIG,linearpoly,rgraft,skewpoly,wedge

NAMES=("b0","b1DD","b1Np","b2ND")
ROWS={i:(tuple(c["b"].get(n,0) for n in NAMES),c["R"].get("R0",0))
      for i,c in enumerate(candidates(),1) if i not in (4,9,10)}
# The pair's two b types and its hard momentum degree.
PAIRS={"DD":(1,1,1),"VD":(0,1,2),"ND":(2,1,1),"NV":(2,0,2),"XD":(3,1,0),"XV":(3,0,1)}


def clean(data):
    return {i:v for i,v in data.items() if v}


def sum_polys(parts):
    out=defaultdict(int)
    for factor,p in parts:
        for m,v in p.items():
            out[m]+=factor*v
    return clean(out)


class Planar:
    def __init__(self,f):
        self.f=f

    @lru_cache(None)
    def pair(self,kind,k):
        f=self.f; out=defaultdict(int)
        if kind=="DD":
            return f.cliff_DD_DD(k)
        if kind=="VD":
            for s in range(15):
                rgraft(out,1<<s,linearpoly(2*f.JA[s]@f.cg[k]@f.v0[k]))
        elif kind=="NV":
            for s in range(15):
                rgraft(out,1<<s,linearpoly(f.J@f.dV[k]@f.N1[s,k]))
        elif kind=="ND":
            for s,t in combinations(range(15),2):
                m=f.dAn[t]@f.N1[s,k]-f.dAn[s]@f.N1[t,k]
                rgraft(out,(1<<s)|(1<<t),skewpoly(m))
        elif kind=="XV":
            for (s,t),b in f.B2.items():
                m=b@f.dV[k].T@f.J.T
                # Sum over the uncontracted D from b2 and that from b0.
                rgraft(out,(1<<s)|(1<<t),skewpoly(m-m.T))
            # 'skewpoly' maps a skew matrix to twice its strict triangle.
            # Here m is not initially skew, so use the undoubled difference.
            assert all(v%2==0 for v in out.values())
            out={m:v//2 for m,v in out.items()}
        elif kind=="XD":
            for (s,t),b in f.B2.items():
                for u in range(15):
                    if u in (s,t): continue
                    # D from b2 passes the one odd r of the b1 target.
                    sg=-((-1)**int(s>u))*((-1)**int(t>u))
                    mask=(1<<s)|(1<<t)|(1<<u)
                    for i in np.flatnonzero(b.any(axis=1)):
                        i=int(i)
                        two=skewpoly(f.dAn[u]@b[i])
                        rgraft(out,mask,wedge({1<<(RCOUNT+i):1},two),sg)
        else:
            raise ValueError(kind)
        return clean(out)

    @lru_cache(None)
    def base(self,single,k):
        return self.f.b1 if single==1 else linearpoly(self.f.J@self.f.v0[k])

    @lru_cache(None)
    def shared(self,single,k):
        return expand_shared(self.base(single,k))

    @lru_cache(None)
    def vertices(self,u,r0,k):
        f=self.f;v=4-u
        if r0==0:
            return f.rprod(u,v)
        terms=[]
        if u: terms.append((u*int(f.mb[3,k]),f.rprod(u-1,v)))
        if v: terms.append((v*int(f.mb[4,k]),f.rprod(u,v-1)))
        return sum_polys(terms)

    @lru_cache(None)
    def local(self,single,kind,k,u,r0):
        return wedge(self.pair(kind,k),wedge(self.base(single,k),self.vertices(u,r0,k)))

    def for_axis(self,k,left_ones=2,right_ones=0):
        # Give each multiset and each covariance its own accumulator.
        totals={i:[0,0,0] for i in ROWS}
        for ls,rs,cs in product((0,1),repeat=3):
            for left,(li,lj,lp) in PAIRS.items():
                for right,(ri,rj,rp) in PAIRS.items():
                    labels=Counter((ls,rs,cs,li,lj,ri,rj))
                    bcounts=tuple(labels[i] for i in range(4))
                    for row,(wanted,r0) in ROWS.items():
                        if bcounts!=wanted: continue
                        for lr in range(r0+1):
                            rr=r0-lr
                            order=lp+int(ls==0)+lr
                            other=rp+int(rs==0)+rr
                            assert order+other+int(cs==0)==2
                            val=0
                            for j in range(3):
                                a=self.local(ls,left,k,left_ones+2-j,lr)
                                b=self.local(rs,right,k,right_ones+j,rr)
                                val+=(-1)**j*comb(2,j)*middle(a,b,self.shared(cs,k))
                            # Source ordering is lambda-independent and common.
                            # A shared b0 momentum is (a+b)e_k. Coordinate
                            # indices 0,1,2 on output denote a^2,ab,b^2.
                            if cs==0:
                                totals[row][2-(order+1)]+=val
                                totals[row][2-order]+=val
                            else:
                                totals[row][2-order]+=val
        return {r:[SIG[k]*v for v in row] for r,row in totals.items()}


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--axis",type=int)
    args=ap.parse_args()
    f=JetFrame();p=Planar(f)
    axes=list(AX) if args.axis is None else [args.axis]
    complete={}
    for k in axes:
        complete[k]=p.for_axis(k)
        p.local.cache_clear()
    summed={r:[sum(v[r][c] for v in complete.values()) for c in range(3)] for r in ROWS}
    print(json.dumps(dict(loop_covariance_order=["11","12","22"],axes=axes,
                     planar_by_axis=complete,planar_angular=summed,
                     single_symbol_units=dict(A=f.Aunit,V=f.Vunit,R=f.Runit,N=f.Nunit,
                                              X=f.Bunit,lambda_derivative=f.dscale)),
                     indent=2))


if __name__=="__main__":
    main()
