"""Rank strata, transverse symbols and graded-image checks for the B18 audit."""
from fractions import Fraction as Q
import argparse
from B18_flags import cases, publish


def reduce_rows(rows):
    pivots={}
    for row in rows:
        v=list(map(Q,row))
        for j,b in sorted(pivots.items()):
            c=v[j]
            if c:
                v=[x-c*y for x,y in zip(v,b)]
        j=next((j for j,x in enumerate(v) if x),None)
        if j is not None:
            pivots[j]=[x/v[j] for x in v]
    return pivots


def rank_drop(n,nu):
    h=nu[0]
    theta=[h-v for v in reversed(nu+(0,)*(n-5-len(nu)))]
    smallest=10**6
    special=set()
    frame=4*n-4
    for rank in range(4):
        length=sum(min(4-rank,v) for v in theta)
        possibilities=[]
        if not rank:
            possibilities=[(0,n,'zero',2*n)]
        else:
            for nullspace in (False,True):
                if rank==1 and not nullspace or rank==3 and nullspace:
                    continue
                spans=rank*(4-rank)-((rank*(rank+1))//2 if nullspace else 0)
                null_columns=rank-int(not nullspace)
                for z in range(n-rank):
                    if nullspace and rank==2 and z==0:
                        continue
                    # Cone coordinates, one spinor scale per nonzero leg, two
                    # free spinor parameters per zero and rank conservation equations.
                    dim=spans+(null_columns+1)*(n-z)+2*z-rank
                    possibilities.append((rank,z,'isotropic' if nullspace else 'ordinary',dim))
        for s,z,kind,dim in possibilities:
            depth=frame-dim-length
            smallest=min(smallest,depth)
            if depth<=1:
                special.add((s,z,kind,depth))
    return smallest,special


def chart_derivatives():
    # On e0 in L use coordinates on E* obtained by dropping leg zero.
    # The other generator of L has eight unit entries. These two covectors
    # annihilate it. The residual target divides out their coordinate products.
    rows=[[1]*7+[-7],list(range(7))+[-21]]
    assert all(sum(r)==0 for r in rows)
    zero=[0]*8
    pivots=[r+zero for r in rows]+[zero+r for r in rows]
    ds=[[(rows[t][i] if i==j else 0) for t in range(2) for i in range(8)] for j in range(8)]
    first=len(reduce_rows(pivots+ds))-len(reduce_rows(pivots))
    assert first==7
    # At the secondary locus ell=e_j, no unit pivots remain. Drop coordinate
    # j, which is determined by the sum of the eight coordinates.
    cov=[[1]*7,list(range(7))]
    ds=[[(cov[t][i] if i==j else 0) for t in range(2) for i in range(7)] for j in range(7)]
    second=len(reduce_rows(ds))
    assert second==7
    return [first,second]


def run():
    tested=set()
    margins={}
    for n,j,A,mu,nu in cases():
        if not j or (n,nu) in tested:
            continue
        tested.add((n,nu))
        margin,bad=rank_drop(n,nu)
        assert margin>=1
        gap=nu[0]-(nu[1] if len(nu)>1 else 0)
        if bad:
            assert n==9 and gap>=2 and bad=={(2,1,'isotropic',1)}
        margins[n]=min(margins.get(n,1000),margin)
    secondary={}
    for k in range(1,9):
        base=8-k
        # restriction ell^perp -> coordinates on its support has rank k-1.
        # codim of rank <=r on a two-plane = (2-r)(k-1-r).
        for r in range(min(1,k-1)+1):
            codim=base+(2-r)*(k-1-r)
            stage=3*(2-r)
            assert codim-stage>=2 or (r,k,codim-stage)==(0,1,1)
            secondary[f'{k},{r}']=codim-stage
    # A map preserving the decreasing arity filtration can send every vector in
    # degree four to higher degree. The leading projected rank does not bound it.
    # Columns are source vectors. The first column sends e4 to e6.
    lower=[[0,0,0],[0,0,0],[1,0,0]]
    assert len(reduce_rows(lower))==1 and all(x==0 for x in lower[0])
    return {'number_of_distinct_normal_diagrams':len(tested),'minimum_depth_by_n':margins,
            'first_and_second_exact_normal_derivative_ranks':chart_derivatives(),
            'secondary_depth_lower_bounds_by_support_and_rank':secondary,
            'filtered_example_rows_by_target_arity':lower}


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--verify',action='store_true')
    a=p.parse_args()
    r=run()
    publish('B18-geometry.json',r,a.verify)
    print(r['minimum_depth_by_n'],r['first_and_second_exact_normal_derivative_ranks'])
