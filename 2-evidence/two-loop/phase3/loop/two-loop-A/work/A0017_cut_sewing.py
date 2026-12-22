"""Physical cut sewing criterion and rational rank-one control.

A balanced cyclic functional on a necklace of full matrix spaces is a scalar
multiple of ordinary trace of the product. We check basis witnesses for a
failed slide, and a nonzero one-state cycle in the actual 128-state gravitinic
superspace pentagon. This does not assume the unsplit CK extension is balanced.
"""
from fractions import Fraction as Q
from itertools import product
from math import prod
import json
from A0017_physical_cut import fixture, flux_vertex, physical_screen, eye
from A0016_geometry import rref


def scalar(x):
    return Q(int(x.numerator),int(x.denominator))


def selected_cycle(edges):
    n=edges[0].nrows()
    support=[[[j for j in range(n) if a[i,j]] for i in range(n)] for a in edges]
    for start in range(n):
        allowed={start}
        next_vertices=[]
        for step in range(len(edges)-1,-1,-1):
            walk={i:next((j for j in row if j in allowed),None)
                  for i,row in enumerate(support[step])}
            walk={i:j for i,j in walk.items() if j is not None}
            next_vertices.append(walk)
            allowed=set(walk)
        if start not in allowed:continue
        path=[start]
        for walk in reversed(next_vertices):path.append(walk[path[-1]])
        assert path[-1]==start
        weights=[scalar(edge[a,b]) for edge,a,b in zip(edges,path,path[1:])]
        total=Q(1)
        for w in weights:total*=w
        assert total
        return dict(path=path,weights=list(map(str,weights)),one_state_cycle=str(total))
    raise AssertionError('No supported cycle')


def physical():
    p,k=fixture.momenta(fixture.vector({2:3,7:5}))
    vertices=[flux_vertex(pi,pol) for pi,pol in zip(p,fixture.POLS)]
    q=fixture.vector({2:1,7:1})
    frames=[physical_screen(ki,q) for ki in k]
    edges=[frames[i][1]*vertices[i]*frames[(i+1)%5][0] for i in range(5)]
    out=selected_cycle(edges)
    total=eye(128)
    for a in edges:total=total*a
    assert sum(total[i,i] for i in range(128))==16307453952
    out['trace_of_whole_state_sewing']=16307453952
    out['edge_supports']=[sum(bool(a[i,j]) for i,j in product(range(128),repeat=2)) for a in edges]
    return out


def balancing():
    # All cyclic n-linear operations are initially allowed. The diagonal slide
    # kills every nonmatching adjacent index. The shift slide identifies cycles
    # differing in exactly one matched index. Check that the residual space of
    # cycle coefficients has dimension one on small test spaces.
    out=[]
    for d,n in ((2,3),(3,3),(2,5)):
        paths=list(product(range(d),repeat=n))
        ix={key:i for i,key in enumerate(paths)}
        equations=[]
        for word in paths:
            for k in range(n):
                w=list(word)
                w[k]=(w[k]+1)%d
                row=[0]*len(paths)
                row[ix[word]]=1
                row[ix[tuple(w)]]=-1
                equations.append(row)
        rank=len(rref(equations,len(paths))[1])
        assert rank==len(paths)-1
        out.append(dict(dimension=d,corners=n,matched_coefficients=len(paths),
                        slide_rank=rank,balanced_line=len(paths)-rank))
    # The individual traces are cyclic on a fixed frame but do not balance:
    # X=E01, U=E10, Y=E00, three further inputs E00. Then tr(XU)=1,
    # tr(UY)=0 and tr(X)=0.
    from A0017_independent_shifts import multiply
    tr=lambda a:sum(a[i][i] for i in range(len(a)))
    X=[[0,1],[0,0]]
    U=[[0,0],[1,0]]
    Y=[[1,0],[0,0]]
    nonbalanced=[prod(map(tr,word)) for word in
                 ([multiply(X,U),Y,Y,Y,Y],[X,multiply(U,Y),Y,Y,Y])]
    assert nonbalanced==[1,0]
    return dict(basis_checks=out,cyclic_product_of_traces_slide_sides=nonbalanced,
                five_line_dimension=128,balanced_line_dimension=1,
                testing_generators=['diagonal with distinct rational entries','cyclic shift'])


def screen_generators():
    # Rational (5,4) screen. The two generators and their iterated brackets
    # give a physically available alternative to artificial matrix-unit slides.
    from A0017_independent_shifts import multiply
    signs=[1,1,1,1,1,-1,-1,-1,-1]
    def gen(i,j):
        m=[[0]*9 for _ in range(9)]
        m[i][j]=1
        m[j][i]=-signs[i]*signs[j]
        return m
    def comm(a,b):
        return [[x-y for x,y in zip(r,s)] for r,s in zip(multiply(a,b),multiply(b,a))]
    def linear(rows,weights):
        return [[sum(w*m[i][j] for w,m in zip(weights,rows)) for j in range(9)] for i in range(9)]
    rot=[gen(2*i,2*i+1) for i in range(4)]
    spoke=[gen(2*i,8) for i in range(4)]
    weights=[1,2,3,5]
    d=linear(rot,weights)
    c=linear(spoke,[1]*4)
    eigen=[-w*w*signs[2*i]*signs[2*i+1] for i,w in enumerate(weights)]
    assert len(set(eigen))==4
    orbit=[c]
    for i in range(1,4):orbit.append(comm(d,comm(d,orbit[-1])))
    for i,row in enumerate(orbit):
        assert row==linear(spoke,[v**i for v in eigen])
    all_spokes=spoke+[comm(d,x) for x in spoke]
    basis=all_spokes+[comm(x,y) for i,x in enumerate(all_spokes) for y in all_spokes[i+1:]]
    assert len(rref([[m[i][j] for i in range(9) for j in range(i+1,9)] for m in basis],36)[1])==36
    # B4 highest weight (3/2,1/2,1/2,1/2) has dimension 128. The Weyl
    # product uses the short positive roots e_i and long roots e_i +/- e_j.
    rho=[Q(i,2) for i in (7,5,3,1)]
    l=[Q(i,2) for i in (3,1,1,1)]
    a=[x+y for x,y in zip(rho,l)]
    dim=prod(x/y for x,y in zip(a,rho))
    for i in range(4):
        for j in range(i+1,4):
            dim*=((a[i]**2-a[j]**2)/(rho[i]**2-rho[j]**2))
    assert dim==128
    return dict(weights=weights,ad_square_eigenvalues=eigen,generated_screen_Lie_dimension=36,
                irreducible_dimension=int(dim),associative_image_dimension=int(dim)**2)


def apex():
    # Top moment of the regularized defect epsilon/(X+epsilon) where
    # X=xi+r theta, Q X=0. Represented on a d-dimensional flat model under
    # normalized angular trace; the highest form is proportional to
    # eps*x^(d-1)/(x+eps)^(d+1) dx. The beta integral gives mass one.
    cases=[]
    for d in (7,16,23):
        for eps in (Q(1,5),Q(2),Q(3,2)):
            f=lambda x:(x/(x+eps))**d
            # f'=d eps x^(d-1)/(x+eps)^(d+1), f(infinity)=1.
            below=f(eps)
            assert below==Q(1,2**d)
            cases.append(dict(d=d,epsilon=str(eps),mass=1,mass_to_x_equals_epsilon=str(below)))
    return cases


if __name__=='__main__':
    print(json.dumps(dict(physical_rank_one=physical(),sewing=balancing(),
                          little_group_slides=screen_generators(),
                          ordinary_Koszul_apex_control=apex()),indent=2))
