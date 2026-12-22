"""Independent low-valence tests and the restricted ambient-quartic option."""
from contextlib import redirect_stdout
from io import StringIO
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, permutations
from math import gcd,lcm,prod
from collections import Counter
import argparse
import json
import numpy as np

from B18_flags import WORK, publish
from B18_geometry import reduce_rows
from B18_characters import exact_det
from B15_low_stationary import metric_test,form_test,spin_test
import superspace_rank


def orbit_lengths(image):
    todo=set(range(len(image)))
    lens=[]
    while todo:
        i=min(todo)
        j=i;l=0
        while j in todo:
            todo.remove(j);l+=1;j=image[j]
        assert j==i
        lens.append(l)
    return lens


def quintic_molien():
    # The row-sum incidence map on the ten masses maps onto the five vertices.
    # It has full rank because the complete graph contains triangles.
    edges=list(combinations(range(5),2));edgenum={e:i for i,e in enumerate(edges)}
    assert len(reduce_rows([[int(i in e) for e in edges] for i in range(5)]))==5
    even=[0]*7;odd=[0]*7
    for sigma in permutations(range(5)):
        verts=orbit_lengths(sigma)
        image=[edgenum[tuple(sorted((sigma[i],sigma[j])))] for i,j in edges]
        eds=orbit_lengths(image)
        a=[1]+[0]*6
        for m in verts:
            for d in reversed(range(m,7)):
                a[d]-=a[d-m]
        for m in eds:
            for d in range(m,7):
                a[d]+=a[d-m]
        for i,c in enumerate(a):
            even[i]+=c
            odd[i]+=(-1)**(5-len(verts))*c
    assert all(z%120==0 for z in even+odd)
    even=[z//120 for z in even];odd=[z//120 for z in odd]
    assert (even[6],odd[4])==(5,0)
    return {'symmetric_mass_ring_through_6':even,'alternating_mass_ring_through_6':odd}


def quintic_return():
    def halfspin(d,k,anti=False):
        weights=range(-d,d+1,2)
        fn=combinations if anti else combinations_with_replacement
        return Counter(sum(v) for v in fn(weights,k))
    def mul(*args):
        acc=Counter({0:1})
        for w in args:
            new=Counter()
            for x,a in acc.items():
                for y,b in w.items():
                    new[x+y]+=a*b
            acc=new
        return acc[0]-acc[2]
    koszul=[mul(halfspin(5,2,True),halfspin(4,3)),
            mul(halfspin(5,1),halfspin(4,4),halfspin(1,1)),mul(halfspin(4,5),halfspin(2,1))]
    assert koszul==[3,2,0]
    # The primitive holomorphic four-volume is killed by this generator.
    # e_k is the sum of all masks with k of the four symplectic pairs filled.
    def gen(v):
        return [Q(k*(v[k-1] if k else 0)-(4-k)*(v[k+1] if k<4 else 0),2) for k in range(5)]
    e2=[0,0,1,0,0];g2=gen(gen(e2));g4=gen(gen(g2))
    coefficient=g2[0]+g4[0]
    assert coefficient==-9
    fixtures=[([0,1,2,3,4],1,1),([0,1,2,4,5],2,1),([0,1,3,5,8],3,-2),([-2,1,2,3,7],1,3)]
    out=[]
    for ts,u,v in fixtures:
        w=[Q(u+v*x,prod(x-y for y in ts if x!=y)) for x in ts]
        assert all(sum(a*x**k for a,x in zip(w,ts))==0 for k in range(3))
        pairs=list(combinations(range(5),2))
        raw=[w[i]*w[j]*(ts[i]-ts[j])**2 for i,j in pairs]
        den=lcm(*(q.denominator for q in raw));integers=[int(q*den) for q in raw]
        g=gcd(*integers);ms={ij:p//g for ij,p in zip(pairs,integers)}
        assert all(sum(t for ij,t in ms.items() if i in ij)==0 for i in range(5))
        P=lambda k:sum(x**k for x in ms.values())
        out.append([P(2)**3,P(3)**2,P(6),sum(sum(x*x for ij,x in ms.items() if i in ij)**3 for i in range(5))])
    determinant=exact_det(out)
    assert determinant==42464178525257352514816635430753796190410649099671961600
    return {'extreme_Koszul_singlets':koszul,'middle_angular_coefficient':str(coefficient),
            'three_span_fixtures':fixtures,'rank_four_restriction_minor':str(determinant),
            'ambient_upper':5+sum((-1)**i*q for i,q in enumerate(koszul))-4}


def ward_four():
    left=[(1,0),(0,1),(1,1),(1,2)]
    right=[(-4,-7),(-7,-12),(1,2),(3,5)]
    assert all(sum(l[i]*r[j] for l,r in zip(left,right))==0 for i in range(2) for j in range(2))
    wedge=lambda a,b:a[0]*b[1]-a[1]*b[0]
    assert all(wedge(left[i],left[j])*wedge(right[i],right[j]) for i,j in combinations(range(4),2))
    operators=[]
    for chirality,frame in enumerate((left,right)):
        for spin in range(2):
            mat=np.zeros((16,16),dtype=np.int64)
            for mask in range(16):
                for i,z in enumerate(frame):
                    if (mask>>i&1)==chirality:
                        mat[mask^(1<<i),mask]=(-1)**(mask% (1<<i)).bit_count()*z[spin]
            operators.append(mat)
    assert all(not (u@v+v@u).any() for i,u in enumerate(operators) for v in operators[i:])
    rank=len(reduce_rows(np.concatenate(operators).tolist()))
    assert rank==15
    return {'one_flavour_joint_kernel':16-rank,'eight_flavour_joint_kernel':(16-rank)**8,
            'generic_conserved_chiral_spinors':[left,right],
            'symmetric_quartic_mass_sextic_exponents':[[a,b] for a in range(4) for b in range(3) if 2*a+3*b==6]}


def low():
    G=np.eye(11,dtype=np.int64)[[5,6,7,8,9,0,1,2,3,4,10]]
    tests=[]
    for vector in ([2,-1,1,0,0,1,2,-1,1,0,1],
                   [-1,2,0,1,0,2,-1,1,0,0,1],
                   [1,0,2,1,0,1,1,1,-1,0,2]):
        p=np.array(vector,dtype=np.int64)
        q=int(p@G@p)
        assert q!=0
        tests.append([list(vector),q,metric_test(p,G),form_test(p,G),spin_test(p,G)])
    depth={}
    for d in (9,11):
        for n in (3,4):
            margins=[(d-4)*z-int(n-z==2) for z in range(1,n-1)]
            row=[d-(n-1)+1-n,min(margins),d*(n-1)-4*n]
            assert min(row)>=2
            depth[f'{d},{n}']=row
    buf=StringIO()
    with redirect_stdout(buf):
        superspace_rank.main()
    rank_data=json.loads(buf.getvalue())
    cert=json.loads((WORK/'B1-certificate.json').read_bytes())
    assert rank_data==cert['four_point_rank']
    a,b=rank_data['metric_rows']
    det=Q(a[0])*Q(b[1])-Q(a[1])*Q(b[0])
    assert str(det)==rank_data['determinant']=='-64608705/2'
    return {'off_axis_Euler_tests_by_p':[{'p':p,'q':q,'H':h,'C':c,'psi':s} for p,q,h,c,s in tests],
            'stationary_depth_dependent_partialzero_origin':depth,
            'quadratic_q_powers_at_least':[(20-7+1)//2,(19-4+1)//2],
            'worst_combined_q_denominator':4,'cubic_momentum_slots_at_most':[3*3+2,3+2+2+2],
            'quartic':ward_four(),'quintic':quintic_molien(),'quintic_return':quintic_return(),'B1_actual_quartic_determinant':str(det),
            'ambient_quartic_kernel_refinement_lower':3432993-2,
            'ambient_quartic_kernel_refinement_total':3432993-2+2749824}


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true')
    a=p.parse_args();result=low()
    publish('B18-low.json',result,a.verify)
    print(result['B1_actual_quartic_determinant'],result['quartic']['eight_flavour_joint_kernel'],result['quintic'])
