"""Exhibit the split rank-four point on the closure of the same regular five-span shell over Q."""
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
import json
from B11_hook_exact import W,qt,frame,fmpz_mat,fmpq_mat,digest
from B11_contacts import O
def q(x):return Q(str(x))
def main():
    _,_,z=frame(89801,1009)
    A=fmpz_mat(z.tolist());D=int(A.det());dual=fmpq_mat(A).inv().transpose()
    L=[[Q(0)]*14 for _ in range(4)]
    for j in range(7):
        for r,i in enumerate((0,1)):L[r][2*j]=Q(int(A[i,j]))
        for r,i in enumerate((6,5),2):L[r][2*j+1]=q(dual[i,j])
    mats=[]
    for j in range(7):
        d={(a,b):L[a][2*j]*L[b][2*j+1]-L[b][2*j]*L[a][2*j+1] for a,b in combinations(range(4),2)}
        assert d[0,1]+d[2,3]==0
        # Coordinates (z,x,y,w,t), with primitive bivector 23=-01=-z.
        mats.append([d[k] for k in ((0,1),(0,2),(0,3),(1,2),(1,3))])
    def pf(v):
        z,x,y,w,t=v
        return -z*z-x*t+y*w
    def polar(v,u):
        return pf([a+b for a,b in zip(v,u)])-pf(v)-pf(u)
    assert all(pf(v)==0 and any(v) for v in mats) and not any(map(sum,zip(*mats)))
    assert qt(mats).rank()==4
    # Mass denominators are units at this point even for the inhomogeneous polar construction.
    thresholds={r:[pf([sum(mats[i][k] for i in u) for k in range(5)]) for u in combinations(range(7),r)] for r in (2,3)}
    assert all(all(v) for v in thresholds.values())
    jac=[]
    for h,p in enumerate(mats):
        z,x,y,w,t=p;row=[0]*35;row[5*h:5*h+5]=[-2*z,-t,w,y,-x];jac.append(row)
    for j in range(5):jac.append([int(k%5==j) for k in range(35)])
    J=qt(jac);red,r=J.rref();assert r==12
    piv=[next(j for j in range(35) if red[i,j]) for i in range(r)]
    minor=qt([[jac[i][j] for j in piv] for i in range(12)])
    b=None
    for i in range(6):
        row=[int(k==i)-int(k==6) for k in range(7)]
        if qt([[p[j] for j in range(1,5)]+[row[h]] for h,p in enumerate(mats)]).rank()==5:
            b=row;break
    assert b
    nvec=[[c,0,0,0,0] for c in b]
    assert all(polar(p,u)==0 for p,u in zip(mats,nvec)) and not any(map(sum,zip(*nvec)))
    # Solve a full second-order jet with one fixed unit Jacobian minor; the same
    # inverse solves all successive coefficients of the polynomial shell equations.
    rhs=qt([[-pf(u)] for u in nvec]+[[0]]*5)
    ww=minor.solve(rhs);second=[Q(0)]*35
    for j,c in zip(piv,ww.entries()):second[j]=q(c)
    assert all(polar(p,second[5*i:5*i+5])+pf(u)==0 for i,(p,u) in enumerate(zip(mats,nvec)))
    assert not any(sum(second[5*i+j] for i in range(7)) for j in range(5))
    idx,det5=next((ix,q(d)) for ix in combinations(range(7),5) if (d:=qt([[b[i],*mats[i][1:]] for i in ix]).det()))
    out=W/'B11-split-specialization.json'
    out.write_text(json.dumps(dict(seed=89801,determinant_z=str(D),kinematic_rank=4,shell_Jacobian_rank=12,
        independent_Jacobian_columns=piv,Jacobian_minor=str(q(minor.det())),five_independent_legs=idx,
        momentum_five_span_minor_linear_coefficient=str(det5),normal_first_coefficients=b,
        explicit_second_coefficients=[str(s) for s in second],nonzero_pair_masses=21,nonzero_triple_masses=35,
        exact_momenta=[[str(c) for c in p] for p in mats],inputs={p.name:digest(p) for p in [Path(__file__),W/'B11_contacts.py',W/'B11_hook_exact.py']}),indent=2)+'\n',encoding='utf-8')
    print(r,idx,det5,digest(out),flush=True)
if __name__=='__main__':main()

