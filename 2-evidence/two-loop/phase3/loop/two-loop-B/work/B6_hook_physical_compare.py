"""Compare the formal regular hard-only hook subspace with the returned physical minimal matrix."""
from B6_one_origin_corners import W,json,prod,reduce,gcd,np
from B6_3111_result import mat,P
from flint import fmpq_mat,fmpq
def invariant(A,B,D):
    def cp(x):return (-x[1],x[0],x[1]-x[0])
    a,b,d=map(cp,(A,B,D))
    def c(*v):return sum(prod(q) for q in zip(*v))
    return [c(a,d)*c(b,b)*c(d,d),c(a,b)*c(b,d)*c(d,d),c(a,d)*c(b,d)**2,c(a,b,b)*c(d,d,d)]
def main():
    old=json.loads((W/'B6-one-origin-hardonly.json').read_bytes())
    corners=json.loads((W/'B6-one-origin-corners-all-0.json').read_bytes())['rows']
    s=fmpq_mat([[fmpq(x)*abs(reduce(gcd,raw)) for x in row] for row,raw in zip(old['corner_matrix'],corners.values())])
    flags=[((1,0),(1,0),(0,1)),((1,0),(0,1),(1,1)),((0,1),(1,1),(1,-1)),((2,1),(1,-1),(1,2))]
    V=fmpq_mat([invariant(*f) for f in flags]);assert V.det()
    co=V.solve(fmpq_mat([s.tolist()[i] for i in (1,2,3,4)]))
    assert not any(fmpq_mat([[1,1,1,0]])*co)
    A=fmpq_mat([co.tolist()[i] for i in (0,1,3)]);z=fmpq_mat([s.tolist()[5]])*A.inv()
    data=json.loads((W/'B6-all-minimal-modp.json').read_bytes());m=data['matrix'];rr=mat([m[i] for i in (3,4,6)])
    coefficients=[int(v.p)*pow(int(v.q)%P,-1,P)%P for v in z.tolist()[0]]
    y=(mat([coefficients])*rr).tolist()[0];x=m[7];mixed=mat([y,x]).rank()
    sg=next((int(v)*pow(int(w),-1,P)%P for v,w in zip(x,y) if w),None)
    out=dict(formal_3111_from_a_b_d=[str(v) for v in z.tolist()[0]],formal_on_physical=[int(t) for t in y],
             actual_3111=x,comparison_rank=mixed,scale=sg if mixed==1 else None,basis=['a','b','d'])
    (W/'B6-hook-physical-compare.json').write_text(json.dumps(out,indent=1)+'\n');print(out)
if __name__=='__main__':main()

