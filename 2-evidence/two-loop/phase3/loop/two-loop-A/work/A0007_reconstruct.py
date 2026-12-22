"""Recover the complete degree-eight scalar polynomial of the A6 numerator
on one ordered graph and one mixed Gram. Test at an extra four-leg direction.
All node solves use polynomial exact arithmetic and physical conserving jets.
"""
from A0007_polarized import *
from A0007_interval_master import period,screen3
from flint import fmpq_mat,fmpq
from collections import Counter

def fq(x):return fmpq(x.numerator,x.denominator)
def main():
    controls()
    base=Path(__file__).parent
    start=time.perf_counter_ns();cpu=time.process_time_ns()
    spec=next(z for z in json.loads((base/'A0007-hermite.json').read_bytes()) if z['degree']==8)
    cols=homogeneous(4,8);M=[];rhs=[];timing=[[],[],[]];W,_=screen3()
    for ss,jj in spec['selected']:
        controls();s=tuple(ss);j=tuple(jj);n=8-len(j)
        a=time.process_time_ns();X,V,dx,dv=polynomial(ROUTE,s,j,(0,2))
        T,stage=solve(X,V,ROUTE,active=s,n=n)
        value=period(T,(1,dx**n*dv),W)*Q(fac(8),fac(n))
        M.append(entries(residual(circ(s)),j,cols));rhs.append([fq(value)])
        timing[len(j)].append((time.process_time_ns()-a)/1e9)
    t=time.process_time_ns()
    B=fmpq_mat(M);Y=fmpq_mat(rhs);c=B.solve(Y);assert B*c==Y
    solve_ns=time.process_time_ns()-t
    checks=[]
    for h in [circ((0,1,4)),tuple(a+2*b for a,b in zip(circ((0,1,2)),circ((0,1,4))))]:
        controls();X,dx=fs(ROUTE,mass(h));V,dv=fs(ROUTE,gram(0,2))
        T,_=solve(X,V,ROUTE,active=tuple(i for i,z in enumerate(h) if z),n=8)
        direct=period(T,(dx,dv),W)
        row=fmpq_mat([entries(residual(h),(),cols)]);recovered=(row*c)[0,0]
        assert recovered==fq(direct)
        checks.append(dict(scalar_slopes=h,read=str(direct),is_input=residual(h)==residual(circ((0,1,4)))))
    old=Q(json.loads((base/'A0006-primitive-cost.json').read_bytes())['period'])
    coord=residual(circ((0,1,4)))[2];assert Q(checks[0]['read'])==old*coord**8
    print(json.dumps(dict(shape=[165,165],checksum_rows=165,columns=cols,
        coefficients=[str(z) for z in c.entries()],nonzero_coefficients=sum(bool(z) for z in c.entries()),
        batch_costs_seconds=timing,solve_cpu_ns=solve_ns,checks=checks,old_axis=str(old),
        cpu_ns=time.process_time_ns()-cpu,wall_ns=time.perf_counter_ns()-start,peak_RSS_bytes=memory()),indent=2))
if __name__=='__main__':main()
