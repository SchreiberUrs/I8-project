"""Cost of a full two-mean Wick numerator on the Hermite stencil for the
fixed benchmark screens. External wave jets, if needed, enter by product rule.
"""
from A0007_means import *
from A0007_polarized import polynomial
def main():
    out=[]
    for S,rs in [((0,1,4),(0,2)),((2,4,6),(1,1))]:
        ctx,edge,ints,chains,d=chart(ROUTE,S)
        num,counts,active=numerator(edge);N=sum(num,edge[0].context().constant(0))
        for J in [(),(0,),(0,1)]:
            controls();a=time.process_time_ns();b=time.perf_counter_ns()
            X,V,dx,dv=polynomial(ROUTE,S,J,rs);n=8-len(J)
            xp=split(X,edge,ctx,d);vp=split_ordered(V.compose(*edge)*N,ctx)
            T,stage=evaluate_parts(xp,vp,ctx,ints,chains,ROUTE,d,n,37,b)
            prefix=-Q(840*9,64*fac(9)*dx**n*dv)*Q(fac(8),fac(n))
            val=prefix*sum(z*radial(47,i+4,j+3,37-i-j+3) for (i,j),z in T.items());assert val
            out.append(dict(S=S,gram=rs,J=J,value=str(val),beta=len(vp),terms=stage['open_polynomial_terms'],
               cpu_ns=time.process_time_ns()-a,wall_ns=time.perf_counter_ns()-b,peak_RSS_bytes=memory()))
    print(json.dumps(out,indent=2))
if __name__=='__main__':main()
