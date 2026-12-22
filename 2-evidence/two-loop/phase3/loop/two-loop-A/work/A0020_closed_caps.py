"""Combine the verified Schubert return, paired orientations and lower comparison."""
from time import perf_counter
import json
from A0020_gale_price_rank import load
from A0020_defect_terms import side
from A0020_gale_terms import safe
def totals(rows,angular):
    base=load('A0020-parity');label=load('A0020-label-parity')
    it={(tuple(mu),tuple(nu)):v for mu,nu,c,d,v,s in base['trace_bounds']}
    lab={(n,tuple(mu)):(L,abs(z)) for n,mu,L,z,I,t,old,new in label['rows']}
    by={n:[0]*13 for n in range(4,10)};resolved=0;actual=0
    for n,j,m,mu,nu,old,L,alternate,cc,tt,I in rows:
        mu,nu=tuple(mu),tuple(nu);fixed=2*m==12-j and mu==tuple(8-v for v in reversed(mu))
        if n==9 and not safe(n,nu):
            for mirror in (False,True):
                assert side(n,j,m,mu,nu,mirror)==()
            resolved+=1;actual+=L!=alternate;L=alternate
        count=L*I
        if fixed and not angular:
            t=it[mu,nu];count=L*((I+t)//2)
            if not j:
                l,z=lab[n,mu];assert L==l
                count=min(count,(L*I+z*t)//2)
        by[n][j]+=count
    return dict(by_grade={n:sum(v) for n,v in by.items()},by_jet=by,returned_sectors=resolved,strict_improvements=actual)
def main():
    st=perf_counter();n=totals(load('A0020-gale-rank')['rows'],False);a=totals(load('A0020-angular-gale-rank')['rows'],True)
    cap=dict(n['by_grade']);cap[5]=min(cap[5],7)
    sum9=1+sum(cap.values());sum8=sum(a['by_grade'].values())
    print(json.dumps(dict(closed_nine=n,compatible_angular_eight=a,absolute_closed_caps=cap,lower=min(sum9,sum8),nine_lower=sum9,eight_lower=sum8,
        original_normalized_reference=1,seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()
