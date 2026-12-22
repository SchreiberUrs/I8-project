"""Find exact upper factorizations using only a small finite alphabet of physical singleton waves."""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations,product
from math import prod
from time import process_time
import argparse,json,sys
from upper_polarization_factors import read,COST,check_stop,val,cube,E,canonical

def split(A,V):
    # state[s] fixes a covector perpendicular to V[state[s]] on that slot,
    # or -1 leaves it free. The projective state is independent of the second basis vector.
    @cache
    def evaluate(state):
        free=[j for j,k in enumerate(state) if k<0]
        z={}
        for a,c in A.items():
            t=c
            for j,k in enumerate(state):
                if k>=0:t*=V[k][1] if a[j]==0 else -V[k][0]
            tail=tuple(a[j] for j in free);z[tail]=z.get(tail,0)+t
        return z
    @cache
    def visit(state):
        coeff=evaluate(state);free=[j for j,k in enumerate(state) if k<0]
        if not any(coeff.values()):return (0,0),None
        if not free:return (1,0),None
        best=None
        for j in free:
            def sub(k):
                u=list(state);u[j]=k;return tuple(u)
            for i,k in combinations(range(len(V)),2):
                p,q=V[i],V[k];d=p[0]*q[1]-p[1]*q[0]
                if not d:continue
                (x,m),_=visit(sub(k));(y,n),_=visit(sub(i))
                candidate=((x+y,m+n+x*int(all(p))+y*int(all(q))),(j,i,k,d))
                if best is None or candidate<best:best=candidate
        return best
    def recover(state,waves,mult):
        obj,choice=visit(state)
        if not obj[0]:return []
        if choice is None:return [(mult*evaluate(state)[()],tuple(waves))]
        j,i,k,d=choice;out=[]
        for outwave,cov,sg in [(i,k,1),(k,i,-1)]:
            s=list(state);s[j]=cov;v=list(waves);v[j]=V[outwave]
            out.extend(recover(tuple(s),v,mult*Q(sg,d)))
        return out
    s=(-1,)*4;terms=canonical(recover(s,[None]*4,Q(1)))
    assert all(val(terms,a)==A.get(a,0) for a in cube)
    assert len(terms)<=visit(s)[0][0]
    return terms,visit.cache_info().currsize
def main():
    sys.set_int_max_str_digits(0);ap=argparse.ArgumentParser();ap.add_argument('cap',type=int,choices=(1,2,3));z=ap.parse_args()
    V=list(E)+[(1,1),(1,-1)]
    if z.cap>=2:V.extend([(1,2),(1,-2),(2,1),(2,-1)])
    if z.cap==3:V.extend([(1,3),(1,-3),(3,1),(3,-1),(2,3),(2,-3),(3,2),(3,-2)])
    tic=process_time();rule=read(COST/'multi-upper-dual-7-24-uniform.json')['variants'][0]
    groups={}
    for r in rule['support']:groups.setdefault((r['origin'],r['ic'],*r['counts'][:2]),{})[tuple(r['counts'][2:])]=int(r['numerator'])
    original=read(COST/'upper-polarization-factors.json')['rows'];rows=[];sizes=Counter();cache_count=0
    for row in original:
        check_stop();key=(*row['center'],*row['repeated']);A=groups[key];trial,states=split(A,V)
        # The pure sparse original is always an available non-tree competitor.
        terms=trial if len(trial)<len(A) or (len(trial)==len(A) and all(not all(p) for sc,v in trial for p in v)) else [(Q(s),tuple(E[i] for i in a)) for a,s in A.items()]
        assert all(val(terms,a)==A.get(a,0) for a in cube)
        sizes['original']+=len(A);sizes['products']+=len(terms);sizes['nodes']+=len(terms)*row['elementary_nodes'];cache_count+=states
        rows.append(dict(center=row['center'],repeated=row['repeated'],original=len(A),terms=[[str(s),v] for s,v in terms]))
    out=dict(cap=z.cap,alphabet=V,counts=sizes,rows=rows,projective_states=cache_count,cpu_s=process_time()-tic)
    check_stop();(COST/f'small-wave-upper-{z.cap}.json').write_text(json.dumps(out,separators=(',',':'))+'\n','ascii')
    print('cap',z.cap,'counts',sizes,'states',cache_count,'CPU',round(process_time()-tic,2),flush=True)
if __name__=='__main__':main()
