"""Read the canonical (1,6) torsion primitive of X_(0,8) on a given flux.

A requested coefficient determines one Cartan weight, so the solve need not
construct columns from other weights. Rhat_ab = 6 R_(0,2); the program can
include 1/6 or use the stripped algebraic normalization.
"""
from torsion_section import *
from itertools import permutations
import argparse,json
def sg(seq):return (-1)**sum(x>y for j,x in enumerate(seq) for y in seq[j+1:])
def flip(a):return a^1 if a<10 else 10
def lower(a):return 2 if a<10 else 1
def up(a):return Q(1,lower(a))
def idxsort(A):return tuple(sorted(A)),sg(A)
def blocks(flux,curvature_scale):
    # Lower two-form indices ab, then raise the first for the tangent trace.
    terms={}
    for a,b in combinations(range(11),2):
        r=Counter()
        for F,f in flux.items():
            if a in F and b in F:
                cd=tuple(j for j in F if j not in (a,b));m=2*f*sg((a,b)+cd)
                for mon,v in quad(cd).items():r[mon]+=m*v
            # F^{cdef} Gamma_abcdef is summed in the frame dual to F.
            # The four raising and four lowering factors there cancel, as
            # do the 4! and the displayed 1/24. Keep the order of F.
            g=(flip(a),flip(b))+F
            if len(set(g))==6:
                t,sgn=idxsort(g);m=f*lower(a)*lower(b)*sgn
                for mon,v in quad(t).items():r[mon]+=m*v
        for mon,v in r.items():
            if v:
                terms.setdefault(mon,Counter())[flip(a),b]+=v*up(a)*curvature_scale
                terms.setdefault(mon,Counter())[flip(b),a]-=v*up(b)*curvature_scale
    return {u:{i:z for i,z in row.items() if z} for u,row in terms.items()}
def mm(a,b):
    z=Counter()
    for (i,j),x in a.items():
        for (k,t),y in b.items():
            if j==k:z[i,t]+=x*y
    return {i:v for i,v in z.items() if v}
def trace2(a,b):return sum((v*b.get((j,i),0) for (i,j),v in a.items()),Q(0))
def coeff_reader(R):
    @cache
    def pair(i,j):return mm(R[i],R[j])
    @cache
    def trace(i,j):return trace2(R[i],R[j])
    @cache
    def divs(S):
        return tuple((p,tuple(keep)) for p in sorted(set(combinations(S,2))) if p in R
                     for keep in [sorted((Counter(S)-Counter(p)).elements())])
    @cache
    def coeff(S):
        ans=Q()
        for a,t in divs(S):
            for b,u in divs(t):
                for c,d in divs(u):
                    if d in R:
                        ans+=trace2(pair(a,b),pair(c,d))-trace(a,b)*trace(c,d)/4
        return ans
    return coeff
def run(flux,A,S,scale=Q(1,6)):
    if len(A)!=1 or len(S)!=6:raise ValueError('choose one coframe index and six spinor indices')
    R=blocks(flux,scale);X=coeff_reader(R)
    sol,receipt=solve(0,8,weight(A,S),lambda _,t:X(t))
    return str(sol.get((tuple(A),tuple(sorted(S))),0)),receipt
def main():
    args=argparse.ArgumentParser(description=__doc__);args.add_argument('input')
    f=json.load(open(args.parse_args().input,encoding='utf-8'))
    F={tuple(ix):Q(z) for ix,z in f['lower_flux']}
    if any(len(ix)!=4 or tuple(sorted(set(ix)))!=ix or min(ix)<0 or max(ix)>10 for ix in F):raise ValueError('expect strictly ordered indices')
    result,rec=run(F,[f['coframe']],f['spin'],Q(f.get('curvature_scale','1/6')))
    print(json.dumps(dict(coefficient=result,block=rec)))
if __name__=='__main__':main()
