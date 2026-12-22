"""Exact lowest-Bianchi obstruction to separate tr R^4 and (tr R^2)^2 sources.
Standard library only. Curvature is in the release's stripped bar-R units.
"""
from pathlib import Path
from itertools import combinations
import json
ROOT=Path(__file__).resolve().parents[1]
ETA=tuple([1,-1]*5+[1]); SPINOR={0:1,7:1}
FLUX=(0,1,6,8)
def sign(seq):return (-1)**sum(a>b for i,a in enumerate(seq) for b in seq[i+1:])
def blade(seq,mask):
    z=1
    for a in reversed(seq):
        if a==10:z*=(-1)**mask.bit_count();continue
        k=a//2;z*=(-1)**(mask&((1<<k)-1)).bit_count()
        if a%2 and mask>>k&1:z=-z
        mask^=1<<k
    return mask,z

def bilinear(seq):
    if len(set(seq))!=len(seq):return 0
    ans=0
    for mask,value in SPINOR.items():
        target,z=blade(seq,mask);target,c=blade((1,3,5,7,9),target)
        ans+=value*z*c*SPINOR.get(target,0)
    return ans

def mul(a,b):return [[sum(a[i][k]*b[k][j] for k in range(len(a))) for j in range(len(a))] for i in range(len(a))]
def tr(a):return sum(a[i][i] for i in range(len(a)))
def main():
    for a in range(11):
        for m in range(32):
            n,z=blade((a,),m);q,w=blade((a,),n);assert q==m and z*w==ETA[a]
        for b in range(a):
            for m in range(32):
                n,z=blade((a,b),m);q,w=blade((b,a),m);assert n==q and z==-w
    pure=[bilinear((a,)) for a in range(11)];assert pure==[0]*11
    R=[[0]*11 for _ in range(11)]
    for a,b in combinations(range(11),2):
        value=0
        if a in FLUX and b in FLUX:
            rem=tuple(x for x in FLUX if x not in (a,b))
            value=2*sign((a,b)+rem)*ETA[rem[0]]*ETA[rem[1]]*bilinear(rem)
        elif a not in FLUX and b not in FLUX:
            factor=1
            for i in FLUX:factor*=ETA[i]
            value=factor*bilinear((a,b)+FLUX)
        R[a][b]=ETA[a]*value;R[b][a]=-ETA[b]*value
    assert all(ETA[a]*R[a][b]==-ETA[b]*R[b][a] for a in range(11) for b in range(11))
    R2=mul(R,R);tr2=tr(R2);tr4=tr(mul(R2,R2))
    assert (tr2,tr4,tr2**2)==(48,576,2304)
    report={'status':'PASS','metric_diagonal':list(ETA),'spinor_mask_coefficients':SPINOR,
            'flux_nonzero_independent_component':{'indices':list(FLUX),'value':1},
            'vector_bilinears':pure,
            'bar_R_nonzero_entries':[[a,b,R[a][b]] for a in range(11) for b in range(11) if R[a][b]],
            'trace_bar_R_squared':tr2,'trace_bar_R_fourth':tr4,'square_trace_bar_R_squared':tr2**2,
            'four_times_trace4_minus_square_trace2':4*tr4-tr2**2,
            'necessary_source_relation':'a+4*b=0 for a tr R^4+b (tr R^2)^2',
            'normalization':'R_(0,2)=(i/8)*bar_R_(0,2) in the cited release convention; all degree-four traces share the same nonzero factor.',
            'scope':'A necessary lowest-slot condition for natural D2 laws. Uses the separately established h_(0,7) elimination; not a construction of the standard law.'}
    (ROOT/'certificates/source-obstruction.json').write_text(json.dumps(report,indent=2)+'\n')
    print('PASS: pure spinor; trace2=48, trace4=576, trace2^2=2304; source a+4b=0')
if __name__=='__main__':main()
