"""Triple-cut supersum using five-point KLT trees, checked against the twelve scalar boxes."""
from fractions import Fraction as F
from itertools import combinations,permutations,product
from math import prod,factorial,comb
from pathlib import Path
from collections import Counter
import hashlib,json,random,sys
HERE=Path(__file__).resolve().parent
BOX=HERE.parents[1]/'loop'/'two-loop-A'/'work'/'A0005-cut-to-pole.json'
def det(x,y):return x[0]*y[1]-x[1]*y[0]
def mat(v):return tuple(x*y for x in v[0] for y in v[1])
def add(*vv):return tuple(map(sum,zip(*vv)))
def sq(v):return v[0]*v[3]-v[1]*v[2]
def neg(v):return (tuple(-t for t in v[0]),v[1])
def solve(target,L,M):
    a,b=L;c,d=M;D=det(L,M)
    return [(L,tuple(F(d*target[j]-c*target[j+2],D) for j in range(2))),
            (M,tuple(F(a*target[j+2]-b*target[j],D) for j in range(2)))]
def sample(seed):
    r=random.Random(seed)
    dirs=r.sample(range(-24,25),7)
    ss=[(1,i) for i in dirs]
    ext=[(v,tuple(r.sample(range(-12,13),2))) for v in ss[:2]]
    esum=add(*[mat(v) for v in ext])
    ext+=solve(tuple(-t for t in esum),*ss[2:4])
    a=(ss[4],tuple(r.sample(range(-12,13),2)))
    cc=[a]+solve(tuple(-x-y for x,y in zip(esum,mat(a))),*ss[5:7])
    assert not any(add(*[mat(v) for v in ext])) and not any(add(esum,*[mat(v) for v in cc]))
    return ext,cc

def klt(v,axis):
    def PT(seq):return prod(det(v[i][axis],v[j][axis]) for i,j in zip(seq,seq[1:]+seq[:1]))
    def s(i,j):return sq(add(mat(v[i]),mat(v[j])))
    if len(v)==4:return -F(s(0,1),PT((0,1,2,3))*PT((0,1,3,2)))
    def term(a,b,c,d,e):
        return F(s(a,b)*s(c,d),PT((a,b,c,d,e))*PT((b,a,d,c,e)))
    return term(0,1,2,3,4)+term(0,2,1,3,4)

def sign(a,b):return (-1)**sum(i>j for i in a for j in b)
def minor(v,labels,axis):
    out={}
    for i,j in combinations(range(len(v)),2):
        pair=(i,j)
        keep=pair if axis==0 else tuple(t for t in range(len(v)) if t not in pair)
        coef=det(v[i][axis],v[j][axis])
        if axis:coef*=sign(pair,keep)
        key=tuple(labels[t] for t in keep)
        out[key]=coef
    return out
def sew_flavor(L,R,axis):
    ll=minor(L,(0,1,4,5,6),axis);rr=minor(R,(2,3,4,5,6),1-axis)
    ans=Counter()
    for a,x in ll.items():
        for b,y in rr.items():
            if set(a)&set(b) or not {4,5,6} <= set(a+b):continue
            ans[tuple(i for i in sorted(a+b) if i<4)]+=x*y*sign(a,b)
    return ans
def boxes(ext,cut):
    G=json.loads(BOX.read_bytes());out=0;cnt=0
    channels=[sq(add(mat(ext[i]),mat(ext[j]))) for i,j in ((0,1),(1,2),(0,2))]
    E={i+1:mat(p) for i,p in enumerate(ext)}
    for rec in G['graphs']:
        for flip in range(2):
            arms=[arm[::-1] if flip else arm for arm in rec['paths']]
            for lens in product(*(range(len(arm)+1) for arm in arms)):
                if {i for arm,l in zip(arms,lens) for i in arm[:l]}!={1,2}:continue
                for cc in permutations(cut):
                    denom=1
                    for p,arm,n in zip(cc,arms,lens):
                        for k,seq in ((mat(p),arm[:n][::-1]),(mat(neg(p)),arm[n:])):
                            for i in seq:
                                k=add(k,E[i]);denom*=sq(k)
                    out+=F(channels[rec['channel']]**2,denom);cnt+=1
    return prod(channels)*klt(ext,0)*out,cnt

def run():
    samples=[]
    for seed in range(110,155):
        try:
            ext,cc=sample(seed);left=ext[:2]+cc;right=ext[2:]+list(map(neg,cc))
            components=minor(ext,(0,1,2,3),0)
            trees=0;scales=[]
            for a in range(2):
                v=sew_flavor(left,right,a)
                scale=v[0,1]/components[0,1]
                assert all(v[k]==x*scale for k,x in components.items())
                trees+=klt(left,a)*klt(right,1-a)*scale**8
                scales.append(str(scale))
            ref,count=boxes(ext,cc)
            if not ref:continue
        except ZeroDivisionError:continue
        assert trees==-ref,(seed,trees,ref)  # Four-tree KLT uses -s and the five-tree squares use +ss.
        samples.append(dict(seed=seed,scales=scales,box_sign=int(trees/ref),labelled_boxes=count,cut_over_delta16=str(trees)))
        if len(samples)==12:break
    assert len(samples)==12 and len({q['box_sign'] for q in samples})==1
    n=9
    counts={str(a):comb(n,a)*factorial(a)*factorial(n-a) for a in range(2,n-1)}
    receipt=dict(rational_fixtures=samples,neutral_four_leg_components_per_fixture=6**8,
                 generic_9wave_unordered_partitions=(2**n-2-2*n)//2,
                 CHY_pairs_across_regular_partitions=sum(counts.values())//2,
                 inputs={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),BOX)})
    print(json.dumps(receipt,indent=2))
    if '--save' in sys.argv:(HERE/'three-cut-susy.json').write_text(json.dumps(receipt,indent=2)+'\n',encoding='ascii')
if __name__=='__main__':run()
