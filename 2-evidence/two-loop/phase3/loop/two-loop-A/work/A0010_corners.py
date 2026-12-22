"""Compare the two soft-corner jets on all ten formal alternating
five-hard symmetric-cubic sections. Polynomial algebra over Z, followed
by a rational row-space test on necessary single-soft orders."""
from pathlib import Path
import sys,random,json
from itertools import combinations,permutations
from A0006_benchmark import controls
from math import prod
W=Path(__file__).resolve().parent
sys.path.append(str(W.parents[1]/'two-loop-B/work'))
from contextlib import redirect_stdout
from io import StringIO
with redirect_stdout(StringIO()):
    from B5_five_hard_sections import words
    from B5_soft_hard_section_replay import mult
from flint import fmpq_mat,fmpz_mpoly_ctx
O=(0,0,0);unit={O:1}
def add(*p):
    z={}
    for q in p:
        for k,v in q.items():z[k]=z.get(k,0)+v
    return {k:v for k,v in z.items() if v}
def scale(x,a):return {k:v*a for k,v in x.items() if v*a}
def mul(a,b,cap):
    out={}
    for (i,j,k),v in a.items():
        for (u,g,h),q in b.items():
            if i+u<=cap[0] and j+g<=cap[1] and k+h<=cap[2]:
                key=i+u,j+g,k+h;out[key]=out.get(key,0)+v*q
    return {k:v for k,v in out.items() if v}
def symbolic_conditions():
    # Row GL2 puts two independent hard momenta into the standard basis.
    # Add multiples of both momentum rows to the auxiliary row to clear its
    # first two entries. Its remaining generic scale sets the third to one.
    ctx=fmpz_mpoly_ctx.get(('u','v','x','y'));u,v,x,y=ctx.gens()
    t=(1,0,0);w=(0,0,1)
    z=[(unit,{},{}),({},unit,{}),({O:u},{O:v},unit),
       ({O:-1-u,t:-x},{O:-1-v,t:-y},{O:-1,w:-1}),({t:x},{t:y},{w:1})]
    out=evaluate(z,(2,0,2));rows=[]
    for j in range(3):
        for i in range(3-j):
            group={}
            for k,p in enumerate(out):
                val=p.get((i,0,j),0)
                if not val:continue
                terms={(0,0,0,0):val} if isinstance(val,int) else val.to_dict()
                for m,a in terms.items():
                    group.setdefault(tuple(m),[0]*10)[k]=int(a)
            rows.extend(group.values())
    return rows
def perm(p):return (-1)**sum(i>j for h,i in enumerate(p) for j in p[h+1:])
def static(a):return {O:int(a)} if a else {}
def fixture():
    j=static(1);k=static(-1)
    a={(1,0,0):1};b={(0,1,0):1};w={(0,0,1):1}
    return [(j,{},{}),({},j,{}),(add(k,scale(b,-1)),add(k,scale(a,-1),scale(b,-2)),add(k,scale(w,-1))),({},a,j),(b,scale(b,2),w)]
def single(seed):
    rng=random.Random(seed);M=[[rng.randrange(-3,4) for _ in range(3)] for j in range(3)]
    p=[tuple(static(M[j][i]) for j in range(3)) for i in range(3)]+[tuple(static(-sum(a)) for a in M)]
    d=tuple({(1,0,0):rng.randrange(1,5)} for j in range(2))+({(0,0,1):1},)
    p[3]=tuple(add(x,scale(y,-1)) for x,y in zip(p[3],d));p.append(d)
    return p
def evaluate(p,cap):
    words0=words();two=list(combinations(range(5),2));three=list(combinations(range(5),3))
    def edge(i,j):return add(mul(p[i][0],p[j][1],cap),scale(mul(p[i][1],p[j][0],cap),-1))
    E={(i,j):edge(i,j) for i,j in permutations(range(5),2)}
    H={(i,j,k):add(mul(E[i,j],p[k][2],cap),mul(E[j,k],p[i][2],cap),mul(E[k,i],p[j][2],cap)) for i,j,k in permutations(range(5),3)}
    ans=[{} for _ in words0]
    for pm in permutations(range(5)):
        t=[E[pm[i],pm[j]] for i,j in two];h=[H[pm[i],pm[j],pm[k]] for i,j,k in three]
        for n,(ii,jj) in enumerate(words0):
            v=static(perm(pm))
            for q in sorted([t[i] for i in ii]+[h[j] for j in jj],key=len):
                v=mul(v,q,cap)
                if not v:break
            ans[n]=add(ans[n],v)
    return ans
def at(xs,k):return [int(p.get(k,0)) for p in xs]
def rank(x):return fmpq_mat(x).rank()
def main():
    controls();assert mult(5,(8,8,3))==10
    z=evaluate(fixture(),(1,3,1));a=at(z,(0,3,0));b=at(z,(1,2,1))
    conditions=[]
    for n in range(8):
        controls();v=evaluate(single(613+n),(2,0,2))
        for j in range(3):
            for i in range(3-j):
                r=at(v,(i,0,j))
                if any(r) and rank(conditions+[r])>len(conditions):conditions.append(r)
    symbol=symbolic_conditions();assert rank(conditions+symbol)==len(conditions)
    c=[2*y+x for x,y in zip(a,b)]
    assert all(row[4]==0 for row in symbol) and a[4]==0 and b[4]==-6
    pair,tri=words()[4];labels=list(combinations(range(5),2));trips=list(combinations(range(5),3))
    ww=[labels[i] for i in pair]+[trips[i] for i in tri]
    counts=[sum(i in m for m in ww) for i in range(5)];assert min(counts)>=3
    return dict(words=words(),section_dimension=10,explicit_witness_word=ww,witness_occurrences=counts,witness_corners=[a[4],b[4]],corner3330=a,corner3321=b,
         unconditioned_rank=rank([a,b]),one_hard_soft_order_rows=conditions,
         complete_symbolic_one_soft_rows=len(symbol),one_soft_rank=len(conditions),with_3330=rank(conditions+[a]),
         with_both=rank(conditions+[a,b]),with_predicted_difference=rank(conditions+[c]),
         normalization='B5_soft_corner_exact unbalanced frame, d4=(0,1), d5=(1,2)')
if __name__=='__main__':print(json.dumps(main(),indent=2))

