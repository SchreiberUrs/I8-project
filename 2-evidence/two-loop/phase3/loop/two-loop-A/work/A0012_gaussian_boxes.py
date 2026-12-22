"""Four-graviton calibration by routing seven Schwinger edges and completing the square.
The forest/deleted-edge evaluator in A4/A5 only supplies an independent endpoint check."""
from A0005_cut_to_pole import sew
from A0004_tensor import radial
from fractions import Fraction as Q
from math import factorial,prod,gcd
from functools import cache
from itertools import product
from physical_gravitino_cut import fmpz_mat  # loads the shared project arithmetic runtime
from flint import fmpq_mpoly_ctx
from pathlib import Path
from hashlib import sha256
import json
W=Path(__file__).resolve().parent
ctx=fmpq_mpoly_ctx.get(tuple(f'x{i}' for i in range(7)));xx=ctx.gens()
# p4=-p1-p2-p3, all four are null.
charges={1:(1,0,0),2:(0,1,0),3:(0,0,1),4:(-1,-1,-1)}
def start(paths):
    lens=tuple(len(q)+1 for q in paths);assert sum(lens)==7
    a,b,c=[sum(xx[sum(lens[:j]):sum(lens[:j+1])]) for j in range(3)];U=a*b+b*c+c*a
    n=0;loop=[[ctx.constant(0) for j in range(3)] for v in range(2)];shifts=[]
    for labs,v in zip(paths,((1,0),(0,1),(-1,-1))):
        k=(0,0,0)
        for h in (*labs,0):
            x=xx[n];n+=1;shifts.append((x,k))
            for j,t in enumerate(k):
                for r,w in enumerate(v):loop[r][j]+=w*t*x
            if h:k=tuple(i+j for i,j in zip(k,charges[h]))
    def form(s,t):
        u=-s-t;metric=((0,s,u),(s,0,t),(u,t,0))
        def dot(v,w):return sum(metric[i][j]*v[i]*w[j] for i,j in product(range(3),repeat=2))/2
        # Keep all constants in the exact polynomial ring.
        c0=sum(x*sum(metric[i][j]*v[i]*v[j] for i,j in product(range(3),repeat=2)) for x,v in shifts)/2
        b0,b1=loop
        return U*c0-((b+c)*dot(b0,b0)+(a+c)*dot(b1,b1)-2*c*dot(b0,b1))
    return lens,U,form
@cache
def coeff(lens,exp):
    h=[0]
    for n in lens:h.append(h[-1]+n)
    powers=tuple(w+sum(exp[l:r]) for w,l,r in zip(lens,h,h[1:]));assert sum(powers)==19
    return Q(prod(map(factorial,exp)),24)*radial(19,*powers)
def main():
    assert not any((d/k).exists() for d in (W.parent,W.parent.parent) for k in ('STOP','PAUSE'))
    graphs=sew();values=[Q(0)]*7;records=[]
    for paths,(ch,visits) in sorted(graphs.items()):
        lens,U,form=start(paths);uforms=[form(1,0),form(0,1)]
        assert all(v.total_degree()==3 for v in uforms)
        # Every two-tree term is square-free and each coefficient is the
        # signed invariant of its external partition.
        assert all(max(m)<=1 for v in uforms for m,a in v.terms())
        vals=[];nterms=[]
        for t in range(7):
            F=uforms[0]+t*uforms[1];p=F**4
            z=sum(Q(str(v))*coeff(lens,tuple(map(int,m))) for m,v in p.terms())
            vals.append(z);nterms.append(len(p));values[t]+=(1,t,-1-t)[ch]**2*z
        records.append(dict(paths=paths,label_channel=ch,sewing_visits=visits,schwinger_U_terms=len(U),
           forest_s_and_t=[str(v) for v in uforms],gaussian_integral=list(map(str,vals)),taylor_terms=nterms))
    a=values[0]/2;b=(values[1]-66*a)/4
    assert all(z==a*sum(v**6 for v in (1,t,-1-t))+b*(t*(-1-t))**2 for t,z in enumerate(values))
    g=gcd(abs(a.numerator*b.denominator),abs(b.numerator*a.denominator))
    scale=Q(g,a.denominator*b.denominator);pair=[int(v/scale) for v in (a,b)]
    assert (pair,scale)==([438,-53],Q(1,48*5791500))
    old=json.loads((W/'A0005-cut-to-pole.json').read_bytes().decode('utf-8-sig'))
    assert (a,b)==(Q(old['alpha_over_pi']),Q(old['beta_over_pi']))
    return dict(independent_graphs=len(graphs),kinematics='s=1,t=0..6,u=-s-t',pole_over_pi=list(map(str,values)),
      primitive_integer_coefficients=pair,normalization=str(scale),graphs=records,
      inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),W/'A0004_tensor.py',W/'A0005_cut_to_pole.py',W/'A0005-cut-to-pole.json')})
if __name__=='__main__':print(json.dumps(main(),indent=1))

