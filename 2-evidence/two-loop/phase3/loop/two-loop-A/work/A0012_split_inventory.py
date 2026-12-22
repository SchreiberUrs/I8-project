"""Ordered physical CS/Pauli source-tensor kernels of the rigid T(C,psi) split.

Left cubic CS, right cubic Pauli. Path 0 has the marked C->psi transition
and ends at a spinor. Path 1 ends at the right form and path 2 at the other
spinor. Left/right, the marked path and all three path identities are fixed
by the fields. We keep tensor words distinct, before index cancellations.
"""
from collections import Counter
from functools import cache
from itertools import permutations,product,combinations
from math import factorial,prod,comb
from time import perf_counter
import json

def comp(n,k):
    if k==1:yield (n,);return
    for j in range(n+1):
        for z in comp(n-j,k-1):yield (j,*z)
def patterns():
    for counts in [(0,0,0,3),(2,0,0,1),(0,2,0,1),(0,0,2,1)]:
        for gaps in comp(7,7):
            for fermions in permutations((7,-3,-5)):
                pos=gi=0;words=[]
                for f in counts:
                    arr=[]
                    for _ in range(f):
                        arr.extend((0,)*gaps[gi]);arr.append(fermions[pos]);pos+=1;gi+=1
                    arr.extend((0,)*gaps[gi]);gi+=1;words.append(tuple(arr))
                yield words
@cache
def trans(word,begin):
    # Start on a form propagator. Bit i records whether i units of boost
    # deficit can be spent on loop numerator slots. Four units correspond
    # to two Gaussian pairs. State weights use doubled boost units.
    live={0};weight=begin;spin=False
    for x in word:
        if x==99:
            assert not spin
            inc=7;n=1;spin=True
        elif x==0:
            inc=-2;n=1   # CS k F or Pauli F followed by the spinor slash.
        else:
            n=1+int(not spin);inc=x+2*n;spin=not spin
        weight+=inc;limit=7 if spin else 6
        live={s+d for s in live for d in range(min(4-s,2*n)+1) if -limit<=weight-2*(s+d)<=limit}
        if not live:break
    return tuple((weight-2*i,i) for i in sorted(live))
@cache
def start():
    # All eleven slots of the CS orientation are distinct. Choose disjoint
    # two derivative directions and three unordered, ordered-field three-forms.
    wt=(1,)*5+(-1,)*5+(0,)
    vals=set()
    for first,second in combinations(range(11),2):
        rest=set(range(11))-{first,second};s=2-wt[first]-wt[second]
        for a in combinations(rest,3):
            rem=rest-set(a)
            for b in combinations(rem,3):
                c=rem-set(b)
                # The left trilinear tensor is raised with the propagator
                # metric, hence these are opposite to the tested CS indices.
                wa,wb,wc=(-2*sum(wt[t] for t in block) for block in (a,b,c))
                assert wa+wb+wc==2*(2-s)
                vals.add((wa,wb,wc,s))
    return sorted(vals)
def admissible(words):
    w0=words[0]+(99,)+words[1];w1=words[2];w2=words[3]
    for a,b,c,s in start():
        for u,i in trans(w0,a):
            if s+i>4:continue
            for v,j in trans(w1,b):
                if s+i+j>4:continue
                for w,k in trans(w2,c):
                    d=4-s-i-j-k
                    # Right endpoint Pauli vertex has one derivative on C.
                    if 0<=d<=2 and u+v+w+2*(1-d)==0:return True
    return False
def transitions(words):
    nCS=0
    for i,seq in enumerate(words):
        spin=i==1
        for z in seq:
            if z==0:nCS+=not spin
            else:spin=not spin
    return nCS
def denominator_union():
    # Fix placements of the two coincident-momentum pairs (labels 0/1
    # and 2/3) and the two charged labels 8/9. A denominator remembers
    # the ordered momenta and the position of T at zero momentum.
    # With oriented endpoint/path roles fixed, species compatibility for
    # a momentum word depends only on each of these six segment indices.
    generic=fixed=0;hist=Counter()
    caps=list(comp(10,4))
    assignments=Counter()
    for lab in product(range(4),repeat=6):
        used=tuple(lab.count(i) for i in range(4))
        a,b,c,d,e,f=lab
        def ok(i,j,k):
            return (1<<i)^(1<<j)^(1<<k)==8
        m=sum(ok(i,j,k) for i in (a,b) for j in (c,d) for k in (e,f))
        g=sum(ok(a,c,k) for k in (e,f))
        assignments[used,m,g]+=1
    for (used,m,g),ct in assignments.items():
        if not m:continue
        multi=ct*factorial(4)*sum(prod(factorial(s)//factorial(s-u) for s,u in zip(k,used)) for k in caps if all(s>=u for s,u in zip(k,used)))
        fixed+=multi;generic+=multi*bool(g);hist[m]+=multi
    assert fixed%4==0 and all(v%4==0 for v in hist.values())
    return generic,fixed//4,{k:v//4 for k,v in sorted(hist.items())}
def main():
    start_time=perf_counter();allbins=Counter();live=Counter();ex={}
    for seq in patterns():
        n=transitions(seq);allbins[n]+=1
        if admissible(seq):
            live[n]+=1
            if n not in ex:ex[n]=seq
    assert sum(allbins.values())==4*comb(13,6)*6==41184
    factor=2*factorial(7);a,b,h=denominator_union()
    assert sum(k*v for k,v in h.items())==sum(allbins.values())*factor
    print(json.dumps(dict(endpoint_pair='CS / Pauli',marked='C receives T(C,psi) from spinor',physical_plane_fields='7 C, 3 psi, 1 epsilon',
        tensor_types_before_labeling=dict(sorted(allbins.items())),boost_passed_types=dict(sorted(live.items())),
        two_charge_orientations_and_form_label_factor=factor,signed_tensor_word_keys_before_contractions=sum(allbins.values())*factor,
        retained_after_weight_necessary_test=sum(live.values())*factor,exact_ordered_momentum_keys_generic_before_pruning=a,
        exact_ordered_momentum_keys_center_before_pruning=b,number_of_distinct_spin_and_label_routings_on_each_center_key=h,
        independent_CS_endpoint_weight_options=len(start()),selected_templates=ex,elapsed_seconds=perf_counter()-start_time,
        scope='one oriented source family; key counts distinguish ordered external routing and numerator vertex type. Passing a weight test does not assert a nonzero contraction.'),indent=2))
if __name__=='__main__':main()

