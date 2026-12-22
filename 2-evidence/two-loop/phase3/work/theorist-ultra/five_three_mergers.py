"""Count and combine the pure-neutral lower returns of the actual centered five-to-three products."""
from fixed_harmonic_planes import H,PAT,hc,np,det
from itertools import combinations,product
from collections import Counter
from fractions import Fraction as Q
from math import factorial,prod,gcd
from hashlib import sha256
import json,sys
def run(save):
    ref=hc.HERE/'five-three-ordinary-exact.json';z=json.loads(ref.read_bytes());weights=list(map(int,z['numerators']));raw=Counter();group=Counter();tot=0;incs=Counter();species=Counter()
    for (info,k),w in zip(z['support'],weights):
        n,mode,t=info;u,v=np.array(z['planes'][n],np.int64)
        if mode=='upper':u=u+t*v
        else:v=v+t*u
        h=[];p=[];a=[];m=1
        for i,(r,s) in enumerate(zip(PAT,k)):
            m*=factorial(r-s)*factorial(s);h+=list([H[i]]*r);p+=list([u]*(r-s))+list([v]*s);a+=[i]*r
        forms=[]
        for s,y in zip(h,p):
            b=tuple(int(s[i]*y[j]-s[j]*y[i]) for i,j in combinations(range(4),2));c=gcd(*b)
            if not c:forms.append((0,()));continue
            if next(x for x in b if x)<0:c=-c
            forms.append((c,tuple(x//c for x in b)))
        count=0
        for i,j in combinations(range(8),2):
            d=det(h[i],p[i],h[j],p[j])
            if not d:continue
            cnt=prod(b for r,(b,vv) in enumerate(forms) if r not in (i,j))
            if not cnt:continue
            count+=1;species[tuple(sorted((a[i],a[j])))]+=1
            q=tuple(map(int,h[i]+h[j]));rest=tuple(sorted((a[r],forms[r][1]) for r in range(8) if r not in (i,j)))
            key=q,rest;raw[key]+=1;group[key]+=Q(w*int(d)*cnt,m)
        incs[count]+=1;tot+=count
    active=[k for k,v in group.items() if v];rec=dict(parent_products=len(z['support']),labelled_nonzero_pairs=tot,per_parent=dict(incs),distinct_before_weight_cancellation=len(raw),distinct_after_exact_weight_cancellation=len(active),active_merged_momenta=len(set(q for q,rest in active)),frequency_pair_counts={str(k):v for k,v in species.items()},parent_sha256=sha256(ref.read_bytes()).hexdigest(),scope='Pure-neutral quadratic Killing-ghost return only, on the strict plane. Canonical six-form-index polarization tuples for each of six spectators. Scalar 2 and common denominator omitted in support counts.')
    if save:(hc.HERE/'five-three-neutral-mergers.json').write_text(json.dumps(rec,indent=2)+'\n',encoding='ascii')
    print(rec,flush=True)
if __name__=='__main__':run('--save' in sys.argv)

