"""Classical null-slice and conditional bosonic Ward support by histogram."""
import sys
import json
from time import perf_counter
from A0019_null_ward_counts import (ROOT,CASES9,one_prime,primes,N,controls,np)


def main():
    mode=sys.argv[1]
    assert mode in ('classical','bosonic')
    st=perf_counter()
    partial={(h,c,s):v for n,h,c,s,g,v in json.loads((ROOT/'A0013-form-ward-counts.json').read_bytes())['rows'] if g=='action'}
    physical={tuple(z[:3]):z[-1] for z in json.loads((ROOT/'A0013-ward-blocks.json').read_bytes())['rows']}
    prior=json.loads((ROOT/'A0019-null-ward-counts.json').read_bytes())
    live={tuple(z[:3]):z[-2:] for z in prior['rows']}
    if mode=='classical':
        grade=json.loads((ROOT/'A0012-stationary-spin11.json').read_bytes())['action_stationary_ceiling_by_valence']
        v0={k:grade[k] for k in range(4,10)}
    else:
        b=json.loads((ROOT/'A0019-bosonic-counts.json').read_bytes())
        bos={tuple(z[:3]):z[-1] for z in b['rows']}
        v0={int(k):v for k,v in b['totals'].items()}
    bound=max(v0.values())
    anchors={tuple(map(int,k.split(','))) for k in json.loads((ROOT/'A0013-target-species.json').read_bytes())['ninth_anchors']}
    a=np.zeros((2,len(CASES9)),dtype=object)
    mod=1;pr=[]
    for p in primes(N):
        controls();t=perf_counter()
        z=one_prime(p,mode)
        for x,u,e in zip(CASES9,*z):
            h,c,s=x
            if (mode=='classical' and not c) or (mode=='bosonic' and not h):
                assert int(u)==live[x][0]%p and int(e)==live[x][1]%p
            if mode=='bosonic' and not s:assert int(u)==physical[x]%p and int(e)==0
        if mod>bound:
            assert (a%p).tolist()==z.tolist()
            check=p
            break
        a+=mod*((z.astype(object)-a)*pow(mod,-1,p)%p)
        mod*=p;pr.append([p,perf_counter()-t])
    totals={k:[0,0,v0[k]] for k in v0};anchor=0
    for x,u,e in zip(CASES9,*a):
        assert physical[x]<=u<=u+e
        if mode=='bosonic':assert u+e<=bos[x]
        k=sum(x);totals[k][0]+=int(u);totals[k][1]+=int(e)
        if x in anchors:anchor+=int(e)
    for k,(u,e,g) in totals.items():assert u+e<=g
    support=749+sum(v0.values())-v0[9]+totals[9][0]+anchor
    print(json.dumps(dict(mode=mode,rows=[[*x,int(u),int(e)] for x,u,e in zip(CASES9,*a)],
       totals=totals,anchor_one=anchor,combined_support=support,grade_bound=bound,
       modulus=str(mod),independent_prime=check,primes_and_seconds=pr,seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()
