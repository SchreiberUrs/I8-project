import sys, pickle, json, time, itertools
import n9_project as Pj
from collections import Counter, defaultdict
pk=sys.argv[1]; cols=[int(x) for x in sys.argv[2].split(',')]
ph=pickle.load(open(pk,'rb'))
# zero-sum weights present in Phi
def weights_of(Phi): return sorted({Pj.wt24(m) for m in Phi})
report=[]
for c in cols:
    Phi=ph[c]; t=time.time()
    ws=[w for w in weights_of(Phi)]
    tot=Counter(); outside=Counter(); bhi=Counter(); resid=0; notfull=0
    tp_all={}
    for w in ws:
        prs=[]
        for n in (4,8,12):
            pr=Pj.project(Phi,w,n)
            if pr['phi_terms']==0 and pr['basis']==0: continue
            if pr['basis'] and not pr['full']: notfull+=1
            if pr.get('residual'): resid+=1
            for (nu,ci,par,wi,a) in pr['comps']:
                tot[(nu,n,par)]+=1
                if nu not in Pj.TLABELS or par==-1: outside[(nu,n,par)]+=1
            prs.append(pr)
        tp=Pj.tpart(prs)
        out={m:z for m,z in Pj.E.higher(tp).items() if m.bit_count()<12}
        if out: bhi[w]=len(out)
    r=dict(col=c, weights=len(ws), notfull=notfull, weights_with_residual=resid,
           comps={str(k):v for k,v in sorted(tot.items())}, outside_T={str(k):v for k,v in sorted(outside.items())},
           bhi_nonzero_weights={str(k):v for k,v in sorted(bhi.items())}, seconds=round(time.time()-t))
    print(json.dumps(r),flush=True); report.append(r)
json.dump(report,open(pk.replace('.pkl','_proj.json'),'w'))
