"""Attribute the pivots of B's joint later-block receipt (B5-4D-cluster-five-15.json) to GL3 weights."""
import os, sys, json
from collections import Counter
import numpy as np
BW=os.environ.get('N9_BWORK','<private-archive>/n9/bwork'); sys.path.insert(0,BW)
import B5_fourspan_cluster as C
M=C.M; group=M.order[5:]; prior=M.order[:5]
ws=[w for w in C.weights(group[:3]) if tuple(-x for x in w[::-1])<=w or w in ((1,1,-2),(2,1,-3),(1,-2,-3))]
counts=[C.projections(w,prior,group)[0] for w in ws]
rec=json.load(open(os.path.join(BW,'B5-4D-cluster-five-15.json'))); N=rec['flags']
bounds=np.cumsum([0]+[c*N for c in counts]); by=Counter()
for col in rec['columns']:
    for i,k,d in col['pivots']:
        wi=int(np.searchsorted(bounds,k,side='right')-1) if k<bounds[-1] else None
        by[(['321','330','411','422','440'][col['label']], str(ws[wi]) if wi is not None else 'ext')]+=1
print('weights (row order):',ws); print('rows per weight:',counts)
for lab in ['321','330','411','422','440']:
    print(lab, sorted([(w,c) for (l,w),c in by.items() if l==lab]), 'total', sum(c for (l,w),c in by.items() if l==lab))
