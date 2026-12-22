"""Small exact dynamic-programming planner; arithmetic remains in exact_contraction.
Limit the size and estimated work of each binary contraction. This avoids
NumPy's fallback to a single enormous multioperand contraction.
"""
from math import prod
def plan(labels,shapes,output,max_elements=10_000_000,max_work=500_000_000):
    n=len(labels);allmask=(1<<n)-1
    dims={c:shape[k] for lab,shape in zip(labels,shapes) for k,c in enumerate(lab)}
    unions={0:set()}
    for mask in range(1,allmask+1):
        bit=mask&-mask;unions[mask]=unions[mask^bit]|set(labels[bit.bit_length()-1])
    outs={mask:unions[mask]&(set(output)|unions[allmask^mask]) for mask in unions}
    best={1<<i:(0,None) for i in range(n)}
    for mask in range(1,allmask+1):
        if mask in best:continue
        if prod(dims[c] for c in outs[mask])>max_elements:continue
        low=mask&-mask;sub=(mask-1)&mask;choice=None
        while sub:
            other=mask^sub
            if sub&low and sub in best and other in best:
                work=prod(dims[c] for c in outs[sub]|outs[other])
                cost=best[sub][0]+best[other][0]+work
                if work<=max_work and (choice is None or cost<choice[0]):choice=(cost,(sub,other))
            sub=(sub-1)&mask
        if choice is not None:best[mask]=choice
    if allmask not in best:raise ValueError('No affordable binary contraction path')
    current=[1<<i for i in range(n)];path=[]
    def visit(mask):
        split=best[mask][1]
        if split is None:return
        a,b=split;visit(a);visit(b);indices=(current.index(a),current.index(b))
        path.append(indices)
        current[:]=[v for k,v in enumerate(current) if k not in indices]+[mask]
    visit(allmask)
    return path,best[allmask][0]
