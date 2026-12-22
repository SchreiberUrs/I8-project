"""Pairwise tensor contractions with a rigorous integer bound at EACH step.

Each intermediate uses binary64 only after bounding every product and
partial sum below 2^52. This is stronger than a final-output integrality test.
"""
import numpy as np
cache={};maximum_bound=0
def einsum(labels,arrays,output='a'):
    global maximum_bound
    labels=list(labels);arrays=[np.asarray(a,dtype=np.float64) for a in arrays]
    assert all(np.all(a==np.rint(a)) for a in arrays)
    expr=','.join(labels)+'->'+output
    key=(expr,tuple(a.shape for a in arrays))
    if key not in cache:cache[key]=np.einsum_path(expr,*arrays,optimize=('greedy',10000000))[0][1:]
    for positions in cache[key]:
        positions=tuple(positions);chosen=[labels[i] for i in positions];aa=[arrays[i] for i in positions]
        other=[i for i in range(len(labels)) if i not in positions]
        keep=set(output+''.join(labels[i] for i in other));used=set(''.join(chosen))
        out=''.join(sorted(used&keep));summed=used-set(out)
        dims={ch:a.shape[k] for lab,a in zip(chosen,aa) for k,ch in enumerate(lab)}
        bound=1
        for a in aa:bound*=int(np.max(np.abs(a)))
        for ch in summed:bound*=dims[ch]
        assert bound<2**52,('Intermediate integer safety bound',bound,chosen,out)
        maximum_bound=max(maximum_bound,bound)
        value=(np.zeros(tuple(dims[ch] for ch in out),dtype=np.float64) if bound==0
               else np.einsum(','.join(chosen)+'->'+out,*aa,optimize=True))
        assert np.all(value==np.rint(value))
        assert np.max(np.abs(value))<=bound
        labels=[labels[i] for i in other]+[out];arrays=[arrays[i] for i in other]+[value]
    assert len(arrays)==1
    return np.einsum(labels[0]+'->'+output,arrays[0]).astype(np.int64)

def metric_contract(labels,arrays,eta,output='a'):
    seen=set(output);aa=[]
    for lab,arr in zip(labels,arrays):
        arr=arr.copy()
        for k,ch in enumerate(lab):
            if ch not in seen:
                seen.add(ch);shape=[1]*arr.ndim;shape[k]=len(eta);arr*=eta.reshape(shape)
        aa.append(arr)
    return einsum(labels,aa,output)
