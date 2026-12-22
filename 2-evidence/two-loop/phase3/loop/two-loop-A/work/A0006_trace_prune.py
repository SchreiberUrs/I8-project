"""Price only transverse Gram sectors which survive a choice of physical detector."""
from A0006_detector import *
from itertools import permutations,combinations

def tuple_rows(v):return [tuple(tuple(tuple(j) for j in e) for e in r) for r in v]
def gram2(row,pair,sp,vp):
    ret=0
    for s,v,r,k in entries(row,pair,False):
        if not all(v[i]==v[j] for i,j in vp):continue
        for w in (s,(s[1],s[0],s[2],s[3])):
            if all(w[i]==w[j] for i,j in sp):ret+=k
    return ret
def main():
    root=Path(__file__).resolve().parent
    M=json.loads((root/'A0006-edge-matrix.json').read_bytes());D=json.loads((root/'A0006-detector.json').read_bytes())
    rows=tuple_rows(M['probes']);W=D['outgoing'];H=D['detector'];cols=[];spec=[]
    for pair,sp,vp in product(range(15),pairings(tuple(range(4))),pairings(tuple(range(4)))):
        col=[gram2(row,pair,sp,vp) for row in rows]
        if rank(cols+[col])>len(cols):cols.append(col);spec.append([pair,sp,vp])
    assert len(cols)==1
    col=cols[0];a,b=dot(H,col),dot(W,col)
    adj=canonical([Q(b)*s-Q(a)*z for s,z in zip(H,W)]) if b else None
    if adj:
        assert not dot(col,adj) and all(not dot(x,adj) for x in M['incoming_transpose'])
        assert rank([W,adj])==2
    print(json.dumps(dict(double_Gram_rank=len(cols),basis=col,column=spec[0],initial_read=a,
        outgoing_read=b,trace_independent_detector=adj),indent=2))
if __name__=='__main__':controls();main()

