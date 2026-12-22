"""Independent direct orbit evaluation. No factorization by the alternating five-set."""
from B9_trace_char import W,np,fmpz_mat,sha256,json,sign
from B9_trace_mixed import geometry
from itertools import permutations,combinations
from pathlib import Path

def det_table(h,k):
    out=np.zeros(10**k,dtype=np.int64)
    for ids in combinations(range(10),k):
        z=int(fmpz_mat([h[i] for i in ids]).det())
        if z:
            for p in permutations(range(k)):
                q=0
                for i in p:q=10*q+ids[i]
                out[q]=sign(p)*z
    return out
def verify(h,graphs,labels):
    d=det_table(h,4)
    dd=np.stack([det_table([v+(int(i==j)-int(i==9),) for i,v in enumerate(h)],5) for j in labels])
    bound=int(np.abs(d).max())**5*int(np.abs(dd).max())*3628800
    assert bound<2**63
    total=np.zeros((len(graphs),len(dd)),dtype=np.int64)
    P=np.array(list(permutations(range(8))),dtype=np.int16)
    g=[list(map(tuple,z)) for z in graphs];edges=set(e for z in g for e in z)
    for a,b in permutations(range(10),2):
        rest=np.array([i for i in range(10) if i not in (a,b)],dtype=np.int32)
        M=np.empty((10,len(P)),dtype=np.int32)
        M[0]=a;M[1]=b;M[2:]=rest[P].T
        v5=dd[:,((((10*M[0]+M[1])*10+M[2])*10+M[3])*10+M[4])]
        vv={e:d[((10*M[i]+M[j])*10+M[k])*10+M[l]] for e in edges for i,j,k,l in [e]}
        for j,z in enumerate(g):
            vals=vv[z[0]].copy()
            for e in z[1:]:vals*=vv[e]
            total[j]+=v5@vals
    return total.tolist()
def main():
    ref=W/'B9-trace-interpolate.json';meas=W/'B9-trace-all.json'
    data=json.loads(ref.read_bytes());M=data['matrix'];seeds=data['seeds']
    for k,labels in [(0,list(range(4,9))),(1,[4])]:
        ans=verify(geometry(seeds[k]),data['graphs'],labels)
        assert ans==[row[k*5:k*5+len(labels)] for row in M]
    # Recompute the six integral zero residuals directly from the two separate receipts.
    mix=W/'B9-trace-mixed.json';obs=json.loads(meas.read_bytes())['tables'];physical=json.loads(mix.read_bytes())['tables']
    from fractions import Fraction as F
    residual=[]
    for k in data['pivot_rows']:
        s,j=divmod(k,5)
        residual.append(sum(map(F,physical[s]['terms'][j]))-sum(map(F,obs[s]['data'][j]['individual_cubic'])))
    assert not any(residual)
    p=W/'B9-trace-interpolate-recheck.json'
    p.write_text(json.dumps(dict(pivot_rows=data['pivot_rows'],det_mod1009=data['det_mod1009'],residual=list(map(str,residual)),
        inputs={f.name:sha256(f.read_bytes()).hexdigest() for f in (Path(__file__),ref,meas,mix)}),separators=(',',':'))+'\n')
    print(sha256(p.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':main()
