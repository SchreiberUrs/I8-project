"""One exact coefficient of the regular b=3 correction, pushed back to raw
normal Fock source coefficients. Inputs are already projected to the GL4 type.
"""
from collections import defaultdict,Counter
from fractions import Fraction as Q
from pathlib import Path
from math import lcm
import json,time
from A0006_benchmark import controls,memory
from A0006_edge_probes import gamma

def signmove(mask,p,q):
    lo,hi=sorted((p,q))
    return (-1)**(((mask>>(lo+1))&((1<<(hi-lo-1))-1)).bit_count())
def shift(mask,p):return (-1)**((mask&((1<<p)-1)).bit_count())
def occ(mask):return [(mask>>(8*i))&255 for i in range(4)]
def action(rows,w):
    out=defaultdict(int)
    for m,c in rows.items():
        z=occ(m);n=[q.bit_count() for q in z];x=[u-v for u,v in zip(n,w)]
        out[m]+=(74-sum(a*b for a,b in zip(x,n)))*c
        for j in range(4):
            if not x[j]:continue
            for i in range(4):
                moved=z[j]&~z[i]
                while moved:
                    bit=moved&-moved;s=bit.bit_length()-1;moved^=bit
                    p=8*j+s;q=8*i+s
                    out[m^(1<<p)^(1<<q)]-=c*(x[i]+1)*signmove(m,p,q)
    return {m:v for m,v in out.items() if v}
def main():
    start=time.perf_counter_ns();cpu=time.process_time_ns();root=Path(__file__).resolve().parent
    pol=list(map(Q,json.loads((root/'A0006-line-residue.json').read_bytes())['b3_laplacian']['polynomial']))
    r=json.loads((root/'A0006-minimal.json').read_bytes())['at_most_one_pair']['probes'][2]
    k=3
    m=sum(1<<(8*i+s) for i,s in r[0])
    for s in range(8):
        if s<=k:m|=1<<(24+s)
        if s>=k:m|=1<<(16+s)
    # Choose one nonzero term of d_v^t: consume one transverse v_i^a and
    # insert the corresponding eta_{i,beta} before the scalar right inverse.
    for i,a in r[1]:
        beta,phase=gamma(a,k);q=8*i+beta
        if not m>>q&1:break
    else:raise AssertionError
    consumed=[i,a]
    m|=1<<q
    x=(0,0,7-k,k);w=[n.bit_count()-e for n,e in zip(occ(m),x)]
    den=lcm(*(a.denominator for a in pol));P=[int(a*den) for a in pol]
    rows={m:P[-1]};counts=[]
    for c in reversed(P[:-1]):
        controls();rows=action(rows,w);rows[m]=rows.get(m,0)+c
        if not rows[m]:del rows[m]
        counts.append(len(rows))
    assert all(all(a.bit_count()>=b for a,b in zip(occ(m),w)) for m in rows)
    # Ordinary coefficient transpose of d_x^*: the higher input x_i exponent
    # contributes the exact factor x_i+1.
    nz=[];che=[];xs=set()
    for s in range(8):
        controls();col=defaultdict(int)
        for m,z in rows.items():
            for i,bits in enumerate(occ(m)):
                if not bits>>s&1:
                    q=8*i+s
                    col[m|(1<<q)]+=z*(bits.bit_count()-w[i]+1)*shift(m,q)
        nz.append(sum(v!=0 for v in col.values()));che.append(str(sum(v*v for v in col.values())))
        for m,v in col.items():
            if v:xs.add(tuple(k.bit_count()-j for k,j in zip(occ(m),w)))
    print(json.dumps(dict(probe=2,spin_slot=k,consumed_vector=consumed,
        vector_axis=a,positive_polynomial_denominator=den,intermediate_support=counts,
        final_support_by_ghost=nz,distinct_scalar_monomials=len(xs),squared_integer_norms=che,
        wall_ns=time.perf_counter_ns()-start,cpu_ns=time.process_time_ns()-cpu,peak_RSS_bytes=memory()),indent=2))
if __name__=='__main__':main()



