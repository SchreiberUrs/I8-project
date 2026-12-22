"""Independent nonzero end of the detector benchmark using B's real source columns."""
from pathlib import Path
from fractions import Fraction as F
from contextlib import redirect_stdout
import io,sys,json,time
from A0006_benchmark import memory,controls

root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root.parent/'two-loop-B'/'work'))
from B5_overlap_hook import column_block,terms,harmonic,inner,pairs,ARCH
from A0005_pilot import wedge_minor_derivatives


def main():
    controls()
    # Identify the two six-row conventions by their exact cross Gram.
    def convert(z):
        return {(t//4+1,t%4,tuple(j for j,c in enumerate(e) for _ in range(c))):a
                for (e,t),a in z.items()}
    own=[convert(wedge_minor_derivatives(i,j)) for i,j in pairs]
    other=[harmonic(i,j) for i,j in pairs]
    T=[[F(inner(v,w),inner(w,w)) for w in other] for v in own]
    for v,row in zip(own,T):
        assert all(v.get(key,0)==sum(a*w.get(key,0) for a,w in zip(row,other))
                   for key in set().union(v,*other))
    ref=json.loads((ARCH/'seven-exact-81-functional.json').read_bytes())
    cov=list(map(F,ref['normalized_target_reads']))
    rows=[]
    for i in range(6):
        controls();wall=time.perf_counter_ns(); cpu=time.process_time_ns()
        z=terms(column_block(i))
        reads=[inner(w,z)/F(240) for w in own]
        official=[0,0,-F(6,5)*cov[i],0,0,-F(12,5)*cov[i]]
        assert all(a==sum(b*d for b,d in zip(row,official))/240 for a,row in zip(reads,T))
        rows.append(dict(column=i,sparse_terms=len(z),reads=list(map(str,reads)),
                         wall_ns=time.perf_counter_ns()-wall,cpu_ns=time.process_time_ns()-cpu,
                         peak_RSS_bytes=memory()))
    print(json.dumps(dict(row_change=[[str(q) for q in r] for r in T],columns=rows),indent=2))
if __name__=='__main__':main()
