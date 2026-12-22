"""Measure three further reachable mixed routes, including the geometry reuse split."""
from A0006_reachable import *
from A0006_native_moments import table
def main():
    jobs=[((6,1,3),(5,4),(2,0)),((2,5,1),(0,6),(4,3)),((3,4,6),(5,0),(1,2))]
    rows=[]
    for order in jobs:
        controls();start=time.perf_counter_ns();cpu=time.process_time_ns()
        T,N,M=table(7,order)
        geo=time.perf_counter_ns()-start
        W,used=numerator(order)
        out=residue([[a,b,v] for (a,b),v in T.items()],W);assert out
        rows.append(dict(order=order,records=N,path_sums=len(T),peak_group=M,nonzero_placements=used,
                         period=str(out),geometry_ns=geo,contraction_ns=time.perf_counter_ns()-start-geo,
                         cpu_ns=time.process_time_ns()-cpu,peak_RSS_bytes=memory()))
    print(json.dumps(rows,indent=2))
if __name__=='__main__':main()

