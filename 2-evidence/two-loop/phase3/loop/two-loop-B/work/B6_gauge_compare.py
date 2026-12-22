"""Compare coefficient sizes and support in two symplectically normalized quotient gauges."""
from B6_simple_gauge import simple
from B6_pole_degree import total
from B6_exact_pull import cut,J,FLAGS,XI,af,np,fmpq
from math import lcm
from contextlib import nullcontext
from time import perf_counter
import sys
def compare(j,i,th):
    direc=af.shortlist(j,th,0)
    def stats(A):
        a=[[fmpq(x) for x in J.const(z).v] for z in A.flat]
        den=[lcm(*(int(y.q) for y in t)) for t in zip(*a)]
        return [sum(bool(y) for q in a for y in q),max(x.bit_length() for x in den),lcm(*den).bit_length(),sum(den[k].bit_length() for k in range(len(den)))]
    for ctx in (nullcontext(),simple()):
        st=perf_counter()
        with total(2),ctx:
            L,R,rf,pre,s=cut.frame(j,i,4,th,XI,FLAGS[0],direc)
            print('L,R,probe',stats(L),stats(R),stats(rf(3,0)),round(perf_counter()-st,2),flush=True)
if __name__=='__main__':compare(*map(int,sys.argv[1:4]))

