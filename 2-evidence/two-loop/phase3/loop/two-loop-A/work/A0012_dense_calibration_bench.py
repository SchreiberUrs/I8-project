"""Dense finite-field calibration and exact rational sanity benchmark, one FLINT thread."""
import physical_gravitino_cut
from flint import ctx,nmod_mat,fmpq_mat
from random import Random
from statistics import median
from time import perf_counter
from fractions import Fraction
import json
def main():
    ctx.threads=1;p=1000000007;out=[];rat=[];rng=Random(819312)
    for n in (128,256,512,1024):
        data=[rng.randrange(p) for _ in range(n*n)];rhs=nmod_mat(n,1,[rng.randrange(p) for _ in range(n)],p)
        init=[];solve=[]
        for i in range(3):
            t=perf_counter();A=nmod_mat(n,n,data,p);init.append(perf_counter()-t)
            t=perf_counter();x=A.solve(rhs);solve.append(perf_counter()-t)
            assert A*x==rhs
        out.append({'n':n,'initialize':median(init),'solve':median(solve),'repetitions':3})
    for n in (32,64,128):
        A=fmpq_mat(n,n,[rng.randrange(-64,65) for _ in range(n*n)]);b=fmpq_mat(n,1,[rng.randrange(-64,65) for _ in range(n)])
        t=perf_counter();x=A.solve(b);z=perf_counter()-t;assert A*x==b
        rat.append({'n':n,'solve':z,'first_solution_bits':[int(x[0,0].p).bit_length(),int(x[0,0].q).bit_length()]})
    print(json.dumps({'prime':p,'FLINT_threads':ctx.threads,'modular':out,'rational':rat,'scope':'dense single-RHS systems with generated entries, checked over the base field; no pivot search or communication'},indent=2))
if __name__=='__main__':main()
