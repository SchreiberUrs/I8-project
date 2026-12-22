"""Reconstruct the 32 explicit boundary columns over Q with a deterministic CRT bound.
Solve the 42 published upper-primitive readouts exactly for the classical source.
"""
from itertools import combinations, permutations
from fractions import Fraction
from math import factorial,prod,gcd
from pathlib import Path
import sys,json,time,gzip,zipfile
import numpy as np
import absolute_boundary as ab
import extended_boundary as ex
import project_rows as pr
sys.path.insert(0,str(next(p for p in ab.HERE.parents if p.name=="I8-workspace")/"work/order2-explicit/runtime-local"))
from flint import fmpq,fmpq_mat,fmpz_mat
def maxima(h,a):
    maxreg=maxspecial=maxt=maxq=0
    for i in range(8):
        rest=[j for j in range(8) if j!=i]
        k=np.vstack([h[rest],-h[rest].sum(axis=0)])
        maxt=max(maxt,max(int(np.abs(ab.det(ab.E,*k[list(t)])).max()) for t in combinations(range(8),3)))
        maxq=max(maxq,max(abs(int(ab.det(*k[list(t)]))) for t in combinations(range(8),4)))
        for x in range(7):
            u=a[:,rest[x]]
            for y in range(x+1,7):
                maxreg=max(maxreg,int(abs(ab.det(k[x],u,k[y],a[:,rest[y]])).max()))
            for y,z in combinations(range(8),2):
                maxreg=max(maxreg,int(abs(ab.det(k[x],u,k[y],k[z])).max()))
        for q in range(4):
            v=a[:,i,q,None]*h[i]-h[i,q]*a[:,i]
            for y in range(7):
                maxspecial=max(maxspecial,int(abs(ab.det(k[7],v,k[y],a[:,rest[y]])).max()))
            for y,z in combinations(range(8),2):
                maxspecial=max(maxspecial,int(abs(ab.det(k[7],v,k[y],k[z])).max()))
    # Twice each normalized column is integral. Separate the four cofactor
    # components, the eight choices of acted-on neutral, and the 8! assignments.
    b=8*factorial(8)*4*maxspecial*maxt*max(maxreg**3*maxq**2,maxreg**4*maxq)
    return [maxreg,maxspecial,maxt,maxq],b
def main():
    start=time.process_time();fixed,h,a,_,_=ab.load()
    pri=json.loads((ab.HERE/"projection-1009.json").read_text())
    sec=json.loads((ab.HERE/"extended-1009.json").read_text())
    w4=[z["word"] for z in pri["basis_words"]];w3=[z["word"] for z in sec["entries"]]
    assert len(w4)+len(w3)==32
    ceilings,bound=maxima(h,a);print("ceilings",ceilings,"twice-column bound",bound,flush=True)
    previous=np.zeros((262,32),dtype=object);M=1;used=[]
    for p in (1000003,1000033,1000037,1000039,1000081,1000099):
        assert all(p%j for j in range(2,int(p**.5)+1));ab.P=ex.P=p
        four=ab.setup(h,a);three=[ex.prepare_basis(h,a,i) for i in range(8)]
        mat=np.column_stack([ab.column(w,four) for w in w4]+[ex.column(w,three) for w in w3])
        residues=2*mat%p
        step=(residues-np.asarray(previous%p,dtype=np.int64))*pow(M,-1,p)%p
        previous+=M*step.astype(object);M*=p;used.append(p)
        print("reconstructed modulo",p,"cumulative CPU",round(time.process_time()-start,2),flush=True)
        if M>2*bound:break
    assert M>2*bound
    twice=np.where(previous>M//2,previous-M,previous)
    assert max(abs(int(x)) for x in twice.ravel())<=bound
    for p in (1009,1013):
        one=json.loads((ab.HERE/("absolute-"+str(p)+".json")).read_text())
        rec={str(e["word"]):c for e,c in zip(one["entries"],one["columns"])}
        two=json.loads((ab.HERE/("extended-"+str(p)+".json")).read_text())
        rec.update({str(e["word"]):e["column"] for e in two["entries"]})
        want=np.array([rec[str(w)] for w in w4+w3]).T
        assert np.array_equal(np.asarray(twice%p,dtype=int)*pow(2,-1,p)%p,want)
    with zipfile.ZipFile(ab.D9.parents[2]/"order3-centered-separation/order3-centered-separation.zip") as z:
        aff=json.loads(gzip.decompress(z.read("morning-affine-tests.json.gz")))["rows"]
    ell=fmpz_mat([[int(x) for x in r["coeff"]] for r in aff])
    lifted=fixed["primitive_upper_columns"];p=1009;pr.P=p
    lmod=np.array([[pr.mod(x) for x in row] for row in lifted],dtype=np.int64)
    pp=pr.kernel(lmod)[0];assert len(pp)==10
    vals=fmpq_mat(ell*fmpz_mat([[int(x) for x in row] for row in twice]))/2
    cols=fmpq_mat([[fmpq(str(lifted[i][j])) for j in pp]+[vals[i,j] for j in range(32)] for i in range(42)])
    src=fmpq_mat(ell*fmpz_mat([[int(y)] for y in fixed["mixed_numerators"]]))/int(fixed["mixed_denominator"])
    solution=cols.solve(src)
    assert cols*solution==src
    raw=list(map(int,fixed["raw_integer_covector"]))
    num=sum(x*int(y) for x,y in zip(raw,twice[:,0]));sep=Fraction(num,2)
    out=dict(ceiling_factors=ceilings,twice_bound=str(bound),crt_primes=used,
             second_prime_checks=[1009,1013],four_pair_words=w4,three_pair_words=w3,
             twice_columns=[[int(x) for x in row] for row in twice],first_exact_separator=str(sep),
             lift_indices=pp,solution=[str(solution[i,0]) for i in range(42)],
             identity="L P = L boundary-columns times solution[10:] plus primitive_upper_columns[:,lift_indices] times solution[:10]. All 42 rational equalities checked.",
             cpu_seconds=round(time.process_time()-start,2))
    (ab.HERE/"rational-certificate.json").write_text(json.dumps(out,separators=(",",":"))+"\n",encoding="ascii")
    print("42 exact equalities; 32 boundary columns; raw separator residues",num*pow(2,-1,1009)%1009,num*pow(2,-1,1013)%1013,"CPU",out["cpu_seconds"],flush=True)
if __name__=="__main__":main()
