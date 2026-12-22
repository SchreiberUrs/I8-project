"""Private in-memory test of the optional char0 reader, plus an exact, independently checked detector block."""
from pathlib import Path
from contextlib import redirect_stdout
from fractions import Fraction
import gzip, io, json, math, os, runpy
import numpy as np
A=Path(__file__).resolve().parent
assert not (A/"inbox/STOP").exists() and os.getpriority(os.PRIO_PROCESS,0)==19 and len(os.sched_getaffinity(0))==1

def test():
    # This default invocation reads the registered projection data. All five CRT collections below are synthetic.
    with redirect_stdout(io.StringIO()):
        env=runpy.run_path(str(A/"check_projection.py"),run_name="audit_projection")
    read=env["exact_read"]
    P=env["pcol"]; primes=[n for n in range(60000001,60000200) if all(n%i for i in range(2,math.isqrt(n)+1))][:5]
    assert len(primes)==5
    # X1=0, X2=8*c*P. The signed result equals cP and the even projection is nonzero.
    c=Fraction(9,512)
    def doc(p):
        x2=[Fraction(8)*c*x for x in P]
        residue=lambda x:x.numerator*pow(x.denominator,-1,p)%p
        data={s:[[0]*262,[0]*262] for s in ["166","256","346","355","445"]}
        data["166"][1]=list(map(residue,x2))
        return {"prime":p,"complete":True,"mode":"s3","package_version":"1.1","orientations":[1,2],"per_shape":data}
    class MemoryFile:
        def __init__(self,p):self.p=p
        def read_text(self):return json.dumps(doc(self.p))
    read.__globals__["Path"]=MemoryFile
    with redirect_stdout(io.StringIO()) as txt: outcome=read("full",primes)
    witness=txt.getvalue().splitlines()
    assert outcome is True and any(s.endswith("False") and "even-orientation" in s for s in witness)
    try:read("full",primes[:4])
    except ValueError as err:assert "insufficient coverage" in str(err)
    else:raise AssertionError("Insufficient centers accepted")
    # Exact integer check with 262 summands, object dtype to avoid machine word overflow.
    work=A.parent; archive=work.parent/"archive/Codex/I8-allorder/night-rank4"
    load=lambda p:json.loads(gzip.decompress(p.read_bytes()))
    ell=np.array([list(map(int,r["coeff"])) for r in load(archive/"morning-affine-tests.json.gz")["rows"]],dtype=object)
    b=np.array([[int(t) for t in r] for r in load(archive/"morning-fixed-matrix.json.gz")["n"]],dtype=object)
    prod=ell@b
    assert prod.shape==(42,419) and not np.any(prod)
    return dict(synthetic_primes=primes,full_pass=outcome,full_diagnostic=witness,four_primes_rejected=True,ellB_exact_zero_entries=int(prod.size))
if __name__=="__main__":print(json.dumps(test(),indent=2))
