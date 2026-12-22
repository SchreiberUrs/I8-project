"""Return signatures on the 42 primitive centered covectors and their upper annihilator."""
import gzip,json
from neutral_pair_space import *

def pf(x,p):
    q=Q(x);return (q.numerator*pow(q.denominator,-1,p))%p
def main():
    for file,pin in hc.PINS.items():assert sha256(file.read_bytes()).hexdigest()==pin
    fix=hc.archive(hc.FIX,"compact-fixed-reference-tests.json")
    U=hc.archive(hc.DUAL,"d2-section-columns.json")["primitive_constraint_columns"]
    L=json.loads(gzip.decompress(hc.ZipFile(hc.FIX).read("morning-affine-tests.json.gz")))["rows"]
    for p in (1009,1013):
        l=np.asarray([[int(v)%p for v in t["coeff"]] for t in L],dtype=np.int64)
        u=np.asarray([[pf(q,p) for q in row] for row in U],dtype=np.int64)
        E=l@eval_rows(fix["fixtures"],p)%p
        rr=[]
        for i,j in combinations(range(6),2):
            a=np.column_stack([sum(c*E[:,k] for k,c in col.items())%p for col in columns(i,j)])
            rr.append((cov.rank(a,p),cov.rank(np.column_stack((u,a)),p)))
        print(p,"upper rank",cov.rank(u,p),"pair projected and with upper",rr,flush=True)
if __name__=="__main__":main()

