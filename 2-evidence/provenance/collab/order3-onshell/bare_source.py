"""Construct and verify one rational combination of marked positive words giving the bare 262-row source."""
from marked_image import C,HERE,Z,Q,read,P
from literal_654 import load_gz
import json
import gzip
def main():
    H=load_gz("marked-parents.json.gz")["rows"]
    R=Z(load_gz("marked-parent-graph-rows.json.gz"))
    cert=json.loads((HERE/"marked-holdout.json").read_bytes())["marked_only_binary_minor"]
    cols=cert["cols"]
    B=Z([[row[j//9][j%9] for j in cols] for row in H])
    # The common -1/8 converts spin units to the scalar graph coordinates.
    x=Q(R).solve(Q(B),algorithm="dixon")
    num,den=x.numer_denom();assert R*num==B*int(den)
    raw=read(C/"certificates/order3-centered-separation/order3-centered-separation.zip","local-data.json.gz")
    G=Z(raw["binary"])
    source=json.loads((C/"certificates/order3-diagnostics/ordinary-transfer/d9-mixed-result.json").read_bytes())
    target=Q([[str(q)] for q in source["physical_rows"]])
    assert target==Q(G)*Q([[q] for q in raw["particular"]])
    image=G*num
    coeff=Q(image).solve(-8*int(den)*target,algorithm="dixon")
    assert Q(image)*coeff==-8*int(den)*target
    n,d=coeff.numer_denom()
    result=dict(cols=cols,word_role_index="column=9*word+role",nums=list(map(str,n.entries())),den=str(d),
                nonzero=sum(bool(v) for v in n.entries()),rows=int(G.nrows()),minor_mod1009=cert["det"])
    with gzip.open(HERE/"bare-source-witness.json.gz","wt") as f:json.dump(result,f,separators=(",",":"))
    print("exact directed charged-root source witness:",result["nonzero"],"columns and",G.nrows(),"equalities; common denominator digits",len(str(d)))
if __name__=="__main__":main()

