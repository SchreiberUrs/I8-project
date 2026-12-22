"""Independent rational bookkeeping for the compact-string tree-compatibility implication."""
from fractions import Fraction as Q
from pathlib import Path
import hashlib, json


W=Path(__file__).resolve().parent
M=W.parents[2]/"work"


def admissible_sums(maximum):
    # Fixed two-derivative data. At or below 18 the analytic local body
    # interactions of pure compact IIA are even; physical weights 2,4,8 are absent.
    units=[6,10,12,14,16,18]
    out=[[]]
    for p in units:
        for seq in list(out):
            for j in range(1,(maximum-sum(seq))//p+1):
                out.append(seq+[p]*j)
    return out


def census():
    out={}
    for target in [6,8,12,18]:
        out[target]={}
        for loops in range(target//7+1):
            r=target-7*loops
            out[target][loops]=[p for p in admissible_sums(target) if sum(p)==r]
    # At w=8 the homogeneous absence is needed only after ruling out soft terms.
    assert out[18]=={0:[[6,6,6],[6,12],[18]],1:[],2:[]}
    assert out[6]=={0:[[6]]} and out[12]=={0:[[6,6],[12]],1:[]}
    return out


def powers():
    table=[]
    for g in (1,2,3):
        for w in (6,12):
            bounds=[]
            for loops in range(1,g+1):
                hard_genus=g-loops
                least=6 if hard_genus else 0
                threshold=8*loops+least
                bounds.append(w-threshold)
            table.append(dict(genus=g,weight=w,max_exponent_R=max(bounds),by_soft_loops=bounds))
    assert [r["max_exponent_R"] for r in table]==[-2,4,-8,-2,-8,-2]
    return table


def quartics():
    # Units eta^9 q^3 pi^6. Tree R4 still has an extra zeta(3).
    z2,z6=Q(1,6),Q(1,945)
    a61=4*z2
    a122=Q(24,5)*z2*z2
    a60=Q(2)
    a123=Q(4,9)*z6
    assert a122/a61**2==Q(3,10)
    assert (a60*a123)/(a61*a122)==Q(2,189)
    return dict(normalized_primary=str(a61*a122),normalized_secondary_before_zeta3=str(a60*a123),
                coupling_ratio=str(a122/a61**2),interference_ratio=str(a60*a123/(a61*a122)))


def run():
    p=W/"B9-string-projection.json"
    sources=[Path(__file__),W/"B9-ordinary-return.json",
             M/"six-particle-check"/"SIX-PARTICLE-CHECK.md",
             M/"six-particle-check"/"FOLLOWUP-NORMALIZATION.md",
             M/"six-particle-check"/"source-hashes.json"]
    data=dict(soft_census=census(),finite_size_counting=powers(),quartic_units=quartics(),
              inputs={f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in sources})
    p.write_text(json.dumps(data,separators=(",",":"))+"\n",encoding="utf-8")
    print(data["quartic_units"],hashlib.sha256(p.read_bytes()).hexdigest())


if __name__=="__main__":
    run()
