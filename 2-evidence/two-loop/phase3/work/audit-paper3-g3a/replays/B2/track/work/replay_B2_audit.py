"""Independent normalization audit, all computations over integers and fractions.

Pi, the Polchinski length, epsilon and hbar are formal symbols. The input archive
and the source files are read only. With --record the sole output is the fixed
certificate below this script's track-B work directory.
"""
from fractions import Fraction as F
from itertools import permutations
from pathlib import Path
from hashlib import sha256,file_digest
from io import BytesIO
from zipfile import ZipFile
import gzip,json,sys
import B2_charge_bridge as charges

WORK=Path(__file__).resolve().parent
TRACK=WORK.parent
PUBLIC=Path('I8')  # AUDIT PATCH: absolute path to public I8 (only change)
RECEIPT=WORK/"B2-certificate.json"
DEG=tuple(range(11))

def wedge(word):
    return charges.sign(word) if len(set(word))==len(word) else 0

def characteristic():
    # For the four-cycle the curvature endomorphism has two entries,
    # acting on L and L*, respectively. Sum closed walks in each trace.
    cycle=(1,2,3,0)
    edges=[{j:(i,1),i+5:(j+5,-1)} for i,j in enumerate(cycle)]
    def trace(order):
        ans=0
        for start in DEG:
            k=start
            coeff=1
            for i in reversed(order):
                if k not in edges[i]:
                    break
                k,sign=edges[i][k]
                coeff*=sign
            else:
                if k==start: ans+=coeff
        return ans
    exterior=tuple(k for i,j in enumerate(cycle) for k in (i,j+5))+(4,9,10)
    t4=sum(trace(s) for s in permutations(range(4)))
    t22=sum(trace(s[:2])*trace(s[2:]) for s in permutations(range(4)))
    return t4,t22,wedge(exterior),F(wedge(exterior),2**4)*(t4-F(t22,4))

def cubic_cs():
    ps=[{0:1},{1:1},{0:-1,1:-1}]
    cs=[(6,7,8),(5,2,3),(4,9,10)]
    terms=[]
    for i,j,k in permutations(range(3)):
        terms.append(sum(x*y*wedge(cs[i]+(a,)+cs[j]+(b,)+cs[k]) for a,x in ps[j].items() for b,y in ps[k].items()))
    assert terms==[1]*6
    return F(sum(terms),6)

def quartic():
    # Two scalar-type metric waves in a common transverse two-plane.
    # Pairing a vector dyad with another uses the ordinary 11D metric.
    p=[{0:1},{5:1,6:-1},{1:1},{0:-1,1:-1,5:-1,6:1}]
    v=[{2:1},{2:1},{7:2},{7:2}]
    def dot(x,y):
        return sum(t*y.get(charges.dual(i),0) for i,t in x.items())
    def diff(x,y):
        return {i:x.get(i,0)-y.get(i,0) for i in set(x)|set(y)}
    assert all(dot(x,x)==dot(x,y)==dot(y,y)==0 for x,y in zip(p,v))
    assert all(sum(x.get(j,0) for x in p)==0 for j in DEG)
    s,t,u=[2*dot(p[0],pi) for pi in p[1:]]
    # Evaluate each trace of A_i=p_i v_i^flat-v_i p_i^flat as closed dyad chains.
    def trace(ids):
        from itertools import product
        total=0
        for order in product((0,1),repeat=len(ids)):
            chains=[(p[i],v[i]) if not swap else (v[i],p[i]) for i,swap in zip(ids,order)]
            val=(-1)**sum(order)
            for j,(_,right) in enumerate(chains):
                val*=dot(right,chains[(j+1)%len(chains)][0])
            total+=val
        return total
    t8=8*sum(trace(seq) for seq in ((0,1,2,3),(0,2,1,3),(0,2,3,1)))
    t8-=2*sum(trace((0,i))*trace(tuple(j for j in (1,2,3) if j!=i)) for i in (1,2,3))
    K=F(24*t8*t8,192*16)
    # The transverse metric propagator is 2 and the tree elimination contributes -.
    cross=dot(diff(p[0],p[2]),diff(p[1],p[3]))
    residue=-F(dot(v[0],v[2])**2*dot(v[1],v[3])**2,32)*cross**2
    assert (s,t,u,t8,K,residue)==(2,0,-2,64,32,-8)
    return K,residue,residue/(K/(s*u))

def source():
    rel="2-evidence/order-three-code/certificates.zip"
    with ZipFile(PUBLIC/rel) as z:
        with ZipFile(BytesIO(z.read("certificates/order3-diagnostics/D2-audit.zip"))) as d:
            cuts=json.loads(d.read("d2-sewing-cuts.json"))
            eta=dict((int(j),int(x)) for j,x in json.loads(d.read("d2-all-upper.json"))["weights"])
        with ZipFile(BytesIO(z.read("certificates/order3-centered-separation/order3-centered-separation.zip"))) as sep:
            rows=json.loads(gzip.decompress(sep.read("morning-affine-tests.json.gz")))["rows"]
        with ZipFile(BytesIO(z.read("certificates/20261116T141606Z-seven-current.zip"))) as seven:
            unit_hash=sha256(seven.read("work/second-night/mixed_checks.py")).hexdigest()
    a=[sum(eta.get(row["row"],0)*row["coeff"][j] for row in rows) for j in range(262)]
    assert len(cuts)==262 and all(len(row)==8 for row in cuts)
    P=[sum(F(value) for spin in row for parity in spin for value in parity)/8 for row in cuts]
    A=sum(x*y for x,y in zip(a,P))
    assert A.denominator==1 and A<0
    digest=sha256(str(A).encode("ascii")).hexdigest()
    assert digest=="c406634df10698e96a124fabbbd43597836eec2ec05fb922325782b814a839b1"
    return dict(rows=len(a),spin_reads=len(cuts)*8,signed_value=str(A),sha256=digest,unit_generator_sha256=unit_hash)

def dimensions():
    # Value represented by coefficient times pi^p lP^l, hbar=1. Fractional
    # powers in GPW are verified by cubing a positive monomial.
    def power(m,n):
        c,p,l=m
        return c**n,p*n,l*n
    def mul(*args):
        c,p,l=F(1),0,0
        for x,y,z in args:
            c*=x;p+=y;l+=z
        return c,p,l
    pi=(F(1),1,0)
    two_pi=(F(2),1,0)
    four_pi=(F(4),1,0)
    ksq=mul((F(1,2),0,9),power(two_pi,8))
    # ell11^9=2 k11^2/(2 pi)^5.
    cp9=mul((2,0,0),ksq,power(two_pi,-5))
    cp6=(F(4),2,6)
    assert power(cp6,3)==power(cp9,2)
    alpha=mul(cp6,(F(1,384),0,0))
    gp_a=(F(1,18432),2,6)
    denom=mul(power(two_pi,4),(3**2*2**13,0,0))
    assert power(gp_a,3)==mul(power(mul(four_pi,ksq),2),power(denom,-3))
    char=mul((F(3**2*2**13,192),0,0),gp_a)
    assert mul(gp_a,(192,0,0))==alpha and char==mul(alpha,(2,0,0))
    pole_core=mul(pi,power(four_pi,-11),(F(1,48*5791500),0,0))
    raw=mul(power(ksq,3),pole_core)
    relative=mul(power(ksq,2),pole_core)
    assert raw==(F(1,555984000),14,27)
    assert relative==(F(1,71165952000),6,18)
    return alpha,char,ksq,raw,relative,power(alpha,3)

def main():
    if not __debug__:
        raise RuntimeError("Use enabled assertions.")
    cc=charges.bridges()
    tx=characteristic()
    assert tx==(8,0,-1,F(-1,2))
    K,res,t0=quartic()
    g=cubic_cs()/cc["cs"]
    assert g*cc["einstein"]==F(-1,2)
    k=tx[-1]/cc["quintic"]
    lambda_char=F(192*192,3**2*2**13)
    sigma=k/lambda_char
    edge,reverse,anticom=cc["edge"]
    xi=edge*anticom/2
    mu=xi*(sigma*t0)**3/g
    assert (k,g,lambda_char,sigma,xi,mu)==(F(1,4),F(-1,8),F(1,2),F(1,2),2,-2)
    # Rescale K4 by 16: both t0 and lambda fall by 16; the physical multiplier is identical.
    assert xi*((k/(lambda_char/16))*(t0/16))**3/g==mu
    alpha,ch,ksq,raw,rel,cube=dimensions()
    target=(-mu*cube[0],cube[1],cube[2])
    target_over_residue=target[0]/rel[0]
    assert target==(F(1,442368),6,18) and target_over_residue==160875
    einstein_units=target[0]/ksq[0]**2
    assert einstein_units==F(1,7247757312)
    inputs=["2-evidence/order-three-code/certificates.zip","2-evidence/two-loop/gateA/GATE-A2.md",
            "2-evidence/two-loop/gateA/GATE-A.md","1-papers/src/order-three/component.tex",
            "1-papers/src/order-three/sewing.tex","1-papers/src/order-two/appendices/first-order.tex"]
    def h(p):
        with p.open("rb") as f: return file_digest(f,"sha256").hexdigest()
    cert=dict(charges=cc,characteristic=tx,cubic_cs=cubic_cs(),metric_four=[K,res,t0],
        g0=g,k_per_characteristic=k,lambda_per_characteristic=lambda_char,sigma=sigma,xi=xi,mu=mu,source=source(),
        monomial_convention="(rational coefficient, power of pi, power of Polchinski lP); hbar=1; omit 1/epsilon in raw and relative pole",
        alpha=alpha,physical_characteristic=ch,kappa11_squared=ksq,H_raw_residue=raw,H_relative_residue=rel,
        cancellation_target=target,target_over_relative_pole=target_over_residue,hbar2_kappa11_four_over_pi10=einstein_units,
        release_sha256={n:h(PUBLIC/n) for n in inputs},instruction_sha256=h(TRACK/"inbox/INSTR-B-0002.md"),
        script_sha256={n:h(WORK/n) for n in ("replay_B2.py","B2_charge_bridge.py")},
        papers_sha256={
          "https://arxiv.org/pdf/1804.00949v3":"fc8659fbfafaf47438287c66227b36d3aeb724dd27b486e9148d5c2c0f91b6a2",
          "https://arxiv.org/pdf/1412.5073v1":"cf7fa2dbb6b83d676f015c8febef59253b3f3f6aabb39f42298d72e05e31cee9",
          "https://arxiv.org/pdf/1606.08171v2":"966b5b5b0be92a69d51e44cefa18876c2ce56adb7e3242aef42f213756e9ef16",
          "https://arxiv.org/pdf/hep-th/9802162":"33ce05e674af3264599514a2e835b4e502a64e1d5512133be67c6610c89f887c"})
    encoded=json.dumps(cert,default=str,indent=2)+"\n"
    if sys.argv[1:]==["--record"]:
        if any((r/c).exists() for r in (TRACK,TRACK.parent) for c in ("STOP","PAUSE")):
            raise RuntimeError("Control file present.")
        RECEIPT.write_text(encoded,encoding="utf-8")
    elif sys.argv[1:]:
        raise SystemExit("Use no arguments to check or --record to save the receipt.")
    assert json.loads(RECEIPT.read_bytes())==json.loads(encoded)
    print("PASS: mu=-2, cancellation=pi^6*lP^18*A/442368, normalized loop target=160875*A.")

if __name__=="__main__":
    main()
