"""Replay FOLLOWUP-003 in the private work tree (standard library, no public inputs).
Run with nice -n 19 python3 -B check_ghost_background_l.py from link-term.
"""
import hashlib
import os
import sys
from fractions import Fraction as F
from pathlib import Path
from types import SimpleNamespace
from itertools import permutations

here = Path(__file__).resolve().parent
work = here.parent
os.sched_setaffinity(0, {min(os.sched_getaffinity(0))})
assert os.getpriority(os.PRIO_PROCESS,0) == 19
sys.dont_write_bytecode = True
assert sorted(p.name for p in (here/"inbox").iterdir() if p.name == "STOP") == []

def load_symbol():
    pi = work/"twisted"/"pi0"
    source = pi/"insertion_map.py"
    gate = work/"two-loop"/"gateA"
    line = "GATE=ROOT.parents[2].parent/'I8'/'2-evidence'/'two-loop'/'gateA'"
    content = source.read_text(encoding="utf-8-sig")
    assert content.count(line) == 1
    namespace = {"__file__":str(source), "__name__":"private_pi0_symbol"}
    sys.path.insert(0,str(pi))
    exec(compile(content.replace(line, "GATE=Path("+repr(str(gate))+")"),
                 str(source),"exec"), namespace)
    for path in (source,pi/"theta_signs.py",gate/"A2-clifford-lab.py"):
        print("input",path.relative_to(work),hashlib.sha256(path.read_bytes()).hexdigest())
    return SimpleNamespace(**namespace)

def chart_degree(block):
    is_dual = block.startswith("K")
    base = block[1:] if is_dual else block
    g = {"H":0,"C":0,"P":0,"x":1,"c2":1,"u":1,"c1":2,"c0":3}[base]
    chart = int(base in ("u","P"))
    return -1-g+chart if is_dual else g-chart

def component_test(M):
    # Build the off-base differential by term origin, not ghost-number interpolation.
    # Its dependence on chi=lambda**2 is D0 + chi*D2. Algebraic fermion rows,
    # their transpose and the rescaled RS Hessian carry chi. Derivative gauge laws
    # and the open-algebra KP->P block have unit coefficient in this chart.
    p = {0:1, 2:-2, 5:1, 8:-1, 10:2}
    counts = [0,0]
    columns = M.basis()
    for field,index in columns+ [("K"+f,i) for f,i in columns]:
        single = {(field,index):1}
        full = M.differential(p,single)
        rs = M.kinetic(p,single) if field=="P" else {}
        degree2 = M.plus((1,M.algebraic(single)),(1,M.dual_block(None,single)),(1,rs))
        for out in set(full)|set(degree2):
            exponent = 1+chart_degree(out[0])-chart_degree(field)
            a,b = full.get(out,0),degree2.get(out,0)
            assert a and exponent in (0,2) and b==(a if exponent==2 else 0),(out,field)
            counts[exponent//2] += 1
    assert all(counts)
    print("graded full-symbol columns",2*len(columns),"nonzero entries at weights 0,2",counts)

def lift_test(M):
    # Rebuild the descent from its actual zero-spectator lifts and first symbol
    # derivatives at one non-base background. No interpolation in the output.
    lam = F(2)
    chi = lam**2
    h, k = {0:1,1:-1}, {5:1,10:-2}
    original_bottom, original_kinetic = M.bottom, M.kinetic
    def bottom_at(tag,h,value):
        result = original_bottom(tag,h,value)
        for key in result:
            f = key[0]
            if (tag=="m" and f=="P") or (tag=="g" and f in ("C","u")):
                result[key] /= chi
        return result
    def kinetic_at(p,st,a=None):
        return {key:(chi if key[0]=="KP" else 1)*v
                for key,v in original_kinetic(p,st,a).items()}
    packets = [(tag,value,mask) for tag,value in
               (("m",{0:1,3:1}),("g",{3:1}),("b",1),("n",1))
               for mask in (0,1,2,3,9,15,32,48,57,63)]
    def evaluate():
        return [M.include(tag,h,val,mask,k) for tag,val,mask in packets]
    base = evaluate()
    glob = M.include.__globals__
    glob.update(bottom=bottom_at,kinetic=kinetic_at)
    try:
        moved = evaluate()
    finally:
        glob.update(bottom=original_bottom,kinetic=original_kinetic)
    dims = {"m":1,"g":2,"b":3,"n":0}
    hits = 0
    for (tag,val,mask),old,new in zip(packets,base,moved):
        assert old.keys()==new.keys()
        for key,coeff in old.items():
            expected = lam**(mask.bit_count()-dims[tag]+chart_degree(key[0]))*coeff
            assert new[key]==expected,(tag,mask,key)
            hits += 1
    print("descendant packets",len(packets),"nonzero coordinates",hits)

def translations(lab):
    neg = [{31:1}] + [lab.eps_contract(i) for i in range(5)]
    def component(p,spin,omit):
        axes = [i for i in range(5) if i!=omit][:3]
        mask = sum(1<<i for i in axes)
        wave = (0,({}, {mask:1}))
        q = lambda s,w: lab.charge(p,s,w)
        return sum(a[1][1].get(mask,0) for a in (q({0:1},q(spin,wave)),
                                                    q(spin,q({0:1},wave))))
    bare=[]
    for spin in neg:
        assert all(component({i:1},spin,i)==0 for i in range(5))
        row=[component({5+i:1},spin,i) for i in range(5)]
        row.append(component({10:1,0:1,5:-F(1,2)},spin,0)+F(row[0],2))
        bare.append(row)
    assert bare==[[0,0,0,0,0,-F(1,4)]]+[
        [F(i==j,4) for j in range(6)] for i in range(5)]
    return bare

def read_volume(bare,r2):
    top={63:F(1)}
    for row in reversed(bare):
        out={}
        for mask,coeff in top.items():
            for i,speed in enumerate(row):
                if mask & (1<<i):
                    key=mask^(1<<i)
                    out[key]=out.get(key,0)+coeff*r2*speed*(-1)**((mask&((1<<i)-1)).bit_count())
        top=out
    return top[0]

def ledger(chi,bare,seed=F(1)):
    # First solve the two physical closure equations. The even top has unit
    # 3-form; the odd top carries 2r. Use s=+1 and a transverse unit ghost.
    r2=-2*chi
    C=-16/r2
    s_gamma=-1/C
    r_times_psi=F(-4)
    s_mu=1/r_times_psi
    v=read_volume(bare,r2)
    assert isinstance(v,F)
    # Per component ghost, mu-1, gamma-2 bosons are fixed while the two
    # midpoint spinors each carry r. The mixed BF cubic has weight 2.
    W=-chi*s_mu*s_gamma/4
    G=-chi*s_mu**2*s_gamma/4
    U=s_gamma**3
    K=-8*seed*s_mu**4*s_gamma
    b=K*W**2/G**3
    eff=G**3*U/W**6
    tree=K**3*U**4/(W*G**5)
    loop=(-G)**7*U**5/W**13
    assert -tree/loop==b**3/eff
    return (v,s_mu,s_gamma,W,G,U,K,b,eff,tree,loop,-tree/loop)

def measure_and_target():
    # Strip the common i and pi from the single-plane Gaussian integral:
    # du wedge dz has coefficient i a^2/T; the area is 2 pi T/a^2.
    for a2 in (F(1,2),F(1),F(9,2)):
        for T in (F(1,3),F(2),F(5,4)):
            assert (a2/T)*(2*T/a2)==2
    assert (-1)**(5*4//2)==1 and 2*F(1,2)==1
    # In units hbar_phys^2 kappa^4 / pi^10, input is alpha^3.
    # Factors of pi, hbar and kappa cancel in the displayed target.
    alpha3=F(1,2**29 * 27)
    joint=F(1,2**10*3**5)
    phys=-joint
    return (-(2**9)*8*alpha3)/(4*phys)

def main():
    M=load_symbol()
    component_test(M)
    lift_test(M)
    bare=translations(M.lab)
    ref=ledger(F(1),bare)
    assert ref[:9]==(F(-1,64),F(-1,4),F(-1,8),F(-1,128),F(1,512),
                     F(-1,512),F(1,256),F(32),F(-64))
    # chi=lambda^2; chi=-1 corresponds to lambda=i, chi=-1/2 to r'=+1.
    powers=(6,0,1,2,2,3,1,-1,-3,3,3,0)
    for chi in (F(4),F(1,9),F(-1),F(-1,2)):
        values=ledger(chi,bare)
        assert all(v==a*chi**n for v,a,n in zip(values,ref,powers))
        v,s,t,W,G,U,K,*_=values
        stripped=(K/v)**3*(W/v)**12/((G/v)**12*(U/v))
        assert stripped*v**2==values[-1]
        print("chi",chi,"v",v,"C/C0",values[-3]/ref[-3],
              "L/L0",values[-2]/ref[-2],"ratio/ratio0",values[-1]/ref[-1])
    print("Gaussian measure checks passed; independently assembled conditional target",measure_and_target())

if __name__ == "__main__":
    main()
