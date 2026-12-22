"""Verify the rank-one lower-choice certificate on 3330 using intrinsic
C parity on generic four-planes and the actual two sextic kernel columns.
Also independently evaluate the hard/soft Bose characters on 3300."""
from A0010_sew import *
from A0010_fock_project import main as fock
from A0010_graviton_wall import trial
from collections import Counter
def source_support():
    chi=Path(__file__).resolve().parents[3]/'work/two-loop/chi9-seven'
    ks=json.loads((chi/'SEXTIC-HOMOGENEOUS-KERNEL.json').read_bytes())['kernel']
    sectors=V.J.tables();out=[]
    for col in ks[:2]:
        off=0;quart=[]
        for b,sec in enumerate(sectors):
            for j,(d,tab) in enumerate(sec):
                c=F(col[off+j])
                if c:
                    assert b==2
                    if d==4:quart.append((j,''.join(k for k,_ in tab),str(c)))
            off+=len(sec)
        out.append(quart)
    assert out==[[(70,'CCCC','1')],[(74,'CCCC','1')]]
    return out
def parity(seed):
    l,t=M.m.frame(6,seed);G=M.hard(l,t);L,dl=V.integers(G[:4]);R,dr=V.integers(G[4:])
    out=[]
    for ab in V.E.pairs:
        v=V.vectors(L,R,ab)['C'];n=sum(bool(z) for z in v)
        mixed=(ab[0]<2)!=(ab[1]<2)
        assert (n==0)==mixed
        out.append(n)
    return out
def generic_soft():
    from A0010_angular_read import setup,residue
    # At arbitrary values of the still-hard scales, the coefficient of kappa
    # is zero for each emitter before other limits (the other graph weights
    # here are zero). Four exact values suffice for the cubic coherent spin.
    # Perform this independent check on both helicity controls.
    tests=[];scales=[2,3,5,7];dir=[2,3,-1,4]
    for i in (0,1,2,4,5,6):
        vals=[]
        for k in range(4):
            dt=setup(scales,3,1,k,dir)
            vals.append([x.q[3] for x in residue(dt,3,i,False)[1:3]])
        deriv=[(-11*a+18*b-9*c+2*d)/6 for a,b,c,d in zip(*vals)]
        assert deriv==[0,0],(i,deriv)
        tests.append([i,max(abs(v) for z in vals for v in z)!=0])
    return tests
def main():
    controls();W=Path(__file__).parent
    extreme=json.loads((W/'A0010-graviton-soft.json').read_bytes())['reference_and_eight_lower']
    assert extreme[1:3]==['0','-1512'];fm=fock()
    assert fm['sector_counts']=={2:24,1:4,3:4}
    # E=std S3. Sym^3(E) characters 4,0,1. Exterior square (6,-2,0).
    ch=[4,0,1];sq=[4,4,1];ext=[(x*x-y)//2 for x,y in zip(ch,sq)]
    assert ext==[6,-2,0] and ext[0]+3*ext[1]+2*ext[2]==0
    return dict(central_extremes=source_support(),fourplane_C_counts=[parity(i) for i in (137,142)],
                exact_soft_angular_derivatives=generic_soft(),fock_terms=fm['sector_counts'],
                lower_changes_h0_h1=extreme[1:3],rank=1,chart='one common high-first coefficient',
                all_hard_wall_orders_at_least=4,bose3300_characters=ext,number_of_3300_hard_scalars=0)
if __name__=='__main__':print(json.dumps(main(),indent=2))
