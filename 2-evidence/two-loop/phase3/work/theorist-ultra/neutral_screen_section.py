"""Check the common section of the neutral CJS flux maps and the explicit charged gauge transition."""
from fractions import Fraction as F
from pathlib import Path
from hashlib import sha256
import json,sys
import prime_longitudinal_sew as b
import hard_raw_line as raw
phys=b.phys
HERE=Path(__file__).resolve().parent

def neutral(hvec,avec,pR):
    h=tuple(map(F,hvec))+(F(0),)*6
    L=tuple(a-x for a,x in zip(pR,h))
    ff=phys.s.derivative(h,phys.hc.form(hvec,avec),1)
    counts=[0,0,0]
    for odd,base in phys.basis():
        if odd:
            rawin=phys.move(base,pR,1,True)
            rawout=phys.move(phys.s.spin(rawin,ff,L),L,-1,True)
            assert rawout==phys.screen(rawout,True)
        else:
            lifted=phys.s.add((1,base),(-base.get(phys.B.sym(10,10),0)/F(2),{b.D:1}))
            rawin=phys.move(lifted,pR,1,False)
            rawout=phys.move(phys.s.bos(rawin,ff,L,pR),L,-1,False)
            screen=phys.screen(rawout,False)
            assert rawout==phys.s.add((1,screen),(-screen.get(phys.B.sym(10,10),0)/F(2),{b.D:1}))
            counts[2]+=b.D in rawout
        counts[int(odd)]+=1
    assert not phys.s.bos(phys.move({b.D:F(1)},pR,1,False),ff,L,pR)
    return counts

def exact_leak(psi,C):
    tr=phys.s.add(*((1,b.gm(i,b.spin(psi,i))) for i in b.E))
    axial=b.proj(b.spin(psi,9))
    if C==b.D:return phys.s.add((-F(1,4),b.gm(4,tr)),(F(1,2),axial))
    if C<0:return {}
    I=phys.B.items(C)
    inner=phys.s.add(*((1,phys.ct.gamma(dict(phys.B.interior(i,I)),b.spin(psi,i))) for i in b.E))
    return phys.s.add((F(1,6),b.gm(4,inner)),(-F(1,12),b.gm(4,phys.ct.gamma({C:1},tr))),
                      (F(1,2),phys.ct.gamma({C:1},axial)))

def exact_all():
    p=((4,1),);B=phys.B
    # A traceless diagonal combination removes the scalar trace which is outside the physical screen.
    basis=[z for odd,z in phys.basis() if not odd]+[{b.D:F(1)}]
    checks=live=0
    for u in range(11):
        for m in range(32):
            if (HERE/'STOP').exists():raise SystemExit('STOP')
            psi={32*u+m:F(1)}
            sm={(j,c) for j,c in psi.items()}
            for z in basis:
                J=raw.lin(z,p,lambda a,k:raw.mcol(tuple(sm),a,k,False))
                Z=raw.lin(J,p,raw.r.prop)
                a={k%32:F(c,324) for k,c in Z.items() if k//32==4}
                e=phys.s.add(*((x,exact_leak(psi,k)) for k,x in z.items()))
                assert a==e
                checks+=1;live+=bool(e)
    return checks,live

def main():
    first=neutral((1,0,0,0,0),(0,1,0,0,0),b.REF)
    # Common frame rotation with tangent and physical-normal components, at p_R.h=0.
    p=tuple(map(F,(1,1,2,0,2,0,1,0,0,-F(3,4),1)))
    second=neutral((1,0,0,0,0),(0,1,0,0,0),p)
    check,live=exact_all()
    obj=dict(neutral_base=first,neutral_rotated=second,charged_gauge_checks=check,charged_nonzero=live,
             sha256={f.name:sha256(f.read_bytes()).hexdigest() for f in (Path(__file__),HERE/'prime_longitudinal_sew.py',
                     HERE/'passive_flux.py',HERE/'hard_raw_line.py')})
    print(json.dumps(obj,indent=2))
    if '--save' in sys.argv:
        (HERE/'neutral-screen-section.json').write_text(json.dumps(obj,indent=2)+'\n',encoding='ascii')
if __name__=='__main__':main()
