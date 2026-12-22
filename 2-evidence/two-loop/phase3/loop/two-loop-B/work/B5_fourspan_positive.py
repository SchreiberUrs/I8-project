"""Local four-span test of the forbidden first derivative with unrestricted low harmonics."""
from pathlib import Path
import sys
from fractions import Fraction as F
from B5_sixplane_11_sizes import ARCH
sys.path.insert(0,str(ARCH))
import seven_gram_first_rotation as S
import seven_hidden_jet_rotation as R
from seven_first_angular_coordinates import elementary

def casimir(z,n):
    ans={m:-F(n*n,4)*x for m,x in z.items()}
    for a in range(4):
        for b in range(4):
            for m,x in elementary(elementary(z,a,b),b,a).items():R.add(ans,m,x)
    return {m:x for m,x in ans.items() if x}

def projection(z,degree,a):
    low=0 if degree%4==0 else 1
    # At exterior degree n the largest symmetric traceless SU4 harmonic is floor(min(n,24-n)/2).
    for h in range(low,min(degree,24-degree)//2+1,2):
        if h==a:continue
        nz=casimir(z,degree)
        for m,x in z.items():R.add(nz,m,-h*(h+4)*x)
        z={m:x/F(a*(a+4)-h*(h+4)) for m,x in nz.items()}
    return z

def broken(z):
    raw=R.broken();result=R.wedge(raw,z)
    for mask,c in raw.items():
        for m,x in z.items():
            if m&mask==mask:R.add(result,m^mask,R.sg(mask,m^mask)*x*c)
    return result

def main():
    z6=S.highest(6,1)[0][0]
    z10=S.highest(10,2)[0]
    v10=projection(z10[1],10,3)
    assert v10 and projection(v10,10,3)==v10
    for lab in [[(0,1),(1,-1),(2,-1)],[(2,-1),(0,1),(1,1)]]:
        cols=[]
        for col in [z6,v10]:
            z=broken(S.S.change(col,lab))
            cols.append(projection({m:x for m,x in z.items() if m.bit_count()==8},8,4))
        print('first angular-four projection', lab, [len(c) for c in cols], flush=True)
        assert all(not c for c in cols)
if __name__=='__main__':main()
