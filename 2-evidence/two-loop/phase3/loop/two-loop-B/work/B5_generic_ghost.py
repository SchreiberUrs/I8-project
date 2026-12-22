"""Exact total-degree bookkeeping at the eleven-dimensional generic nilpotent ghost."""
from itertools import product
def rows(t=12):
    out=[]
    for p,f,r,central in product(range(3),range(8),range(21),(0,1)):
        if f==0 and r:continue
        i=t+p+4-f-2*r
        if not (0<=i-central<=14):continue
        b=t-2*p+r+central
        if b>2*(7-f) or b<0:continue
        # Only one of the 15 Heisenberg generators has central boost two.
        out.append((p,f,r,i,central,b))
    return out
def main():
    res=rows()
    # q on independent legs, then the two total momenta, then stabilizer CE.
    for p,f,r,i,central,b in res:
        if f==1:
            # m^3/(labels): its regular two-plane Koszul resolution is 3-linear.
            assert r>0
        elif f==2:
            assert p==2 and r in (1,2)
            if r==1:
                # The dual exterior algebra of 14 copies of the SL2 doublet
                # components has max spin-degree min(k,14-k).
                # At fixed K-boost its Sym5 K piece has at most 10-b Y factors.
                assert 2*5-b+min(i-central,14-i+central)<7
        else:raise AssertionError((p,f,r,i,central,b))
    return res
if __name__=='__main__':print(main())
