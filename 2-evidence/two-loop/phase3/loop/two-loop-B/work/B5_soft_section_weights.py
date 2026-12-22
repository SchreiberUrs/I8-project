"""Use the hard label grading and the soft leg's engineering grading to bound soft vanishing."""
from fractions import Fraction as F
from B5_mixed_soft_plane import central
def run():
    for k in (1,2):
        nh=6-k
        possibilities=[]
        for p in range(min(9,nh)):
            sigma=k+F(3*p,2)
            for f in (0,1):
                for d in range(2,30):
                    mu=d-1+F(f,2)
                    if (sigma-mu).denominator!=1 or sigma>mu+2:continue
                    a=mu-F(p,2)+2-k
                    assert a>=3-k
                    if a==3-k:possibilities.append((p,d,f))
        print('soft spectator degree',k,'hard degree',nh,'minimum longitudinal order',3-k,'possible equality',possibilities)
        # Origin Y in the one-leg positive hard-degree table always has N ≥ 6.
        assert not any(8+3*a-j==nh for a in range(4) for j in (1,2))
    assert central(1,1)==[(0,0,6),(0,1,5)]
if __name__=='__main__':run()
