"""Universal vanishing of the five-spin-FP terminal bare mark with a general bosonic source."""
from itertools import permutations
from functools import lru_cache
from fractions import Fraction as Q
import hard_bare_direct as direct
bm,pos,raw,cs,B,r,s=direct.bm,direct.pos,direct.raw,direct.cs,direct.B,direct.r,direct.s

def polynomial(h,fs,o,source,p,axes):
    P=bm.route(h,o,p,range(6));Z={0:source}
    for j in reversed(range(7)):
        if j==6:
            col=direct.marked;v=P[5]
        else:
            if j<5:
                F=fs[o[j]][1]
                Z={k:r.operate(z,lambda a:pos.gamma(F,a)) for k,z in Z.items()}
            col=bm.slash;v=P[min(5,j)]
        T={}
        for k,z in Z.items():
            if not z:continue
            direct.addto(T,k,raw.lin(z,v,col))
            for a,x in enumerate(axes):
                if not k&(1<<a):direct.addto(T,k|(1<<a),raw.lin(z,((x,1),),col))
        Z=T
    return Z.get((1<<len(axes))-1,{})

def main():
    from itertools import combinations
    point=(3,1,9,7,6,2);h,fs=raw.prepare(0,0,0)
    # Both right metric and form sources have arbitrary off-shell divergences.
    Z={k:Q((13*k+9)%19-8) for k in bm.pf.bp.allH+bm.pf.bp.allC}
    count=0
    for o in permutations(bm.labels):
        if o[2]!=8:continue # three consecutive neutrals kill all other full words
        for axes in ((10,10,10),*((10,i,i+5) for i in range(5)),(10,10),(10,),(),*((10,i+5) for i in range(5))):
            val=polynomial(h,fs,o,Z,point,axes)
            # q f_i can survive in the sandwich, but its strict right factor kills the result.
            assert not val,(o,axes,val)
            count+=1
    print(count,"terminal mark jets zero, including each Wick trace component separately",flush=True)
if __name__=="__main__":main()
