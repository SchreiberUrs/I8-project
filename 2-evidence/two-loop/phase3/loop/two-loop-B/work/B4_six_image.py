"""Lower-rank certificates on genuine five-plane polynomial counterterms.

The half-turn on the raw 16-mode residual spinor is a signed permutation.
We interpolate reflected angular reads from the archived determining rows.
"""
from functools import cache
from itertools import combinations
from B4_six_three_plane import ROOT,P,I,sys,json,np,M
import five_angular_fibre as E
import five_angular_frames as K
import five_odd_jet as O

def halfturn(mask):
    phase=1
    for r in (0,1):
        for i,j,c in [(0,1,1),(1,0,-1),(2,3,1),(3,2,-1)]:
            a,b=4*i+r,4*j+r+2
            if bool(mask>>a&1)==bool(mask>>b&1):
                lo,hi=sorted((a,b));inter=(1<<hi)-(1<<(lo+1))
                phase=phase*I*c*(-1)**((mask&inter).bit_count()+(a>b))%P
                mask^=(1<<a)|(1<<b)
    return mask,phase

def angular():
    op=np.load(ROOT/f'five-angular-fibre-{P}.npz')
    data=[];pos=0
    for b,n in enumerate([1,35,105,35,1]):
        v,w,inv=E.point_basis(b,n,P)
        idx,val=E.fock(b,v,P)
        data.append((pos,n,{m:(z.astype(np.int64)@inv)%P for m,z in zip(idx,val)}));pos+=n
    @cache
    def raw(mask):
        out=np.zeros(177,dtype=np.int64)
        for r,n,rec in data:
            if mask in rec:out[r:r+n]=rec[mask];break
        return out
    @cache
    def broken(mask):
        out=np.zeros(177,dtype=np.int64)
        for r in (0,1):
            for i,j,c in [(0,1,1),(1,0,-1),(2,3,1),(3,2,-1)]:
                a,b=4*i+r,4*j+r+2
                if bool(mask>>a&1)!=bool(mask>>b&1):continue
                lo,hi=sorted((a,b));inter=(1<<hi)-(1<<(lo+1))
                s=c*(-1)**((mask&inter).bit_count()+(a>b))
                out+=s*raw(mask^(1<<a)^(1<<b))
        return out%P
    orig=op['D0'];new=[]
    for r,row in zip(op['r0'],orig):
        m=int(r);k,phase=halfturn(m)
        assert int(halfturn(k)[1])*phase%P==1
        assert np.array_equal(row,broken(m))
        # Input k contributes the sign of k -> m.
        new.append((row+halfturn(k)[1]*broken(k))%P)
    return op,orig,np.stack(new)

def main():
    op,orig,even=angular()
    _,cs,_=M.rr(orig,P)
    H=even[:,cs]@K.inverse(orig[:,cs],P)%P
    assert np.array_equal(H@orig%P,even)
    A=np.load(ROOT/'five-complete-matrix-1009-0-210.npy')[:,:139]
    mats=[H@a%P for a in np.split(A,len(A)//len(H))]
    r,c,s=M.rr(np.vstack(mats),P)
    print('even boundary lower rank',len(c),'rows',len(A),flush=True)
    assert len(c)==83
    L,R=K.at(K.init(210,P),0,P)
    t,z,m=O.pieces(L,R,P);v=O.odd(t,z,m,op['q2'],P)
    q=op['D1'][:,36:141]@v%P
    first=int(np.flatnonzero(q)[0])
    print('first jet',int(op['r1'][first]),int(q[first]),flush=True)
    assert (int(op['r1'][first]),int(q[first]))==(222,2)
    q3=op['D2'][:,36:141]@v%P
    row=int(np.flatnonzero(q3)[0])
    assert (int(op['r2'][row]),int(q3[row]))==(5321,293)
    print('degree-three projector',int(op['r2'][row]),int(q3[row]),flush=True)
    return c,s
if __name__=='__main__':main()
