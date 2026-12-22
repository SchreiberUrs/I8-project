"""SO2-compatibility of the raw hook fibre tensor: at output flavour weight (k+3,k+3,k,k),
X = [wedge Q01 + iota Q23] Phi   (= E.higher on the angular-two-weight inputs)
Y = [wedge Q23 + iota Q01] Phi   (inputs at angular-four flavour weights)
A real SO2 generator B_alpha with alpha = e01 + lam*e23 annihilates Phi at this output weight iff X + lam*Y = 0."""
import sys, json, numpy as np
import n9_hook_rotation as HR, n9_fibre as F, n9_high_angular_lib as HA
import B5_fourspan_extreme as E
P=HR.P
def sign(m,j): return 1-2*((m&((1<<j)-1)).bit_count()%2)
def op(v, wf, cf):
    """wedge by sum_r (e_{r,wf0} e_{r+3,wf1} - e_{r,wf1} e_{r+3,wf0}) + contraction of (cf0,cf1) pairs; mirrors E.higher"""
    out={}
    for m,c in v.items():
        for r in range(3):
            for a,b,s in ((0,1,1),(1,0,-1)):
                i=4*r+wf[a]; j=4*(r+3)+wf[b]
                if not((m>>i)&1 or (m>>j)&1):
                    k=m|(1<<j); E.add(out,k|(1<<i),c*s*sign(m,j)*sign(k,i))
                i=4*r+cf[a]; j=4*(r+3)+cf[b]
                if (m>>i)&1 and (m>>j)&1:
                    k=m^(1<<i); E.add(out,k^(1<<j),c*s*sign(m,i)*sign(k,j))
    return out
if __name__=='__main__':
    seed=int(sys.argv[1]); col=int(sys.argv[2])
    Phi2=HA.phi_for(seed,col,2,kmax=3); Phi4=HA.phi_for(seed,col,4,kmax=2)
    assert E.higher({0:0})=={} 
    X=op(Phi2,(0,1),(2,3))   # = E.higher on angular-two-weight part
    Xh=E.higher(Phi2); assert all((X.get(m,0)-Xh.get(m,0))%P==0 for m in set(X)|set(Xh))
    Y=op(Phi4,(2,3),(0,1))
    def occ(m): return tuple(sum((m>>(4*h+f))&1 for h in range(6)) for f in range(4))
    res={}
    for n in (6,10,14):
        k=(n-6)//4; tgt=(k+3,k+3,k,k)
        x={m:z for m,z in X.items() if m.bit_count()==n and occ(m)==tgt}
        y={m:z for m,z in Y.items() if m.bit_count()==n and occ(m)==tgt}
        keys=sorted(set(x)|set(y))
        xv=np.array([x.get(m,0)%P for m in keys]); yv=np.array([y.get(m,0)%P for m in keys])
        lam=None; prop=False
        nz=np.flatnonzero(yv)
        if len(nz):
            i=nz[0]; lam=(-int(xv[i])*pow(int(yv[i]),-1,P))%P
            prop=bool(np.all((xv+lam*yv)%P==0))
        res[n]=dict(X_terms=int(np.count_nonzero(xv)),Y_terms=int(np.count_nonzero(yv)),lam=lam,X_plus_lamY_zero=prop)
    print(json.dumps(dict(seed=seed,col=col,res=res)),flush=True)
