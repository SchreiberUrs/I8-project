"""One theta-factor check accompanying the pinned parity argument, not a Ward residue."""
from audit_e3 import P, bil, eye, frames, here, json, lowered, np, R_tensors, Surplus, contourize, XPoint
from C0004_bghost import C
from C0009_e1 import VERT_CHAIN

def main():
    if (here.parent/"STOP").exists(): return
    t=5
    st=Surplus(Aprime=(0,1,2,3,4))
    contourize(st,1,7)
    base,fibre=frames()
    rng=np.random.default_rng(20261121)
    phi=st.base_fields(t, "Lambda")
    lam=st.lam(t)
    L=lowered(bil(lam,lam,2),(0,1))
    r_fibre=np.stack([x @ st.lb %P for x in fibre])
    pt=XPoint(lam,st.lb,list(r_fibre[:4]),st.k_low[0])
    get_V,_,_=R_tensors(pt.Mu,[],lam)
    for j in (1,2,3):
        r=(rng.integers(0,P,6,dtype=np.int64) @ r_fibre)%P
        proj=rng.integers(0,P,11,dtype=np.int64)
        V=(get_V(bil(st.lb,r,2))*pt.ie%P)*pt.ie%P
        v=-((proj@L.T%P)@V)%P
        assert v.any()
        idx=VERT_CHAIN.index(j)
        phi[idx]=st.dfield(phi[idx],j,v)
    mode0=st.integrate(phi)
    rbase=np.stack([x[:,31] for x in base])
    rtheta=rng.integers(0,P,16,dtype=np.int64)@rbase%P
    extra=[[(1,[rtheta@C%P],np.zeros((32,32),dtype=np.int64))]]
    mode1=st.integrate(phi+extra)
    assert mode0==0
    data=dict(prime=P,t=t,seed=20261121,vertices=[1,2,3],theta_no_row=int(mode0),
              theta_one_row=int(mode1),scope="one theta block with three fibre R1 directions on actual even-Lambda fields; loop indices tested by fixed covectors")
    (here/"audit-theta.json").write_text(json.dumps(data,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(data))
if __name__=="__main__":
    main()

