"""Joint modular rank and ordinary-node selection for both independent nine-field action species."""
from clebsch_nodal_correction import *
def family_cols(a,b,p):
    _,cols,_=eliminate(np.vstack((a,b)),b[:0],p)
    return cols
def compute(p=1009):
    d=json.loads((hc.HERE/'clebsch-regular-detector.json').read_bytes());f=np.load(hc.HERE/'clebsch-nine-angular-1009.npz');c=np.load(hc.HERE/'clebsch-curvature-angular-1009.npz')
    fs,cs=f['angular'],c['angular'];fb,cb=f['baseline'],c['baseline'];fc=family_cols(fs,fb,p);cc=family_cols(cs,cb,p)
    zr=np.column_stack((fb[:,fc],cb[:,cc])).astype(np.int64);ar=np.column_stack((fs[:,fc],cs[:,cc])).astype(np.int64)
    con=build(p);nodes=con[-1];ds=[];ofs=0;loc=[];scaled=[]
    inp=json.loads((hc.HERE/'clebsch-nine-nodal-exact.json').read_bytes());sys.set_int_max_str_digits(0)
    weights={(i,t):int(v)%p*pow(int(inp['denominator']),-1,p)%p for (i,t),v in zip(inp['pairs'],inp['numerators'])}
    beta=np.zeros(cb.shape[1],np.int64)
    for i in range(214):
        s=shifts(d,i,p,con);u=s.shape[1];ds.append(s@ar[ofs:ofs+u]%p)
        td=sum((weights.get((i,t),0)*s[j] for j,t in enumerate(nodes[1:])),np.zeros(u,np.int64))%p
        omega=sum(weights.get((i,t),0) for t in nodes)%p
        beta=(beta+omega*cb[i].astype(np.int64)+td@cs[ofs:ofs+u].astype(np.int64))%p
        ofs+=u;loc.extend((i,t) for t in nodes[1:])
    assert ofs==len(fs)
    R=np.vstack(ds);rows,cols,rem=eliminate(R,zr.copy(),p)
    add=rank(rem,p)
    print('family ranks on combined fixed and varying angular rows',len(fc),len(cc),'joint fixed rank',rank(zr,p),'joint ordinary-angular-difference rank',len(rows),'extra from fixed rows',add,'different shifted ensembles',len(set(loc[k][0] for k in rows)),flush=True)
    print('previous exact nine-form correction on curvature, nonzero columns',np.count_nonzero(beta),'signed named',-int(beta[NAMED])%p,flush=True)
    return dict(conic=con,forms=fc,curves=cc,rows=[loc[j] for j in rows],cols=cols,rem=rem,rect=R[np.ix_(rows,cols)],rank=len(rows))
from clebsch_curvature_boundary import NAMED
if __name__=='__main__':compute()
