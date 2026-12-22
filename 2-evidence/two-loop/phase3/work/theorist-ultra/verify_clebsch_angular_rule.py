"""Read the saved ordinary-node rational weights and validate their Fourier normalization and all available independent sector matrices."""
from clebsch_angular_nodes import *
from clebsch_curvature_boundary import NAMED
import sys
sys.set_int_max_str_digits(0)
def check(name='clebsch-nine-nodal-exact.json',p=1009):
    p=int(p);fp=hc.HERE/name;saved=json.loads(fp.read_bytes());d=json.loads((hc.HERE/saved['fourier_file']).read_bytes())
    assert sha256((hc.HERE/saved['fourier_file']).read_bytes()).hexdigest()==saved['fourier_sha256']
    con=tuple(tuple(k) for k in saved['conic'])+(list(saved['nodes']),)
    b=build(p);assert tuple(b[:3])==con[:3] and b[-1]==con[-1];assert np.array_equal(saved['basis'],BAS)
    nodes=con[-1];dd=int(saved['denominator']);w=dict(zip(map(tuple,saved['pairs']),map(int,saved['numerators'])))
    assert len(w)==len(saved['pairs']) and all(w.values())
    assert all(0<=i<214 and t in nodes for i,t in w)
    af=int(d['denominator'])
    for i in range(214):assert sum(n for (j,t),n in w.items() if j==i)*af==dd*int(d['numerators'][i])
    bank={}
    for s,f in [('nine_form','clebsch-nine-angular-'),('curvature','clebsch-curvature-angular-'),('mixed','clebsch-mixed-angular-')]:
        ff=hc.HERE/(f+str(p)+'.npz')
        if ff.exists():
            q=np.load(ff);bank[s]=(q['baseline'],q['angular'])
    totals={s:np.zeros(z[0].shape[1],np.int64) for s,z in bank.items()}
    shift=0;inv=pow(dd,-1,p)
    for i in range(214):
        S=shifts(d,i,p,con);u=S.shape[1]
        weights=np.array([w.get((i,t),0)%p for t in nodes],np.int64)*inv%p
        vals=weights[1:]@S%p
        for s,(fixed,ang) in bank.items():
            totals[s]=(totals[s]+int(weights.sum()%p)*fixed[i].astype(np.int64)+vals@ang[shift:shift+u].astype(np.int64))%p
        shift+=u
    for s,z in totals.items():
        print(s,len(z),'nonzero',np.count_nonzero(z),'first nonzero',next(((j,int(a)) for j,a in enumerate(z) if a),None))
        if saved.get('verified_'+s+'_identities'):assert not np.any(z)
    print('exact ensemble sums',214,'ordinary supports',len(w),'receipt sha256',sha256(fp.read_bytes()).hexdigest(),flush=True)
    return totals
if __name__=='__main__':check(*sys.argv[1:])
