"""Recover a common rational comparison relation on the two possible five-species occupancies."""
from pencil_physical_relation import np,hc,gcd,lcm,system,flint_types,input_columns,pivots,Q,json,sha256
from time import monotonic
import sys
OUT=hc.HERE/'five-frequency-relation.json'
def run(save):
    st=monotonic();samples=[]
    for name in ('32111','22211'):
        f=np.load(hc.HERE/('five-ordinary-'+name+'.npz'));samples.append(np.column_stack((f['binary'],f['source80'])))
    X=np.vstack(samples).astype(object);T=system(X[:,:-1],X[:,-1]);m=np.asarray(T%1009,np.int64);cols=pivots(m[:,:-1],1009)[0];rows=pivots(m[:,cols].T,1009)[0]
    Z,R=flint_types();v=R(Z(T[rows][:,cols].tolist())).solve(R(Z([[int(T[r,-1])] for r in rows])),algorithm='dixon')
    num,de=v.numer_denom();ws=[int(num[j,0]) for j in range(len(rows))];de=int(de)
    assert all(sum(c*r[j] for j,c in zip(cols,ws))==de*r[-1] for r in T)
    x=[0]*375
    for j,c in zip(cols,ws):x[j]=c
    J,ds=input_columns();U=[[Q(t) for t in row] for row in hc.archive(hc.DUAL,'d2-section-columns.json')['primitive_constraint_columns']]
    for j in range(11):x[364+j]*=lcm(ds[j],*(r[j].denominator for r in U))//ds[j]
    co=list(map(int,J[:,:-1]@np.array(x,dtype=object)));g=gcd(de,*co)
    co=[v//g for v in co];src=de//g
    assert np.array_equal(X[:,:-1]@np.array(co,dtype=object),src*X[:,-1])
    z=dict(occupancies=['32111','22211'],samples=[len(q) for q in samples],columns=cols,coefficients=list(map(str,ws)),denominator=str(de),raw_binary_coefficients=list(map(str,co)),source80_factor=str(src),auxiliary_verified=42,pins={p.name:h for p,h in hc.PINS.items()})
    if save:OUT.write_text(json.dumps(z,indent=2)+'\n',encoding='utf-8')
    print('common five-frequency relation',len(cols),'nonzero',sum(map(bool,co)),'max digits',max(len(str(abs(v))) for v in co),'source factor',src,'seconds',round(monotonic()-st,1),flush=True)
if __name__=='__main__':run('--save' in sys.argv)

