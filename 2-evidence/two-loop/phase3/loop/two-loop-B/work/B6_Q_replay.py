"""Reconstruct physical rational outputs from all marked coefficients and audit shared entries."""
from A0010_sew import F,Path,np
from hashlib import sha256
import json,sys
W=Path(__file__).parent;P=65537
def rational(a):return np.vectorize(F,otypes=[object])(np.array(a,dtype=object))
def reduce(q):return q.numerator*pow(q.denominator%P,-1,P)%P
def sums(a):
    assert set(a['summary'])==set('3456')
    return sum(rational(a['summary'][str(j)]).sum(axis=1) for j in (3,4,5,6))
def run(fi,group):
    root=W/f'B6-{group}-rational-dual-{fi}.json';d=json.loads(root.read_bytes());z=sums(d)
    ref=W/f'B6-{group}-rational-polynomial-{fi}.json';shared=0
    if ref.exists():
        b=json.loads(ref.read_bytes())
        for key,u in b['values'].items():
            if key in d['values']:
                assert rational(u['v']).tolist()==rational(d['values'][key]['v']).tolist();shared+=1
    modpoly=(W/f'B6-{group}-full-flag{fi}.json');proof=[root]
    if group=='3321':
        K=json.loads((W/'B6-3321-global-minor.json').read_bytes());div=K['C'];assert np.array_equal(np.vectorize(reduce)(z[:,:8]),K['full'])
        rr=json.loads((W/f'B6-3321-GX-result-flag{fi}.json').read_bytes());assert np.array_equal(np.vectorize(reduce)(z[:,8]),rr['contact'])
        wall=[F(w) for w in rr['outer_wall']]
    else:
        div=1;rr=json.loads((W/f'B6-3111-all-flag{fi}.json').read_bytes())
        lower=np.array(list(rr['summary'].values())).sum(axis=(0,2))[:,1:]%P
        assert np.array_equal(np.vectorize(reduce)(z[:,:8]),lower);wall=[F(0),F(0)]
    pole=W/f'B6-{group}-Q-poles-{fi}.json';gx=None
    if pole.exists():
        pp=json.loads(pole.read_bytes())
        if set(pp['summary'])==set('3456'):
            pol=sum(rational(pp['summary'][str(j)]).sum(axis=1) for j in (3,4,5,6))
            gx=((z[:,8]+pol+wall)/div).tolist();proof.append(pole)
    val=dict(normalization=div,verified_against_second_Q_implementation=shared,
             homogeneous=np.vectorize(str,otypes=[object])(z[:,:8]/div).tolist(),GX_polynomial=list(map(str,z[:,8]/div)),GX_wall=list(map(str,[u/div for u in wall])),
             GX=(list(map(str,gx)) if gx is not None else None),inputs={u.name:sha256(u.read_bytes()).hexdigest() for u in proof})
    (W/f'B6-{group}-rational-reads-{fi}.json').write_text(json.dumps(val,indent=1)+'\n');print(val)
if __name__=='__main__':run(int(sys.argv[1]),sys.argv[2])
