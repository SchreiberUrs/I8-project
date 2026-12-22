"""Sixth transverse coefficient of the crossed six-vector Gram sum at regular conserving rank-three data."""
from flag_ogr_sampling import *
def run(save):
    src=ROOT/'scalar-ogr-sampling.json';raw=json.loads(src.read_bytes())['rows'];out=[]
    for n in (7,8,9):
        st,g,t,_=next(x for x in raw if x['n']==n)['sites'][0];a,s=next((a,s) for tt,a,s in orbit(n,st,g) if tt==t)
        p=np.stack([a[0]*a[0]*s,a[0]*a[1]*s,a[1]*a[1]*s])%P
        assert not np.any(p.sum(axis=1)%P) and regular(gram(a,s))
        rng=random.Random(6003+n);y=np.array([[rng.randint(-9,9) for _ in range(n-1)] for r in range(3)],np.int64);y=np.hstack([y,-y.sum(axis=1)[:,None]])
        W=np.vstack([p,y])%P;minors=[int(nmod_mat(W[:,ix].tolist(),P).det()) for ix in combinations(range(n),6)]
        squares=sum(q*q for q in minors)%P;assert squares and int(nmod_mat((W@W.T%P).tolist(),P).det())==squares
        out.append(dict(n=n,center=[st,g,t],normal_velocities=y.tolist(),nonzero_minors=sum(int(q!=0) for q in minors),minor_square_sum=squares))
        print(n,squares,flush=True)
    z=dict(prime=P,input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),src,ROOT/'scalar_ogr_sampling.py')},rows=out)
    if save:(ROOT/'sixth-jet-gram.json').write_text(json.dumps(z,indent=2)+'\n',encoding='ascii')
if __name__=='__main__':run('--save' in sys.argv)
