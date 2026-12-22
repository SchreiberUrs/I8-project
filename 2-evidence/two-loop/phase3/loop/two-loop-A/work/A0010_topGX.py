"""3330 initialized ordered rational exchange plus the regular source
columns. All eight lower changes and the known exact h1 are evaluated
in the same five-dimensional normalization."""
import A0010_top3330 as top
import A0010_ordered as ordered
from A0010_gxexchange import triplets,pole_terms
from A0010_matrix import *
from A0010_flags import coefficient
import A0010_modcut as cut
def exchange(j,i,th,fi,direct):
    spin=4 if j==3 else 3
    with ordered.Ordered():
        L,R,rf,pre,s=frame(j,i,spin,th,XI,FLAGS[fi],direct)
        dt=top.detectors(j,2)
        if dt is None:return 0
        words,pp,K=dt
        X=minors(j,i,rf,s,words);W0=pull_degree(X,pp,K);_,_,mc=operators()
        U=const_gemm(W0,mc.T)[:,mats];z=triplets(L,R);zz=coeffpair(z,z)
        h=F.mul(F.mm(zz,U),zz).sum(-1)%P;ans=0
        for a,b,m,w in pole_terms(L):
            n=F.mul((h[:,a]+h[:,b])%P,(w*pre/840).v)
            u,_=ordered.quotient(n,m.v,ordered.box);ans+=u
        return ans%P
def run(fi):
    from A0010_native import enable
    enable();cut.alpha={3:3,4:0,5:0,6:0};controls()
    fp=W/f'A0010-3330-reference-{fi}.json';digest=sha256(b''.join((W/f).read_bytes() for f in files+['A0010_top3330.py','A0010_topGX.py','A0010_gxexchange.py','A0010_ordered.py'])).hexdigest()
    z=json.loads(fp.read_bytes()) if fp.exists() else dict(source=digest,prime=P,flag=FLAGS[fi],values={},summary={})
    assert z['source']==digest
    def save():
        tmp=fp.with_suffix('.partial');tmp.write_text(json.dumps(z,separators=(',',':')));robust(tmp,fp)
    for j in range(3,7):
        if str(j) in z['summary']:continue
        candidates=range(8) if j==3 else range(1,8);angles=[];ys=[]
        for th in candidates:
            direct=shortlist(j,th,fi)
            if direct is None:continue
            angles.append(th);vals=[]
            for i in range(7):
                if i==j:continue
                key=f'{j}-{th}-{i}'
                if key not in z['values']:
                    controls();v=top.one(j,i,th,direct,fi);s=exchange(j,i,th,fi,direct)
                    z['values'][key]=[v[0],s,*v[1:]];save()
                vals.append(z['values'][key])
            ys.append((np.sum(vals,axis=0)%P*pow(th if j!=3 else 1,-1,P)%P).tolist())
            if len(angles)==(3 if j==3 else 2):break
        assert len(angles)==(3 if j==3 else 2)
        z['summary'][str(j)]=coefficient([a*a for a in angles],ys,2 if j==3 else 0);save()
        print(j,z['summary'][str(j)],flush=True)
    v=np.sum(list(z['summary'].values()),axis=0)%P
    a,b=FLAGS[fi][0];hard_norm=(-b)*a*(b-a)
    assert (z['summary']['3'][0]+z['summary']['3'][1])%P==0,'known initialized pure low graviton'
    assert v[2]==0 and v[3]==-1512*hard_norm%P,(v,hard_norm)
    z['normalized_ordered']=(v*pow(hard_norm,-1,P)%P).tolist();save()
    return z['normalized_ordered']
if __name__=='__main__':print(json.dumps(run(int(sys.argv[1]) if len(sys.argv)>1 else 0)))

