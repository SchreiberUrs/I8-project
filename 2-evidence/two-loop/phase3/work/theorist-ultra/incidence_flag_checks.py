"""Pieri highest polynomials on the one-axis/two-plane incidence flag and their simultaneous leading Fourier terms."""
from flag_ogr_sampling import *
from functools import cache
from math import comb
def minors_(X):
    return {(i,):int(X[0,i]) for i in range(3)}|{a:int(nmod_mat(X[:len(a),a].tolist(),P).det()) for h in (2,3) for a in combinations(range(3),h)}
@cache
def columns(lam,u,v):
    a,b,c=lam;out=[]
    for j in range(a):
        ids=[0 if j<u else 2]
        if j<b:ids.append(1 if j<v else 2)
        if j<c:ids.append(2)
        assert len(set(ids))==len(ids) and ids==sorted(ids)
        out.append(tuple(ids))
    return out
def run(save):
    src=ROOT/'rank-three-spin-nine.json';data=json.loads(src.read_bytes())['rows']
    allr={tuple(lam):[tuple(v) for v in xi] for ar in data for lam,m,xi,both in ar['rows'] if sum(lam)%2==0 and xi}
    rt=next(g for g in range(2,P) if pow(g,40,P)==1 and all(pow(g,40//q,P)!=1 for q in (2,5)))
    ii=next(g for g in range(1,P) if g*g%P==P-1);inv=pow(2,-1,P);orbit=[]
    for j in range(40):
        z=pow(rt,j,P);y=pow(z,-1,P);orbit.append(((z+y)*inv%P,(z-y)*pow(2*ii,-1,P)%P))
    rng=random.Random(48971);diags={lam:[] for lam in allr};ranks={lam:[] for lam in allr}
    for sample in range(30):
        X=np.array([[rng.randrange(2,90) for j in range(3)] for h in range(3)],np.int64)
        if not int(nmod_mat(X.tolist(),P).det()):continue
        ref=minors_(X);tabs=[]
        for c,s in orbit:
            Z=X.copy();Z[:,0]=(c*X[:,0]+s*X[:,1])%P;Z[:,1]=(-s*X[:,0]+c*X[:,1])%P;tabs.append(minors_(Z))
        for lam,xis in allr.items():
            vals=[];lead=[]
            for u,v in xis:
                cc=columns(lam,u,v);ev=lambda t:prod(t[x] for x in cc)%P
                vals.append(sum(ev(t) for t in tabs)*pow(40,-1,P)%P)
                # Under the three right tori the corner field-degree vector is (u,v,k).
                # The extreme GL(2) weight space is a line. Haar projection on it has cos^(u-v) average.
                corner=ev(ref)*comb(u-v,(u-v)//2)*pow(pow(2,u-v,P),-1,P)%P
                lead.append(corner)
            diags[lam].append(lead);ranks[lam].append(vals)
    assert all(int(nmod_mat(rows,P).rank())==len(allr[lam]) for lam,rows in ranks.items())
    assert all(all(any(v) for v in zip(*rows)) for lam,rows in diags.items())
    z=dict(input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),src)},prime=P,group_order=40,
           rows=[[lam,xis,int(nmod_mat(ranks[lam],P).rank()),diags[lam][0]] for lam,xis in sorted(allr.items())])
    if save:(ROOT/'incidence-flag-checks.json').write_text(json.dumps(z,separators=(',',':'))+'\n',encoding='ascii')
    print(len(allr),sum(map(len,allr.values())),flush=True)
if __name__=='__main__':run('--save' in sys.argv)
