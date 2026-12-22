"""Solve square pivot equations over Q and verify every row of each stored physical parent."""
from B9_exact_parent_tools import *
from flint import fmpq_mat
import gzip
def record(tag):
    with gzip.open(W/(tag+'-exact.json.gz'),'rt',encoding='ascii') as f:return json.load(f)
def run(tags,refit=False):
    n=463;tag=tags[0];data=record(tag);rows=data['hard']+data['attachment']
    A=np.array([[x%P for x in row[:-1]] for row in rows],dtype=np.int64);M=nm(A)
    _,pc=pivot(M);_,pr=pivot(nm(A[:,pc].T));assert len(pc)==len(pr)==450
    b0=[rows[i][-1] for i in pr];A0=fmpz_mat([[rows[i][j] for j in pc] for i in pr])
    d=int(nm(A[np.ix_(pr,pc)]).det());assert d
    print('modular selection',len(pr),d,flush=True);start=monotonic()
    dest=W/('B9-exact-common-'+tag.split('-')[2]+'.json')
    if dest.exists() and not refit:
        old=json.loads(dest.read_bytes());assert old['cols']==pc and old['rows']==pr
        x=[F(Q(z)) for z in old['coefficients']]
    else:
        sol=A0.solve(fmpz_mat([[v] for v in b0]));x=[fmpq(0)]*n
        for j,i in enumerate(pc):x[i]=sol[j,0]
    coeffden=lcm(*[int(v.denominator) for v in x]);xx=fmpz_mat([[int(v*coeffden)] for v in x]+[[-coeffden]])
    receipts={}
    for txt in tags:
        d0=record(txt);H=fmpz_mat(d0['hard']);B=fmpz_mat(d0['attachment'])
        y=H*xx;v=B*xx
        assert not any(y.entries()),(txt,'hard',next(i for i,s in enumerate(y.entries()) if s))
        assert not any(v.entries()),(txt,'attachment',next(i for i,s in enumerate(v.entries()) if s))
        p=W/(txt+'-exact.json.gz');receipts[txt]=dict(hard=H.nrows(),physical=B.nrows(),sha256=sha256(p.read_bytes()).hexdigest())
    doc=dict(prime=P,minor_mod_p=d,cols=pc,rows=pr,coefficients=[str(v) for v in x],denominator=str(coeffden),
        profiles=receipts,nonzero=sum(bool(v) for v in x),inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in
        (Path(__file__),W/'B9_exact_parent.py',W/'B9_exact_parent_tools.py',W/'B9-raw-9-2600-0.json',W/'B9-firstjet-closed.json')})
    dest.write_text(json.dumps(doc,separators=(',',':'))+'\n')
    print('exact residuals zero',receipts,'nonzero entries',doc['nonzero'],'denominator digits',len(str(coeffden)),'seconds',round(monotonic()-start,1),'sha256',sha256(dest.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':run(sys.argv[1:])

