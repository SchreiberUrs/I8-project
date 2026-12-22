"""Compare intrinsic rank-four ideal coefficients and mixed quadratic derivative images with their four-plane Schur labels."""
from five_plane_four_branches import *
def run(save):
    R=ROOT/'five-plane-relative-bott.json';C=ROOT/'five-plane-chiral-series.json';P4=ROOT/'four-plane-pencil-labels.json'
    data=load(R)['results'];series=load(C)['arities'];p4=load(P4)['rows']
    out=[]
    for result in data:
        ideal=result['ideal'];rs=[]
        for rec in result['arities']:
            n=rec['n'];cs={tuple(b):dict(y) for b,y in next(z for z in series if z['n']==n)['labels']}
            rows=[]
            for x in rec['cells']:
                b=tuple(x['beta']);d=cs[b]
                if ideal:upper=sum(d.values())
                else:upper=sum(u*branching(b,tuple(mu)) for nn,j,m,mu,nu,o,l,u,chk in p4 if nn==n and j==2 and nu==[1,1] and u)
                cap=min(x['upper'],upper);rows.append(dict(beta=b,model_lower=x['lower'],model_upper=x['upper'],four_plane=upper,cap=cap,quadratic_only=d.get(2,0) if ideal else None))
                if ideal:assert cap>=x['lower']
            rs.append(dict(n=n,cells=rows))
            print(ideal,n,sum(r['cap'] for r in rows),sum(r['model_upper'] for r in rows),flush=True)
        out.append(dict(ideal=ideal,arities=rs))
    z=dict(input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),R,C,P4,ROOT/'five_plane_four_branches.py')},results=out)
    if save:(ROOT/'five-plane-chiral-ideal-caps.json').write_text(json.dumps(z,separators=(',',':'))+'\n',encoding='ascii')
if __name__=='__main__':run('--save' in sys.argv)
