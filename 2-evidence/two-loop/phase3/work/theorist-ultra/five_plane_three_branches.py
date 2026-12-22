"""Orthogonal residual labels and formal three-axis spin in the five-plane symplectic label."""
from five_plane_four_branches import *
import three_plane_jet_fibres as orth
def run(save):
    src=ROOT/'rank-three-branch-atlas.json';old=load(src)['rows'];out=[]
    for ar in old:
        n=ar['n'];s=n-4;al=[tuple(q) for q in ar['beta']];bb=partitions(s,4);bb=[b for b in bb if not sum(b)%2]
        mu=sorted(v for v in orth.partitions_box(s,8) if sum(v)<=4*s and not sum(v)%2)
        A=orth.branching(s,mu,al) if s else np.ones((1,1),np.int64)
        B=np.array([[branching(b,a+(0,)*(s-len(a))) for a in mu] for b in bb],np.int64)
        weight=Counter();res=[]
        for k in range(2*s+1):
            t=np.array([int(sum(a)==4*s-2*k)-int(sum(a)==4*s-2*k-2) for a in mu],np.int64)
            Q=(B*t)@A;assert Q.min()>=0
            res.append(Q)
        for b,row in zip(bb,range(len(bb))):
            assert sum((2*k+1)*int(Q[row]@np.array(ar['dimensions'],np.int64)) for k,Q in enumerate(res))==dimC(b)
        out.append(dict(n=n,alpha=al,beta=bb,nonzero=[[i,j,k,int(z)] for k,Q in enumerate(res) for (i,j),z in np.ndenumerate(Q) if z]))
        print(n,len(bb),len(al),len(out[-1]['nonzero']),flush=True)
    z=dict(input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),src,ROOT/'three_plane_jet_fibres.py',ROOT/'five_plane_four_branches.py')},arities=out)
    if save:(ROOT/'five-plane-three-branches.json').write_text(json.dumps(z,separators=(',',':'))+'\n',encoding='ascii')
if __name__=='__main__':run('--save' in sys.argv)
