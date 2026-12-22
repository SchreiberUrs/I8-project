"""Full rank-seven neutral Ward coinvariants for both normalized hard trace groups on actual angular sites."""
from rank_three_angular_killing import *
from rank_three_angular_fields import ADAPTED,load
from clebsch_killing_lift_rank import rank
def run(save):
    assert ADAPTED and '--balanced' in sys.argv
    out=[];st=monotonic()
    for row,x,t in [(0,1,1),(83,3,1),(112,2,2)]:
        for r in range(2):
            blocks=[];total=None;E=None
            for a in range(2):
                j=2*r+a;K,F=geom(row,j,x,Q(t*t,2))
                if E is None:
                    const,E=seeds(K,F)
                    es=list(map(spin,E));cc=[{(h,m):v for h,k in enumerate(K[8:]) for m,v in slash(k,e).items()} for e in es];assert not kernels(compress(cc,[]),len(E))
                A=volume(K,F,E);blocks.extend(A.tolist())
            M=np.array(blocks,np.int64);v=M.sum(axis=0)%1013;k=rank(M)[0]
            out.append(dict(row=row,split=x,s=str(Q(t*t,2)),recoil=r,constant_dim=len(const),all_free_dim=len(E),individual_image_rank=k,nonzero_product_duals=int(np.count_nonzero(v)),first_residues=v[:6].tolist()))
            print(out[-1],'seconds',round(monotonic()-st,1),flush=True)
    if save:(hc.HERE/'rank-three-trace-ward.json').write_text(json.dumps(dict(upper_rule_sha256=sha256((hc.HERE/'rank-three-angular-rule.json').read_bytes()).hexdigest(),results=out),indent=2)+'\n',encoding='ascii')
if __name__=='__main__':run('--save' in sys.argv)

