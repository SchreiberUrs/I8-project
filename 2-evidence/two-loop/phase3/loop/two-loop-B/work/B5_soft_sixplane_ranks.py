"""Six-plane positive Tate degree two on the maximal soft rays."""
from B5_soft_sixscreen import *
from B5_soft_tate_weights import count as fullcount
def weyl_h(H,d,a):
    # Spin2 weight stays fixed, the B2 roots are in the last two coordinates.
    ws=H.data(d)[2];unique,cs=np.unique(ws,axis=0,return_counts=True);cnt=dict(zip(map(tuple,unique),cs))
    total=0
    for p,sgn in [((3,1),1),((1,3),-1)]:
        for x,y in product((1,-1),repeat=2):
            total+=sgn*x*y*cnt.get((a[0],a[1]+3-x*p[0],a[2]+1-y*p[1]),0)
    return int(total)
def run():
    H=Fibre(5)
    dims=[];ranks=[]
    for g in (1,2):
        w,_=H.base(g)
        exact=sum(weyl_h(H,d,a) for d in configs(g) for a,_ in ghosts(g,5))
        assert exact==w
        mat=H.outgoing(g)
        r=w-kernel(mat.values(),w).shape[1] if w else 0
        dims.append(w);ranks.append(r)
        print('g',g,'exact width',w,'witnessed rank',r,flush=True)
    print(K,'sixplane H2-upper',dims[1]-sum(ranks),flush=True)
if __name__=='__main__':run()
