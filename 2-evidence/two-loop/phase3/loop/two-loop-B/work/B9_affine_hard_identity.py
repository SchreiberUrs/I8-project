"""Check the chart-free formula for the hard defect of the incident-bracket affine origin."""
from B9_exact_parent_tools import *
from B9_upper_firstjet import E as planes
from flint import fmpq_mat
def run():
    checked=0
    for seed in (53,71):
        h,c=geometry(seed),[0,0,0,0,1,0,0,0,0,-1]
        for a,b in [(0,1),(0,4),(0,9)]:
            rr=[i for i in range(10) if i not in (a,b)];hh=[tuple(x+y for x,y in zip(h[a],h[b]))]+[h[i] for i in rr];cc=[c[a]+c[b]]+[c[i] for i in rr]
            tag=f'B9-parent-{seed}-{176 if seed==53 else 160}-0-{a}-{b}'
            G=json.loads((W/'B9-raw-9-2600-0.json').read_bytes())['graphs'];gp=save_graphs(G,'B9-hard-affine-identity')
            J,L,V,den,C,Y=make_exact(hh,cc,tag,gp,len(G))
            t,g,rho=square_data(hh,cc,tag);K,_=hard_basis(J)
            A=Mat(6,27)
            for j,(i,u) in enumerate(J.raw):
                for q,(r,s) in enumerate(planes):A[q,j]=rho[i][r]*J.sig[s,j]-rho[i][s]*J.sig[r,j]
            target=(A*K).entries();observed=(Mat(C[:-4].tolist())*Mat([[v] for v in Y])).entries()
            assert target==observed,(seed,a,b,next((str(x),str(y)) for x,y in zip(target,observed) if x!=y))
            checked+=len(target)
    print('exact hard defect agrees with sum of incident covectors wedged with x',checked)
if __name__=='__main__':run()

