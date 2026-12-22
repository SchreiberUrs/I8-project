"""Pure-integer replay of the determining data, followed by all original, unreduced Ward rows."""
from B9_exact_parent_tools import *
import gzip
def main():
    solution=json.loads((W/'B9-exact-common-53.json').read_bytes());x=[Q(v) for v in solution['coefficients']]
    d=lcm(*[v.denominator for v in x]);w=[int(v*d) for v in x]
    checks=0
    for tag,meta in solution['profiles'].items():
        path=W/(tag+'-exact.json.gz');assert sha256(path.read_bytes()).hexdigest()==meta['sha256']
        with gzip.open(path,'rt') as f:record=json.load(f)
        for row in record['hard']+record['attachment']:
            assert sum(a*b for a,b in zip(row,w))==row[-1]*d
            checks+=1
    G=json.loads((W/'B9-raw-9-2600-0.json').read_bytes())['graphs']
    wmat=fmpz_mat([w]);numhard=0;counts=[];K=np.empty((0,len(G)),np.int64);S=K.copy()
    for tag,meta in solution['profiles'].items():
        seed,n,lab=map(int,tag.split('-')[2:]);h=geometry(seed);c=[0]*10;c[4+lab]=1;c[-1]=-1
        gp=save_graphs(G,tag+'-exact-check')
        for a,b in combinations(range(10),2):
            rest=[i for i in range(10) if i not in (a,b)]
            hh=[tuple(x+y for x,y in zip(h[a],h[b]))]+[h[i] for i in rest]
            cc=[c[a]+c[b]]+[c[i] for i in rest];J,L,V,den,C,Y=make_exact(hh,cc,tag+f'-{a}-{b}',gp,len(G))
            sigma=(wmat*fmpz_mat(V.tolist())).entries()
            diff=Mat([[fmpq(v,d*den)-u] for v,u in zip(sigma,Y)])
            assert not any((fmpq_mat(C.tolist())*diff).entries())
            numhard+=len(C)
            Am=C@(V.T%P)%P
            if len(K)<332:
                A=np.vstack((K,Am[:-4]));K=A[pivot(nm(A.T))[1]]
            if len(S)<347:
                A=np.vstack((S,Am));S=A[pivot(nm(A.T))[1]]
        counts.append([tag,numhard,len(K),len(S)])
        print('all child Ward rows',counts[-1],flush=True)
    assert (len(K),len(S))==(332,347)
    out=W/'B9-exact-common-recheck.json';out.write_text(json.dumps(dict(integer_products=checks,ward_products=numhard,counts=counts,
        inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),W/'B9-exact-common-53.json',W/'B9-rank3-ambient.json')}),separators=(',',':'))+'\n')
    print(sha256(out.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':
    from flint import fmpq_mat
    main()

