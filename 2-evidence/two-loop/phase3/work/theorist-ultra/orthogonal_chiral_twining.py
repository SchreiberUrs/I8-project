"""Signed orthogonal multiplicities on the fixed three-plane restriction of each selfdual Schur label."""
from rank_three_branch_atlas import *
from itertools import permutations
def twined(s,mu,eig,p):
    part=tuple(a-4 for a in mu[:s//2] if a>4);r=len(part)
    if not r:return 1
    roots=[pow(v,2,p)*(1 if s%2 else -1)%p for v in eig]
    if s%2:roots.remove(1)
    else:roots.append(1)
    h=hroots(roots,12,p);val=lambda i:h[i] if i>=0 else 0
    M=[[ (val(a-i+j)+(1 if s%2 else -1)*val(a-i-j-(0 if s%2 else 2)))%p for j in range(r)] for i,a in enumerate(part)]
    return int(nmod_mat(M,p).det())*(pow(2,-1,p) if s%2 else 1)%p
def run(save):
    src=ROOT/'rank-three-branch-atlas.json';out=[]
    for ar in json.loads(src.read_bytes())['rows']:
        n=ar['n'];s=n-4;bb=ar['beta']
        cases=[(mu,row) for mu,row in ar['schur'] if mu==[8-a for a in reversed(mu)]]
        if not cases:continue
        def solve(p,seed):
            rng=Random(seed+n);X=[];Y=[]
            for i in range(2*len(bb)+12):
                e=[1,-1] if s and not s%2 and i%2 else ([1] if s%2 else [])
                while len(e)<s:
                    u=rng.randrange(2,p-1);e.extend([u,pow(u,-1,p)])
                h=hroots(e,14,p);X.append([schur(tuple(b),h,True,p) for b in bb]);Y.append([twined(s,mu,e,p) for mu,co in cases])
            M=nmod_mat(X,p);T=nmod_mat(Y,p);R,r=M.transpose().rref();assert r==len(bb)
            pi=[next(j for j in range(R.ncols()) if R[i,j]) for i in range(r)]
            W=nmod_mat([X[i] for i in pi],p).solve(nmod_mat([Y[i] for i in pi],p));assert M*W==T
            return [[(int(W[i,j])+p//2)%p-p//2 for i in range(r)] for j in range(len(cases))]
        vals=solve(1000000007,554788);assert vals==solve(1000003,54329)
        rows=[]
        for (mu,ds),ts in zip(cases,vals):
            assert all(abs(t)<=d and (t-d)%2==0 for d,t in zip(ds,ts)),(mu,ds,ts)
            rows.append([mu,ds,ts])
        out.append(dict(n=n,beta=bb,rows=rows));print(n,len(rows),sum(sum(abs(t)<d for d,t in zip(ds,ts)) for mu,ds,ts in rows))
    z=dict(input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),src,ROOT/'rank_three_branch_atlas.py',ref/'A0020_label_parity.py')},rows=out)
    if save:(ROOT/'orthogonal-chiral-twining.json').write_text(json.dumps(z,separators=(',',':'))+'\n',encoding='ascii')
if __name__=='__main__':run('--save' in sys.argv)
