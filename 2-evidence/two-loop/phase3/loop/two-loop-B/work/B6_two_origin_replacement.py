"""Joint symmetric-top replacement on the three possible terminal Levi types."""
from B6_euler_levi import W,json,Path,highest,op,lin,swap,fmpz_mat,opmon
from B6_levi_square import NAMES,PAIRS
from B5_soft_stabilizer_slots import slots
from collections import defaultdict
from hashlib import sha256
import sys
def run(N):
    sq=json.loads((W/'B6-levi-square.json').read_bytes());meta=sq['terminal_basis'];mat=sq['terminal_inverse_numerators']
    directions=[[((j//8),NAMES[j%8],c) for j,c in enumerate(row) if c] for row in sq['rows']]
    targets=defaultdict(list)
    for (orb,p,lam),ns in slots(2,2,N,1).items():
        assert orb==6
        for nu,c in ns.items():targets[nu].append((tuple(map(int,lam)),p,int(c)))
    result=[]
    for nu,items in sorted(targets.items()):
        cols=[]
        for lam,p,c in items:
            lam=lam+(0,)*(3-len(lam));k=lam[0]-N//3
            assert lam==(N//3+k,N//3,N//3-k) and 0<=k<3
            vectors,n=highest(lam,nu,p,c)
            for v in vectors:
                along={():v};indices=[]
                for i,(g,word) in enumerate(meta):
                    if g!=k:continue
                    word=tuple(word)
                    if word:along[word]=op(along[word[:-1]],'B',*NAMES[word[-1]])
                    indices.append((i,word))
                phi=[lin(None,[(mat[i][j],along[word]) for i,word in indices if mat[i][j]]) for j in range(36)]
                zz=[]
                for row in directions:
                    u=lin(None,[(a,swap(phi[j],m)) for j,m,a in row])
                    assert not op(u,'delta')
                    zz.append(u)
                cols.append(zz)
        keys=sorted({(j,x) for z in cols for j,u in enumerate(z) for x in u})
        R=fmpz_mat([[z[j].get(x,0) for z in cols] for j,x in keys]) if keys else fmpz_mat(0,len(cols))
        rank=R.rank();w=[]
        for row in R.tolist():
            if fmpz_mat(w+[row]).rank()>len(w):w.append(row)
            if len(w)==rank:break
        k,n=R.nullspace();vec=[[str(k[i,j]) for i in range(k.nrows())] for j in range(n)]
        result.append(dict(label=nu,terminal=len(cols),rank=rank,residual=n,witness_rows=[[str(a) for a in q] for q in w],kernel=vec))
        print('two-origin replacement',N,nu,len(cols),rank,n,flush=True)
    if N==3:assert {v['label']:v['residual'] for v in result}=={(3,):1,(2,1):1}
    paths=[W/'B6-levi-square.json',W/'B6_euler_levi.py',W/'B6_euler_sparse.py',W/'B5_soft_stabilizer_slots.py',Path(__file__)]
    (W/f'B6-two-origin-replacement-{N}.json').write_text(json.dumps(dict(result=result,inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in paths}),indent=1)+'\n')
if __name__=='__main__':
    for n in sys.argv[1:] or ('3','6','9'):run(int(n))

