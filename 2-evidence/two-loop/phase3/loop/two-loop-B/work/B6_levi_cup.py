"""CE comparison K -> sl3 on the extremal degree-four orbit and the terminal degree six."""
from B5_soft_stabilizer_ce import rep,ordw,diff,np,fmpz_mat,kw,KA
from pathlib import Path
from hashlib import sha256
import json
W=Path(__file__).parent

def quotient(t,weight):
    mw,A=rep(1,0);nw=mw[:8];action=np.zeros((6,8,8),np.int64)
    args=(t,tuple(weight))
    _,group=ordw(t,mw);_,dest=ordw(t,nw)
    src=group.get(args[1],[]);tar=dest.get(args[1],[]);index={v:i for i,v in enumerate(tar)}
    F=np.zeros((len(tar),len(src)),np.int64)
    for j,v in enumerate(src):
        word,lab=divmod(v,len(mw))
        if lab<8:F[index[word*8+lab],j]=1
    _,D=diff(t,mw,A);_,E=diff(t-1,nw,action)
    src_matrix=D[args[1]]
    M=fmpz_mat(src_matrix.tolist()) if src_matrix.size else fmpz_mat(0,len(src))
    kern,n=M.nullspace()
    Z=fmpz_mat([[int(kern[i,j]) for j in range(n)] for i in range(len(src))])
    source=fmpz_mat(F.tolist())*Z
    B=E.get(args[1]);old=fmpz_mat(B.tolist()) if B is not None and B.size else fmpz_mat(len(tar),0)
    joint=fmpz_mat([list(a)+list(b) for a,b in zip(old.tolist(),source.tolist())])
    return dict(weight=weight,source_cochains=len(src),ordinary_target=len(tar),boundaries=old.rank(),augmented=joint.rank(),rank=joint.rank()-old.rank())
def run():
    out={str(t)+str(w):quotient(t,w) for t,w in [(4,(0,-2,-4)),(4,(-1,-1,-4)),(4,(0,-3,-3)),(4,(-1,-2,-3)),(6,(-2,-3,-4))]}
    print(out,flush=True)
    files=[W/'B5_soft_stabilizer_ce.py',Path(__file__)]
    (W/'B6-levi-cup.json').write_text(json.dumps(dict(values=out,inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in files}),indent=1)+'\n')
if __name__=='__main__':run()

