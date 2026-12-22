"""Literal ordinary Ward transpose and dual source witnesses for B1."""
from B7_common_normal import *
from B7_pair_current import direct_one
from B5_soft_clifford_modules import extops,sops,vops
def main():
    p=R/'B7-common-normal-3321-1-1.json';doc=json.loads(p.read_bytes());rows=get_rows('3321',1)[1];proof=[]
    for m in doc['marks']:
        h=m['hole_degree'];mark=m['mark'];wit=m['witness'][0];rest=wit['unit_spectator_word']
        i,j,s,claimed=wit['indices_difference'];J=project(h);F0=J.inv()
        for a,X,Y in zip(extops(h)[0],vops,sops):
            U=np.kron(X,np.eye(8,dtype=int))+np.kron(np.eye(7,dtype=int),Y)
            assert fmpq_mat(a.tolist())*F0==F0*fmpq_mat(U.tolist())
        # The dual of the skew (i,j) coefficient after inversion, in split hole coordinates.
        state=[]
        for ch,factor,d in ((i,1,j),(j,-1,i)):
            for n,mm in enumerate(masks(8,h)):
                val=J[8*d+s,n]*factor
                if val:state.append((ch,mm,F(int(val.p),int(val.q))))
        # Check all symmetric projected spin/velocity pairs individually.
        for t in range(7):
            for v in range(t+1):
                for o in range(8):
                    z=sum(c*int(F0[masks(8,h).index(mm),8*(v if ch==t else t)+o]) for ch,mm,c in state if ch in (t,v))
                    assert not z
        got=F(0);inv={mm:(bb,ss) for bb,(mm,ss) in back(h).items()}
        for ch,mm,c in state:
            b,ss=inv[mm];word=rest|(b<<(8*mark));v=F(0)
            for o in range(8):
                bit=1<<(8*mark+o)
                if not word&bit:v+=sg(bit,word)*direct_one(o,word|bit,rows.get(ch,{})) if mark==0 else (-1)**((word&(bit-1)).bit_count())*direct_one(o,word|bit,rows.get(ch,{}))
            got+=c*ss*v
        assert got==F(claimed),(mark,got,claimed,rest)
        proof.append(dict(mark=mark,unit_spectators=rest,response=str(got),split_hole_source=[[ch,mm,str(c)] for ch,mm,c in state]))
    p2=R/'B7-common-normal-verified.json';p2.write_text(json.dumps(dict(rows=proof,all_common_coefficients_zero=224,inputs={q.name:sha256(q.read_bytes()).hexdigest() for q in (p,Path(__file__),R/'B7_common_normal.py',R/'B7-small-velocity.json')}),separators=(',',':'))+'\n')
    print('independent nonzero responses',[(x['mark'],x['response']) for x in proof],sha256(p2.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':main()
