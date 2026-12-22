"""Check both hard coefficient pivots and the physical normal weights of six complementary anchor types."""
from ward_simplex_representations import *
from flint import fmpz_mat
from itertools import product
import hashlib

def run(save):
    # Order hard 1, hard 2, seven residuals. Divide the two hard columns by their nonzero square roots.
    l1=[1,0]+[1]*7;l2=[0,1]+[1]*6+[-6]
    W=[[0,0]+[int(i==j)-int(i==5) for i in range(6)]+[0] for j in range(5)]
    count=0;nonzero=0
    for r in range(6):
        for ix in combinations(range(5),r):
            mat=[l1,l2]+[W[i] for i in ix]
            for J in combinations(range(7),r+1):
                cols=[j+2 for j in J]
                dets=[int(fmpz_mat([[row[c] for c in [a]+cols] for row in mat]).det()) for a in (0,1)]
                assert dets[0]==-(-6 if 6 in J else 1)*dets[1]
                count+=1;nonzero+=bool(dets[1])
    weights=list(product((1,-1),repeat=3))
    def state(indices):
        doubled=tuple(sum(weights[i][j] for i in indices) for j in range(3))
        assert all((d-len(indices))%2==0 for d in doubled)
        return dict(bits=sum(1<<i for i in indices),normal_doubled=4-len(indices),tangent_doubled=doubled)
    recipes=dict(H4=(),H0=(0,1,2,3),C2=(0,1),C0=(0,1,2,4),S3=(0,),S1=(0,1,2))
    anchors={}
    for k,ix in recipes.items():
        st=state(ix);other=state([j for j in range(8) if j not in ix])
        assert st['bits']^other['bits']==255 and st['normal_doubled']==-other['normal_doubled']
        assert all(a==-b for a,b in zip(st['tangent_doubled'],other['tangent_doubled']))
        anchors[k]=[st,other]
    assert anchors['H0'][0]['tangent_doubled']==(4,0,0)
    assert anchors['C0'][0]['tangent_doubled']==(2,2,2)
    assert anchors['C2'][0]['tangent_doubled']==(2,2,0)
    out=dict(input_sha256={Path(__file__).name:hashlib.sha256(Path(__file__).read_bytes()).hexdigest()},
             pivot_pairs=count,nonzero_pairs=nonzero,flavour_weights=weights,complementary_hard_states=anchors)
    if save:(ROOT/'ward-adaptive-anchor-pivots.json').write_text(json.dumps(out,indent=2)+'\n',encoding='ascii')
    print(count,nonzero,anchors)
if __name__=='__main__':run('--save' in sys.argv)

