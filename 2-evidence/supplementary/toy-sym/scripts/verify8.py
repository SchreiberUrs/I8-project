"""Verify frozen eight-point tables; --physical regenerates all tree contractions."""
from fractions import Fraction as Q
from pathlib import Path
import json,argparse
import ward8susy as s
import ward8n2 as n
w=s.w

def rank(rows):
    e=s.Elim()
    for row in rows:e.add(list(row)+[0])
    return len(e.piv)

def check_sector(path,wardrow,physical):
    data=json.loads(path.read_text());ls,ts,ps=w.fixture(data['seed']);el=s.Elim()
    rmat=[];amat=[];bmat=[];zero_reduced=0
    for ix,rec in enumerate(data['data']):
        wr=wardrow(ls,ts,rec['states']);assert wr==list(map(Q,rec['ward']))
        c=list(map(Q,rec['contacts']));mix=Q(rec['mixed']);tri=Q(rec['triple_quartic'])
        base=16*c[0]-4*c[2]+mix+tri;u=12*c[0]-8*c[1]+c[2]+c[3];v=96*c[0]-64*c[1]+24*c[2]+c[4]
        assert [-u,-v,base]==list(map(Q,rec['reduced_uv_rhs']))
        zero_reduced+=u==v==base==0
        el.add(wr+[-u,-v,base]);rmat.append(wr);amat.append(wr+[-u,-v]);bmat.append(wr+[base+2*u-Q(1,12)*v])
        if physical:
            ws=list(zip(ps,s.pols(ls,ts,rec['states'])));cc,mm,tt=w.extract(ws)
            assert c==cc and mix==mm and tri==tt
            if (ix+1)%5==0:print(path.stem,'regenerated physical rows',ix+1,flush=True)
    assert sorted(el.piv)==data['pivots']
    assert {str(k):list(map(str,rr)) for k,rr in el.piv.items()}==data['rref']
    rr=rank(rmat);br=rank(bmat)
    assert rr==br, 'BI point not in the sampled SUSY image'
    return {'zero_reduced_rows':zero_reduced,'rows':len(rmat),'Ward_image_rank':rr,'joint_rank':rank(amat),'BI_augmented_rank':br,'coefficient_constraints':{str(k-len(rmat[0])):list(map(str,row[-3:])) for k,row in el.piv.items() if k>=len(rmat[0])}}

def plucker_control():
    planes=n.plane_basis();ls,ts,ps=w.fixture(1);checks=0
    def mon(p,m):
        x=1
        for i in m:x*=p[i]
        return x
    for state in n.state_samples(3):
        wr=n.wardrow(ls,ts,state)
        for (v,z),value in zip(planes[:5],n.wardrow_planes(ls,ts,state,planes[:5])):
            p=[v[i]*z[j]-v[j]*z[i] for i,j in n.PAIRS]
            assert sum(c*mon(p,m) for c,m in zip(wr,n.STANDARD))==value
            checks+=1
    return {'dimension':len(n.STANDARD),'plane_rank_mod_1009':len(planes),'independent_determinant_checks':checks}

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--physical',action='store_true');a=ap.parse_args()
    root=Path(__file__).resolve().parents[1]
    old=json.loads((root/'results/ward8-1-all.json').read_text())
    bi=[Q(32),-Q(32,3),-Q(4),Q(2),-Q(1,12)];mrows=[]
    for rec in old['data']:
        c=list(map(Q,rec['contact']));rhs=Q(rec['rhs']);mrows.append(c)
        assert sum(x*y for x,y in zip(c,bi))==rhs
        if a.physical:
            cc,mm,tt=w.extract(w.waves(rec['seed'],rec['kind']))
            assert c==cc and Q(rec['mixed'])==mm and Q(rec['triple_quartic'])==tt
    out={'MHV_contact_rank':rank(mrows),'fourpoint_normalization_checks':s.fourpoint_control(),'Plucker_control':plucker_control(),'physical_regenerated':a.physical,'scope':'finite bosonic Ward image; not full 10D local contact completion'}
    out['NMHV']=check_sector(root/'results/ward8susy.json',s.wardrow,a.physical)
    out['N2MHV']=check_sector(root/'results/ward8n2.json',n.wardrow,a.physical)
    print(json.dumps(out,indent=2),flush=True)
    dest='verify8-full.json' if a.physical else 'verify8.json'
    (root/'results'/dest).write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
