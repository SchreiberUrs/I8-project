"""Count unlabeled physical spinor centers needed after real signed label symmetries."""
from four_ray_regular_translate import *
from itertools import product
def group(sg):
    for order in permutations(range(len(sg))):
        if any(sg[i]!=sg[j] for i,j in enumerate(order)):continue
        for signs in product((-1,1),repeat=len(sg)-1):
            yield order,(1,)+signs
def act(a,op):
    order,ss=op
    return [[r[j]*s%P for j,s in zip(order,ss)] for r in a]
def pbr(a):
    return [(a[0][i]*a[1][j]-a[1][i]*a[0][j])%P for i,j in combinations(range(len(a[0])),2)]
def run(save):
    d=json.loads((ROOT/'five-ray-ward-sites.json').read_bytes());sign=(1,1,1,-1,-1)
    G=list(group(sign));basis={};records=[];chosen=[]
    for site in d['sites']:
        a,_=sample(site['seed'],5,sign);a=[[mod(x) for x in row] for row in a];count=0
        for ix,g in enumerate(G):
            b=pbr(act(a,g));v=[x*y%P for i,x in enumerate(b) for y in b[i:]]
            if pivot(basis,v):
                chosen.append([site['seed'],ix,g]);count+=1
        records.append([site['seed'],count,len(basis)])
        if len(basis)==35:break
    assert len(basis)==35
    four=(1,1,-1,-1);G4=list(group(four));B={1:{},P-1:{}};R4=[];C4=[]
    for h in range(2,27):
        a,s,c=rays(F(h),1);a=[[mod(x) for x in row] for row in a];count=0
        for ix,g in enumerate(G4):
            v=act(a,g);b=pbr(v);det=b[0];inv=pow(det,-1,P)
            # Normalize first two columns to identity. Third column is (c,s), with the final column fixed by orientation.
            c=-b[3]*inv%P;s=b[1]*inv%P;orient=b[-1]*inv%P
            assert orient in B and (c*c+s*s)%P==1
            row=[pow(c,j,P) for j in range(13)]+[s*pow(c,j,P)%P for j in range(12)]
            if pivot(B[orient],row):count+=1;C4.append([h,ix,g,1 if orient==1 else -1])
        R4.append([h,count,[len(B[1]),len(B[P-1])]])
        if len(B[1])==len(B[P-1])==25:break
    assert len(C4)==50
    zz=dict(input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),ROOT/'four_ray_regular_translate.py',ROOT/'five-ray-ward-sites.json')},prime=P,five_group=len(G),four_group=len(G4),
            five_centers=records,five_selected=chosen,four_centers=R4,four_selected=C4)
    if save:(ROOT/'cluster-center-orbits.json').write_text(json.dumps(zz,indent=2)+'\n',encoding='ascii')
    print(records,R4)
if __name__=='__main__':run('--save' in sys.argv)
