"""Check the spin rotation against genuine chiral tensors in several central-weight sectors."""
import sys
import B5_rotation_calibration as C
from itertools import product,permutations
E=C.E
def run(shape=(2,1,1),kind='hook'):
    V,H=C.chiral_basis(kind);ws={}
    for perm in permutations(range(3)):
        for eps in product((1,-1),repeat=3):
            w=[0]*3
            for i,r in enumerate(perm):w[r]=shape[i]*eps[i]
            ws[tuple(w)]=(perm,eps)
    tested=set()
    for a,pa in ws.items():
        for b,pb in ws.items():
            w=tuple(x+y for x,y in zip(a,b))
            if sum(a)!=sum(b) or w!=tuple(sorted(w,reverse=True)) or w in tested or sum(map(abs,w))<=4:continue
            tested.add(w);X=C.changed(V,*pa);Y=C.changed(V,*pb);z={}
            for n in (4,8,12,16,20):
                k=(n-4)//4
                for m in E.head((k+2,k+2,k,k),w):
                    c=(C.theta_read(X,H,m,Y)[0]+C.theta_read(Y,H,m,X)[0])%E.P
                    if c:z[m]=c
            B=E.higher(z)
            print(kind,a,b,w,'raw',len(z),'B',len(B),'first',list(B.items())[:1],flush=True)
if __name__=='__main__':
    s=sys.argv[1] if len(sys.argv)>1 else 'hook'
    run((2,2,0) if s=='square' else (2,1,1),s)
