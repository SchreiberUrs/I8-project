"""Move the Fischer/charge-conjugacy projection to a 3210 detector.
Only Taylor coefficients paired with an actual detector coefficient are
used by the complete sextic Bose read."""
from A0010_flags import *
from A0010_thin import weight4
from A0010_modstate import operators,mats

def blocks(j,i,th,n,direct):
    L,R,rf,pre,s=frame(j,i,4,th,XI,FLAGS[n],direct)
    names=['low'] if j==3 else ['psi'+str(j-3),'grav'+str(j-3)];out=[]
    a4,M4=weight4();_,_,M6=operators()
    for name in names:
        xs=pull_sectors(name,j,i,rf,s)
        qs=[xs[0][:,:,None],const_gemm(xs[1],M4.T)[:,a4],const_gemm(xs[2],M6.T)[:,mats]]
        k=(1 if name.startswith('psi') else 2,*F.shape_[1:])
        out.append((k,[F.mul(x,F.const(pre).v)*pow(840,-1,P)%P for x in qs]))
    return L,R,out
def requirements(tests):
    # Set of coefficient multi-indices that can pair with a detector jet.
    wants=set()
    for k,mats in tests:
        for q in mats:
            nz=np.any(q,axis=(1,2))
            for a,h in zip(F.coords,nz):
                if not h or any(x>y for x,y in zip(a,k)):continue
                wants.add(tuple(y-x for x,y in zip(a,k)))
    return tuple(max(x[j] for x in wants) for j in range(len(k))) if wants else None
if __name__=='__main__':
    from A0010_native import enable
    enable();j,i=map(int,sys.argv[1:3]);L,R,rec=blocks(j,i,1,0,DIRS[0])
    print('original',F.shape_,'needed',requirements(rec),flush=True)
    for k,qs in rec:
        print(k,[(requirements([(k,[q])]),int(np.count_nonzero(np.any(q,axis=(1,2))))) for q in qs],flush=True)

