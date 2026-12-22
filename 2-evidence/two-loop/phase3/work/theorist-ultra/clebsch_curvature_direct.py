"""Independent eleven-dimensional exterior-algebra check on ordered curvature contractions and the actual charged stresses."""
from clebsch_curvature_boundary import *
from ast import parse,FunctionDef
from functools import cache
def direct_tool():
    ref=hc.PROJECT/'loop'/'two-loop-A'/'work'/'A0019_eleven_volume.py'
    assert sha256(ref.read_bytes()).hexdigest()=='5f85d86e9eaeada2999ad68231847091b65fa6e3bc28541c4b347e2b099cf55c'
    tree=parse(ref.read_bytes());tree.body=[k for k in tree.body if isinstance(k,FunctionDef) and k.name!='main']
    D={'cache':cache,'FULL':2047};exec(compile(tree,str(ref),'exec'),D);return D['value']
def test(i=37):
    d=json.loads((hc.HERE/'clebsch-regular-detector.json').read_bytes());rho=d['charged_recoil']['covector']
    waves=list(fields(d,i));e,w,ds,cur,h,den,kd=geom_curv(d,i)
    rng=Random(2751);value=direct_tool();co=(21,15,-19);total=sum((a*v for a,v in zip(co,cur)),np.zeros(cur.shape[1:],dtype=object))
    full=[]
    for o,ax in product(range(2),range(4)):
        bi=8+o;si=9-o;kb=rotmom(hc.geom()[bi],rho);ks=rotmom(hc.geom()[si],rho)
        cb=upper_pull(hc.exceptional(o,ax)[bi][1],rho);fb=wedge(kb,cb)
        _,H,_=partner_seed(o,ax,rho);ph={k:v for k,v in H.items() if k[0]<=k[1]};rows=[]
        for hn,c in waves:
            pp=hn+(0,)*6;f=wedge(pp,c);q=tuple(x+y for x,y in zip(kb,pp));sq=dot(q,q);T=stress(f,fb);trc=Q(tr(T),9)
            z=clean({(k,j):-(T.get((k,j),0)-(k==r.dual(j))*trc)/sq for k in range(11) for j in range(k,11)})
            rows.append((z,q))
        full.append((ph,rows,vec(ks),Q(-2) if o==0 else Q(-1,128)))
    done=good=0
    for _ in range(5000):
        m,A,B,C,D,E,F0,G0=rng.choices(range(9),k=8);ordered=(A,B,C,D,E,F0,G0)
        z1=e[C,m,F0]*total[m,E,D,G0]+e[D,m,G0]*total[m,E,C,F0]
        z1=Q(int(z1)*int(w[A,B])*int(ds[A,B,C,D])*int(e[E,D,G0])*int(e[F0,A,C])*int(e[G0,E,D]),int(kd*den[m]))
        if not z1 and done>=12:continue
        Cp=[waves[j][1] for j in ordered];P=[vec(waves[j][0]) for j in ordered]
        val=Q(0)
        for ph,ff,ps,score in full:
            z,pm=ff[m];val+=16*score*value(ph,z,Cp,P,ps,True,metric_momentum=vec(pm))
            assert not value(z,ph,Cp,P,ps,True)
        if val!=z1:raise ArithmeticError((i,m,ordered,val,z1))
        done+=1;good+=bool(val)
        if good==6:break
    assert good>=4,(i,done,good)
    print('eleven-dimensional ordered tests',done,'nonzero',good,'all opposite metric assignments zero',flush=True)
if __name__=='__main__':test(*map(int,sys.argv[1:]))
