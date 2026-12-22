"""Rational fixed-momentum calibration by changing only the sixth rigid charge on the two pure-form charts."""
from pure_form_charged_chart import *
from clebsch_exact_nine_angular import exact_mm,integers,redrow,ordered
from math import lcm,gcd
from functools import reduce
import sys
sys.set_int_max_str_digits(0)
def normrow(A,g):
    z=reduce(gcd,map(int,A),abs(int(g))) or 1
    return A*(1 if g>0 else -1)//z,abs(int(g))//z
def addrows(T):
    g=lcm(*(b for a,b in T));return normrow(sum((a*(g//b) for a,b in T)),g)
def join(X,Y):
    a,b=X;c,d=Y;e=lcm(b,d);return normrow(np.r_[a*(e//b),c*(e//d)],e)
def specs(d):
    rr,theta,V,U,_=chart(d);S=[]
    for j,(v,u) in enumerate(zip(V,U)):
        rho=rr[j//2];kb,ks=hc.geom()[8:10];th=theta[j//2];zz=ann((4,2,2,3),v,rho)
        C=sums(*((t,hc.exceptional(0,a)[8][1]) for a,t in enumerate(u) if t))
        fb,bd=integers(wedge(kb,C));forms=[integers(formseed(0,v,t,rho)) for t in (th,zz)]
        S.append((rho,kb,fb,bd,forms))
    return S
def mixorder(d,i,e):
    g,_=d['support'][i];m,n=map(tuple,d['margins'][g]);mi,*v=shuffles(m,n)
    L=np.array([e[v[3],v[a],v[4]]*e[v[4],v[b],v[3]] for a,b in product(CHOICE[0],repeat=2)])
    R=np.array([e[v[5],v[a],v[6]]*e[v[6],v[b],v[5]] for a,b in product(CHOICE[1],repeat=2)]).T
    hit=np.any(L,axis=0)&np.any(R,axis=1)
    return L[:,hit],R[hit],[a[hit] for a in [mi,*v]]
def geometry(d,i):
    waves=list(fields(d,i));sc=lcm(*(Q(y).denominator for k,c in waves for y in (*k,*c.values())))
    h=[tuple(int(v*sc) for v in k) for k,c in waves];C=[{m:int(v*sc**2) for m,v in c.items()} for k,c in waves]
    F=[wedge(k,z) for k,z in zip(h,C)];J=[G['formcontract'](c,9) for c in C]
    wa=np.array([[[ivec(k,j).get(1<<(5+a),0) for a in range(4)] for k in h] for j in J],dtype=object)
    hor=np.array([k[:4] for k in h],dtype=object);es=wa@hor.T
    assert not np.any(es%sc**4);e=(es//sc**4).astype(np.int64)
    d2=np.array([[4*ct.exterior(a,b).get(15<<5,0) for b in J] for a in J],dtype=object)
    assert not np.any(d2%sc**4);d2//=sc**4
    ab=list(combinations(range(4),2));HH=np.array([[k[a]*l[b]-k[b]*l[a] for a,b in ab] for k in h for l in h],dtype=object)
    return sc,h,hor,C,F,wa,e,d2,ab,HH,ordered(d,i,e),mixorder(d,i,e)
def project_rows(geo,spec,extra):
    sc,h,hor,C,F,wa,e,d2,ab,HH,ord9,ordm=geo;rho,kb,fb,bd,forms=spec
    ds=[sum(a*b for a,b in zip(k,rho)) for k in h];dd=lcm(*map(abs,ds));fac=np.array([dd//x for x in ds],dtype=object)
    mx=[tuple(w*sc+v for w,v in zip(kb,k)) for k in h];fx=[wedge(k,cs(f,fb)) for k,f in zip(mx,F)]
    KK=np.array([[ct.exterior(z,{(1<<a)|(1<<b):1}).get(31|1024,0) for a,b in ab] for z in fx],dtype=object)
    K=(KK@HH.T).reshape(9,9,9)*d2[None,:,:]*fac[:,None,None]
    LC=[[lower(ivec(x,f)) for f in F] for x in mx]
    L,R,(mi,A,B,Cm,D,E,U,V)=ordm
    Hp=np.array([[[int(T.get((a,b),0)) for b in range(4)] for a in range(4)] for z in F for T in [topH(z,fb,2)]],dtype=object)
    scal=lambda x,y:np.sum(x*y,axis=-1)
    gp=scal((wa[A,U,None,:]@Hp[mi])[:,0,:],wa[B,V])
    fq=np.array([[ip(ivec(ev(5+a),fb),z) for z in C] for a in range(4)],dtype=object)
    g=wa@fq;IC=(e[B,V,Cm]*g[A,U,Cm]+e[A,U,Cm]*g[B,V,Cm])*sc**4
    out=[]
    for fy,yd in forms[:2 if extra else 1]:
        hs=[ivec(k,fy) for k in h]
        LL=np.array([[[pair(z,lc) for z in hs] for lc in arr] for arr in LC],dtype=object)
        a9=np.zeros((6,25,16),dtype=object)
        for m,(lft,rgt,v) in enumerate(ord9):
            if not len(v[0]):continue
            ck=K[m,v[0],v[1]]
            for jj,j in enumerate((0,1,2,3,5,6)):
                a9[jj]+=exact_mm(lft,rgt,ck*LL[m,v[4],v[j]])
        # 2 orientations of weight -2, times -1/4 and the CS factor 1/2.
        z9=normrow(a9.ravel(),2*bd*yd*sc**10*dd)
        Hn=np.array([[[int(T.get((a+5,b+5),0)) for b in range(4)] for a in range(4)] for f in F for T in [topH(f,fy,-2)]],dtype=object)
        gn=hor@Hn@hor.T
        ff=np.array([[[ip(ivec(ev(a),fy),ivec(ev(b),z)) for b in range(4)] for a in range(4)] for z in F],dtype=object)
        ix=hor@(ff+ff.transpose(0,2,1))@hor.T
        ts=fac[mi]*(gp*ix[Cm,A,B]-gn[mi,A,B]*IC)
        zm=normrow(-8*exact_mm(L,R,ts).ravel(),kb[4]*bd*yd*sc**13*dd)
        out.append(join(z9,zm))
    return out
def run_exact(cap=214,save=False):
    from clebsch_exact_detector import flint_types
    d=json.loads((hc.HERE/'clebsch-regular-detector.json').read_bytes());pf=hc.HERE/'clebsch-pure-form-1013.npz';f=np.load(pf)
    rows=list(map(int,f['rows']));cols=list(map(int,f['cols']));aset=set(rows);S=specs(d);ZP={};B=[];st=monotonic()
    for i in range(cap):
        geo=geometry(d,i);t=[]
        for j,spec in enumerate(S):
            ix=4*i+j;res=project_rows(geo,spec,ix in aset);t.append(res[0])
            if ix in aset:
                assert np.array_equal(redrow(res[1],1013),f['zero'][ix]),('variation',i,j, np.flatnonzero(redrow(res[1],1013)!=f['zero'][ix])[:8])
                ZP[ix]=res[1]
        b=addrows(t);assert np.array_equal(redrow(b,1013),f['baseline'][i]),('baseline',i);B.append(b)
        if (i+1)%20==0:print('exact pure-form ensembles',i+1,'selected zero-volume probes',len(ZP),'seconds',round(monotonic()-st,1),flush=True)
    if cap<214:return print('small replay passed',cap,flush=True)
    y,yd=addrows([(a*int(n),b*int(d['denominator'])) for (a,b),n in zip(B,d['numerators'])])
    Z,R=flint_types();A=Z([list(map(int,ZP[i][0])) for i in rows]);sub=Z([[int(ZP[i][0][j]) for j in cols] for i in rows])
    z=R(sub.transpose()).solve(R(Z([[int(y[j])] for j in cols])),algorithm='dixon');nn,de=z.numer_denom()
    got=nn.transpose()*A;assert all(int(got[0,j])==int(de)*int(y[j]) for j in range(len(y)))
    weights=[Q(-int(nn[k,0])*ZP[i][1],int(de)*yd) for k,i in enumerate(rows)]
    shifts=[c*Q(int(d['denominator']),int(d['numerators'][i//4])) for c,i in zip(weights,rows)]
    den=lcm(*(c.denominator for c in shifts));result=dict(prime=1013,selection_sha256=sha256(pf.read_bytes()).hexdigest(),source_sha256=sha256((hc.HERE/'clebsch-regular-detector.json').read_bytes()).hexdigest(),selected_axis_rows=rows,pivot_columns=cols,theta_shift_common_denominator=str(den),theta_shift_numerators=[str(int(c*den)) for c in shifts],prescription='For ensemble i axis j replace theta_j by theta_j + (numerator/denominator) ann(H,v_j,rho_j), where selected_axis_row=4*i+j. All Fourier weights and momenta are unchanged.',verified_columns=len(y))
    if save:(hc.HERE/'clebsch-pure-form-exact.json').write_text(json.dumps(result,indent=2)+'\n')
    print('all rational identities',len(y),'selected rows',len(rows),'shift denominator digits',len(str(den)),'elapsed',round(monotonic()-st,1),flush=True)
if __name__=='__main__':run_exact(*map(int,[x for x in sys.argv[1:] if not x.startswith('--')]),save='--save' in sys.argv)

