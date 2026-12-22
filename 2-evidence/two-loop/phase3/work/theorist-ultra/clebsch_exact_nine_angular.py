"""Exact (integer FFT-free) reconstruction of the fixed and angular nine-form readings."""
from angular_boundary_rank import eliminate
from clebsch_angular_boundary import *
from fractions import Fraction
from math import gcd,lcm
from functools import reduce
import sys
from pathlib import Path
sys.set_int_max_str_digits(0)

def integers(T):
    q=lcm(*(Q(x).denominator for x in T.values()))
    return {i:int(v*q) for i,v in T.items()},q

@lru_cache(None)
def linearhead(o,axis):
    b=hc.geom()[8+o];k=hc.geom()[9-o]
    fp,bd=integers(ewed(b,hc.exceptional(o,axis)[8+o][1]))
    Y=[]
    for rho in BAS:
        _,_,v=partner_seed(o,axis,rho)
        Y.append(ewed(k,{m:x for m,x in v.items() if wgt(m)==-1}))
    yd=lcm(*(Q(v).denominator for ss in Y for v in ss.values()))
    yp=[{m:int(v*yd) for m,v in f.items()} for f in Y]
    return b,fp,yp,(Q(-2) if o==0 else Q(-1,128))/(-8*bd*yd)

def exact_modes(d,i):
    rho=d['charged_recoil']['covector'];ls=list(fields(d,i));sc=lcm(*(Q(x).denominator for h,c in ls for x in h),*(Q(x).denominator for h,c in ls for x in c))
    # h is multiplied by sc and C by sc^2. The latter also accounts for its two horizontal input vectors.
    h=[tuple(int(v*sc) for v in k) for k,_ in ls]
    C=[{m:int(v*sc**2) for m,v in c.items()} for _,c in ls]
    assert all(all(v*sc**2==C[j][m] for m,v in c.items()) for j,(_,c) in enumerate(ls))
    F=[ewed(k,c) for k,c in zip(h,C)];J=[G['formcontract'](c,9) for c in C]
    e=np.array([[[ivec(h[k],ivec(h[j],z)).get(0,0)//sc**4 for k in range(9)] for j in range(9)] for z in J],np.int64)
    d2=np.array([[4*ct.exterior(u,v).get(15<<5,0)//sc**4 for v in J] for u in J],np.int64)
    assert np.max(abs(e))<=33
    geom=[linearhead(o,a) for o,a in product(range(2),range(4))]
    common=lcm(*(q.denominator for b,x,y,q in geom))
    pairs2=list(combinations(range(4),2))
    HH=np.array([[(h[i][a]*h[j][b]-h[i][b]*h[j][a]) for a,b in pairs2] for i in range(9) for j in range(9)],dtype=object).reshape(9,9,6)
    adj=[]
    for b,fp,yp,q in geom:
        mx=[tuple(x*sc+v for x,v in zip(b,l)) for l in h]
        fx=[ewed(x,cs(f,fp)) for x,f in zip(mx,F)]
        KK=np.array([[ct.exterior(z,{(1<<a)|(1<<bb):1}).get(31|1024,0) for a,bb in pairs2] for z in fx],dtype=object)
        K=(KK@HH.reshape(81,6).T).reshape(9,9,9)*d2[None,:,:]*int(q*common)
        hsy=[[ivec(l,y) for l in h] for y in yp]
        LC=[[lower(ivec(x,fe)) for fe in F] for x in mx]
        L=np.array([[[[pair(z,lc) for z in hs] for lc in arr] for arr in LC] for hs in hsy],dtype=object)
        adj.append((K,L))
    den=np.array([sum(a*b for a,b in zip(rho,v)) for v in h],dtype=object)
    return h,e,adj,den,common*sc**10

def exact_mm(L,R,t):
    live=np.flatnonzero(t);res=np.zeros((L.shape[0],R.shape[1]),dtype=object)
    if not len(live):return res
    L=L[:,live];R=R[live];t=t[live]
    g=reduce(gcd,map(int,t),0) or 1
    side=L.shape[1]*int(abs(L).max())*int(abs(R).max())
    if not side:return res
    # Each BLAS product is an exactly representable integer, including any partial sum in a reordered kernel.
    bits=max(1, min(32,((1<<52)//side).bit_length()-1));base=1<<bits
    assert (base-1)*side<2**53
    digits=np.abs(t//g);sg=np.sign(t).astype(np.int64);scale=g
    while np.any(digits):
        z=(digits%base).astype(np.int64)*sg
        val=((L*z).astype(np.float64)@R.astype(np.float64)).astype(np.int64)
        res+=val.astype(object)*scale;digits//=base;scale*=base
    return res

def ordered(d,i,e):
    g,_=d['support'][i];m,n=map(tuple,d['margins'][g]);mi,*v=shuffles(m,n);U=(0,1,4,5,6)
    L=np.array([e[v[2],v[u],v[3]]*e[v[3],v[w],v[2]] for u,w in product(U,repeat=2)])
    R=np.array([e[v[5],v[a],v[6]]*e[v[6],v[b],v[5]] for a,b in product(range(4),repeat=2)]).T
    keep=np.any(L,axis=0)&np.any(R,axis=1)
    return [(L[:,kv],R[kv],[w[kv] for w in v]) for m0 in range(9) for kv in [keep&(mi==m0)]]

def one_mode(m,coef,adj,order):
    LL,RR,v=order[m];ans=np.zeros((6,25,16),dtype=object)
    if not v[0].size:return ans.ravel()
    paired=[]
    for K,L in adj:
        charged=sum((a*L[j,m] for j,a in enumerate(coef) if a),np.zeros((9,9),dtype=object))
        paired.append((K[m,v[0],v[1]],charged))
    for jind,j in enumerate(JSEL):
        t=sum((K*weights[v[4],v[j]] for K,weights in paired),np.zeros(len(v[0]),dtype=object))
        ans[jind]=exact_mm(LL,RR,t)
    return ans.ravel()

def cleared(matrices,denoms):
    den=lcm(*map(abs,denoms));out=sum((M*(den//int(v)) for M,v in zip(matrices,denoms)),np.zeros(2400,dtype=object))
    div=reduce(gcd,map(int,out),den)
    return out//div,den//div
def rational_rows(d,i,pick):
    h,e,adj,den,k=exact_modes(d,i);order=ordered(d,i,e)
    base=cleared([one_mode(m,(21,15,-19),adj,order) for m in range(9)],[k*x for x in den])
    ang=[]
    for ix,ids,a,j in pick:
        m=ids[0];head=[sum(u*v for u,v in zip(b,h[m])) for b in BAS]
        co=[head[a]*int(v==j)-head[j]*int(v==a) for v in range(3)]
        # Restore precisely the normalized rational angular row used in the mod-p search.
        row=cleared([one_mode(mm,co,adj,order) for mm in ids],[int(k*den[m]*den[mm]) for mm in ids])
        ang.append((ix,row))
    return base,ang
def pivinfo(d,chosen,p):
    s=set(chosen);counter=0;allrows=[]
    for i in range(len(d['support'])):
        H,red=params(d,i,p);groups={}
        for j,h in enumerate(H):groups.setdefault(tuple(h),[]).append(j)
        here=[]
        for ids in groups.values():
            a=next(q for q,x in enumerate(red[ids[0]]) if x)
            for j in range(3):
                if j!=a:
                    if counter in s:here.append((counter,ids,a,j))
                    counter+=1
        allrows.append(here)
    return allrows
def redrow(z,p):
    a,b=z;return np.array(a%p,np.int64)*pow(int(b),-1,p)%p
def calculation(cap,save=False):
    p=1009;D=json.loads((hc.HERE/'clebsch-regular-detector.json').read_bytes());path=hc.HERE/'clebsch-nine-angular-1009.npz';receipt=np.load(path);M=receipt['angular'];B=receipt['baseline']
    rows,cols,rem=eliminate(M,B.astype(np.int64),p);picks=pivinfo(D,rows,p);assert len(rows)==214 and not np.any(rem)
    st=monotonic();bs=[];arows={}
    for i in range(cap):
        base,ar=rational_rows(D,i,picks[i]);bs.append(base)
        assert np.array_equal(redrow(base,p),B[i]),('baseline',i)
        for ix,row in ar:
            assert np.array_equal(redrow(row,p),M[ix]),('angular',i,ix)
            arows[ix]=row
        if (i+1)%24==0:print('exact geometries',i+1,'angular pivots',len(arows),'seconds',round(monotonic()-st,1),flush=True)
    print('exact rows',len(bs),len(arows),'elapsed',round(monotonic()-st,1),flush=True)
    if cap==214:
        from clebsch_exact_detector import flint_types
        Z,R=flint_types()
        # Baseline accumulation with all Fourier denominators before solving the 214-square system.
        dens=[b*int(D['denominator']) for a,b in bs];dd=lcm(*dens)
        y=sum((int(n)*(dd//v)*a for n,v,(a,b) in zip(D['numerators'],dens,bs)),np.zeros(2400,dtype=object))
        y,dd=cleared([y],[dd])
        A=Z([list(map(int,arows[ii][0])) for ii in rows])
        sub=Z([[int(arows[ii][0][j]) for j in cols] for ii in rows])
        rr=R(sub.transpose()).solve(R(Z([[int(y[j])] for j in cols])),algorithm='dixon');nz,div=rr.numer_denom()
        got=nz.transpose()*A
        assert all(int(got[0,j])==int(div)*int(y[j]) for j in range(2400))
        co=[Q(-int(nz[k,0])*arows[ii][1],int(div)*dd) for k,ii in enumerate(rows)]
        cd=lcm(*(v.denominator for v in co));coeff=[str(int(c*cd)) for c in co]
        result=dict(prime_for_selection=p,pivot_rows=rows,pivot_columns=cols,angular_numerators=coeff,angular_denominator=str(cd),all_exact_identities=2400,angular_row_order='ensemble order, proportional single-mode groups in mode order, basis j excluding pivot a; R_(m,j) H_a - R_(m,a) H_j, H=BAS(h)/rho*(h)',fixed_source_weights='clebsch-regular-detector.json',angular_matrix_sha256=sha256(path.read_bytes()).hexdigest())
        print('verified exact rational adjustment across all 2400 columns, common denominator digits',len(str(cd)),flush=True)
        if save:(hc.HERE/'clebsch-nine-angular-exact.json').write_text(json.dumps(result,indent=2)+'\n')
    return bs,arows
if __name__=='__main__':calculation(int(sys.argv[1]) if len(sys.argv)>1 else 214,'--save' in sys.argv)
