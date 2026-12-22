"""Does the fixed cubic z arise from a cubic six-form redefinition?

Restricted leading-field-degree test with k07=0, no lower-degree additions.
There are no scalar s^6 F^3 parameters. A cycle m15 in F^2 rho has
dimension31 and can be represented as U_ab times a vector of spinor degree3.
This script first certifies that full 31-dimensional domain, then tests
the F rho^2 and F^2 W parts of Qm15 against Z and zero, respectively.
"""
import cubic_descent_engine as c
import g04_fw2_basis as b
from contraction_graphs import graphs
from tensor_path_plan import plan
import numpy as np,json,time,sys
from pathlib import Path
from fractions import Fraction as Fr
e=c.e;x=c.x;root=Path(__file__).parent
U=c.bilinear_value(2)
B={p:c.bilinear_value(p) for p in [2,5,6]}

def contract(labs,ar,out='Da'):
    path,cost=plan(labs,[v.shape for v in ar],out,max_elements=10_000_000,max_work=300_000_000)
    x.cache[(','.join(labs)+'->'+out,tuple(v.shape for v in ar))]=path
    if not any('I' in lab for lab in labs):return x.metric_contract(labs,ar,e.eta,output=out)
    seen=set(out)|{'I'};aa=[]
    for lab,arr in zip(labs,ar):
        arr=arr.copy()
        for k,ch in enumerate(lab):
            if ch not in seen:
                seen.add(ch);shape=[1]*arr.ndim;shape[k]=11;arr*=e.eta.reshape(shape)
        aa.append(arr)
    return x.einsum(labs,aa,output=out)

def inner(item,F,rho,F2=None):
    p,r=item['family'];u,g,h,f,j=item['blocks']
    if r>=4:
        labs=[u,g+'I','D'+h+'I','D'+f,'D'+j];ar=[B[p],c.gamma_row(r),rho,F,F if F2 is None else F2]
    else:
        M=np.einsum('...j,Dabj->D...ab',c.gamma_row(r),rho,optimize=True)
        labs=[u,'D'+g+h,'D'+f,'D'+j];ar=[B[p],M,F,F if F2 is None else F2]
    val=contract(labs,ar)
    return np.einsum('ab,b,Db->Da',U,e.eta,val)

def inputs():
    path=root/'sixform_cubic_gauge_inputs.npz'
    if not path.exists():
        ff=[];rr=[];ss=[];ww=[]
        for i in range(36):
            ff.append(c.flux(np.random.default_rng(21000+4*i).integers(-1,2,330)))
            rr.append(c.fermion(21001+4*i));ss.append(c.fermion(21002+4*i));ww.append(c.weyl(21003+4*i))
        np.savez_compressed(path,F=ff,rho=rr,sigma=ss,W=ww)
    return np.load(path)

def qflux(R):
    rows=np.array([R[:,a,b] for a,b in e.pairs]).transpose(1,0,2).reshape(len(R),1760)
    return np.array([c.flux(e.Q@v) for v in rows])

def Zvalue(F,R,S):
    out=np.zeros((len(F),11),dtype=np.int64)
    for item in c.terms:
        p,r,t=item['ranks'];u,f,g,h,j,k=item['blocks']
        MR=np.einsum('...i,Dabi->D...ab',c.gamma_row(r),R,optimize=True)
        MS=np.einsum('...i,Dabi->D...ab',c.gamma_row(t),S,optimize=True)
        SR=np.einsum('...i,Dabi->D...ab',c.gamma_row(r),S,optimize=True)
        RS=np.einsum('...i,Dabi->D...ab',c.gamma_row(t),R,optimize=True)
        labs=[u,'D'+f,'D'+g+h,'D'+j+k]
        val=contract(labs,[B[p],F,MR,MS])-contract(labs,[B[p],F,SR,RS])
        out+=int(item['c'])*np.einsum('ab,b,Db->Da',U,e.eta,val)
    return out

def main():
    start=time.time();data=inputs();F=data['F'];R=data['rho'];S=data['sigma'];W=data['W']
    meta=root/'sixform_cubic_gauge_domain.json';arr=root/'sixform_cubic_gauge_domain.npz'
    if not meta.exists():
        basis=[];patterns=[];values=[]
        for p,r in [(2,1),(2,3),(5,0),(5,2),(6,1),(6,3),(5,4),(2,5)]:
            for n,labs in enumerate(graphs([p,r,2,4,4],[(1,2)],free_count=1)):
                item={'family':[p,r],'blocks':labs}
                try:val=inner(item,F,R).reshape(-1)
                except ValueError:continue
                if b.insert(val,basis):
                    patterns.append(item);values.append(val)
                    print('domain',len(basis),'family',p,r,'n',n,'sec',time.time()-start,flush=True)
                    (root/'sixform_cubic_gauge_progress.json').write_text(json.dumps({'rank':len(basis),'patterns':patterns,'seconds':time.time()-start},indent=2),encoding='utf-8')
                if len(basis)==31:break
            print('family completed',p,r,'rank',len(basis),'seconds',time.time()-start,flush=True)
            if len(basis)==31:break
        report={'status':'COMPLETE' if len(basis)==31 else 'INCOMPLETE','dimension_bound':31,'rank':len(basis),
                'patterns':patterns,'pivot_rows':[i for i,v in basis],'prime':b.prime,'seconds':time.time()-start}
        meta.write_text(json.dumps(report,indent=2),encoding='utf-8');np.savez_compressed(arr,values=values)
    report=json.loads(meta.read_text(encoding='utf-8'));assert report['rank']==31
    if '--replay' in sys.argv:
        saved=np.load(arr)['values']
        for i,item in enumerate(report['patterns']):
            assert np.array_equal(inner(item,F,R).reshape(-1),saved[i]),('domain',i)
    # These are QF, while Wmat*s is 2Q_W rho; multiply the first sector by2.
    QR=qflux(R);QS=qflux(S);D=np.array([np.einsum('abij,j->abi',c.Wmat(w),e.s) for w in W])
    target=2*Zvalue(F,R,S);columns=[]
    for j,item in enumerate(report['patterns']):
        # Q(m)=Q(F F)*rho + F F*Qrho. Polarize the two odd factors.
        qr=inner(item,QR,S,F)+inner(item,F,S,QR)-inner(item,QS,R,F)-inner(item,F,R,QS)
        qw=inner(item,F,D)
        columns.append(np.concatenate([2*qr.reshape(-1),qw.reshape(-1)]))
        print('image',j+1,'sec',time.time()-start,flush=True)
    values=np.array(columns);rhs=np.concatenate([target.reshape(-1),np.zeros(target.size,dtype=np.int64)])
    bs=[]
    for v in values:b.insert(v,bs)
    rank=len(bs);aug=b.insert(rhs,bs)
    result={'status':'MODULAR_SCREEN_ONLY',
            'domain_rank':31,'image_rank':rank,'augmented_rank':len(bs),'prime':b.prime,
            'scope':__doc__,'seconds':time.time()-start,'maximum_bound':x.maximum_bound}
    (root/'sixform_cubic_gauge_result.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
    if '--replay' in sys.argv:
        old=np.load(root/'sixform_cubic_gauge_images.npz')
        assert np.array_equal(values,old['values']) and np.array_equal(rhs,old['target'])
        (root/'sixform_cubic_gauge_replay.json').write_text(json.dumps({'status':'PASS','domain_columns':31,'image_columns':31,'target_regenerated':True,'seconds':time.time()-start},indent=2),encoding='utf-8')
    np.savez_compressed(root/'sixform_cubic_gauge_images.npz',values=values,target=rhs)
    print(result,flush=True)
if __name__=='__main__':main()
