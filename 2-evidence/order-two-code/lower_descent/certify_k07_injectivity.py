"""Exact small-domain tests of the lowest seven-form correction.

Saturate independently counted domain dimensions, then exhibit injective
closure evaluations. A nonzero minor suffices; no target unisolvence is
needed. Engineering dimensions and the leading-field-degree filtration
are separate assumptions recorded in the report.
"""
import cubic_descent_engine as c
from sixform_cubic_gauge_probe import contract, qflux
from gradient_scalar_gauge_probe import insert, prime
from contraction_graphs import graphs
from replay_cubic_certificate import modrank
from fractions import Fraction as Fr
from itertools import combinations_with_replacement
import numpy as np,json,time,sys
root=c.root;e=c.e
B={p:c.bilinear_value(p) for p in [2,5,6]}

def evaluate(it,F,R,W=None,F2=None):
    p,q,t,r=it['family'];u,v,z,g,h,*tail=it['blocks']
    labs=[u,v,z,g+'I','D'+h+'I'];ar=[B[p],B[q],B[t],c.gamma_row(r),R]
    if W is None:
        labs+=['D'+tail[0],'D'+tail[1]];ar+=[F,F if F2 is None else F2]
    else:
        labs+=['D'+tail[0]+tail[1]];ar+=[W]
    return contract(labs,ar,out='D')

def input_data():
    path=root/'k07_exact_inputs.npz'
    if path.exists():return np.load(path)
    F=[];R=[];S=[];W=[];QR=[]
    for i in range(12):
        seed=102000+4*i
        F.append(c.flux(np.random.default_rng(seed).integers(-1,2,330)))
        R.append(c.fermion(seed+1));S.append(c.fermion(seed+2));w=c.weyl(seed+3);W.append(w)
        QR.append(np.einsum('abij,j->abi',c.Wmat(w),e.s))
    np.savez_compressed(path,F=F,R=R,S=S,W=W,QRW2=QR)
    return np.load(path)

def main():
    start=time.time();limit=float(sys.argv[1]) if len(sys.argv)>1 else 900
    data=input_data();F,R,S,W,D=[data[k] for k in ['F','R','S','W','QRW2']]
    QF=qflux(R);QS=qflux(S);report={'status':'IN_PROGRESS','prime':prime,'sectors':{}}
    for sector,dim in [('Wrho',1),('F2rho',3)]:
        path=root/('k07_'+sector+'_basis.json');values=[];patterns=[];basis=[]
        if path.exists():
            old=json.loads(path.read_text());patterns=old['patterns']
            values=[evaluate(it,F,R,W if sector=='Wrho' else None) for it in patterns]
            for v in values:assert insert(v,basis)
        families=[]
        for fam in combinations_with_replacement([2,5,6],3):
            for r in range(4):
                if (sum(fam)+r)%2==0:families.append((*fam,r))
        families.sort(key=lambda f:(sum(f),max(f[:3]),f))
        for fam in families:
            if len(basis)==dim:break
            if time.time()-start>limit:break
            degrees=list(fam)+[2]+([2,2] if sector=='Wrho' else [4,4])
            forbidden=[(3,4)]+([(5,6)] if sector=='Wrho' else [])
            # U contracted with U vanishes identically at the generic point.
            forbidden += [(a,b) for a in range(3) for b in range(a+1,3) if fam[a]==fam[b]==2]
            items=list(graphs(degrees,forbidden,free_count=0))
            np.random.default_rng(103000+sum(fam)).shuffle(items)
            print(sector,'family',fam,'patterns',len(items),'rank',len(basis),flush=True)
            for j,labs in enumerate(items):
                if time.time()-start>limit:break
                it={'family':list(fam),'blocks':labs}
                try:v=evaluate(it,F,R,W if sector=='Wrho' else None)
                except ValueError:continue
                if insert(v,basis):
                    patterns.append(it);values.append(v)
                    path.write_text(json.dumps({'rank':len(basis),'dimension':dim,'patterns':patterns},indent=2))
                    print('new',sector,len(basis),'at',j,'sec',time.time()-start,flush=True)
                    if len(basis)==dim:break
        if len(basis)!=dim:
            report['sectors'][sector]={'status':'INCOMPLETE_BASIS','rank':len(basis),'dimension':dim};break
        columns=[];parts=[]
        for it in patterns:
            if sector=='Wrho':
                # Set all other free jets to zero: only W*Q_Wrho remains.
                v=evaluate(it,F,D,W);columns.append(v);parts.append(v)
            else:
                odd=2*(evaluate(it,QF,S,F2=F)+evaluate(it,F,S,F2=QF)
                       -evaluate(it,QS,R,F2=F)-evaluate(it,F,R,F2=QS))
                bos=evaluate(it,F,D)
                columns.append(np.concatenate([odd,bos]));parts.append(odd)
        A=np.array(columns,dtype=np.int64).T;rank=modrank(A)
        assert rank<=dim
        vals=np.array(values).T;assert modrank(vals)==dim
        result={'status':'CERTIFIED_INJECTIVE' if rank==dim else 'NOT_CERTIFIED',
                'dimension':dim,'domain_rank':dim,'closure_rank_lower_bound':rank,
                'first_sector_rank':modrank(np.array(parts).T),'patterns':patterns,
                'closure_matrix':A.tolist(),'normalization':'2 Q_linear; Q_Wrho=Wmat(W)*s/2',
                'domain_pivot_cases':[p for p,b in basis]}
        report['sectors'][sector]=result
        np.savez_compressed(root/('k07_'+sector+'_certificate.npz'),domain_values=vals,closure_matrix=A)
        print('CERT',sector,result,flush=True)
    report['status']='CERTIFIED_NO_LEADING_K07' if len(report['sectors'])==2 and all(v['status']=='CERTIFIED_INJECTIVE' for v in report['sectors'].values()) else 'PARTIAL'
    report['seconds']=time.time()-start;report['maximum_binary64_bound']=c.x.maximum_bound
    report['scope']=__doc__;report['limits']='Local covariant polynomial classical on-shell jet ansatz of engineering dimension7/2; absence of degree1 and other degree2 sectors must be certified separately. This does not settle full I8 consistency or all changes to higher seven-form components.'
    (root/'k07_injectivity_certificate.json').write_text(json.dumps(report,indent=2));print(report['status'],report['seconds'],flush=True)
if __name__=='__main__':main()
