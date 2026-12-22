"""Replay tiny k07 certificates, including independent integer contractions."""
import certify_k07_injectivity as a
from replay_cubic_certificate import modrank
from fractions import Fraction as F
from itertools import permutations
import numpy as np,json,time
root=a.root;c=a.c;e=c.e

def det3(A):
    return sum((-1)**sum(p[i]>p[j] for i in range(3) for j in range(i+1,3))*int(A[0,p[0]])*int(A[1,p[1]])*int(A[2,p[2]]) for p in permutations(range(3)))

def independent(Ff,R,W=None):
    """Factorized int64 sums, separate from the graph contraction engine."""
    U=a.B[2];eta=e.eta
    def met(labs,ar,out):
        seen=set(out);arr=[]
        for lab,v in zip(labs,ar):
            v=v.copy()
            for j,ch in enumerate(lab):
                if ch not in seen:
                    seen.add(ch);sh=[1]*v.ndim;sh[j]=11;v*=eta.reshape(sh)
            arr.append(v)
        # Conservative absolute sum bound; all work here is signed int64.
        bound=1
        for v in arr:bound*=int(np.max(np.abs(v)))
        for ch in set(''.join(labs))-set(out):bound*=11
        assert bound<2**63
        return np.einsum(','.join(labs)+'->'+out,*arr,optimize=True)
    M=np.einsum('i,abi->ab',e.s@e.CC,R)
    if W is not None:
        Z=met(['ab','dfab'],[U,W],'df')
        return int(met(['cd','ef','ce','df'],[U,U,M,Z],''))
    Z=met(['ab','abgh'],[U,Ff],'gh')
    first=met(['cd','ef','ce','gh','dfgh'],[U,U,M,Z,Ff],'')
    V=np.einsum('ji,abi->jab',c.gamma_row(1),R)
    L=met(['ab','jab'],[U,V],'j')
    Z2=met(['cd','cdej'],[U,Ff],'ej')
    third=met(['efghij','ef','gh','ij'],[a.B[6],M,Z,Z],'')
    B5F=met(['efghi','fghi'],[a.B[5],Ff],'e')
    second=met(['j','ej','e'],[L,Z2,B5F],'')
    return np.array([first,second,third],dtype=np.int64)

def main():
    start=time.time();m=json.loads((root/'k07_injectivity_certificate.json').read_text());dims=json.loads((root/'k07_character_bounds.json').read_text())
    assert dims['status']=='PASS_EXACT_CHARACTER_COUNTS'
    assert m['status']=='CERTIFIED_NO_LEADING_K07'
    data=a.input_data();Ff,R,S,W,D=[data[k] for k in ['F','R','S','W','QRW2']]
    QF=a.qflux(R);QS=a.qflux(S)
    for sector,dim in [('Wrho',1),('F2rho',3)]:
        patterns=m['sectors'][sector]['patterns'];saved=np.load(root/('k07_'+sector+'_certificate.npz'))
        vals=np.array([a.evaluate(it,Ff,R,W if sector=='Wrho' else None) for it in patterns]).T
        assert np.array_equal(vals,saved['domain_values']) and modrank(vals)==dim
        for i in range(len(Ff)):
            independent_value=independent(Ff[i],R[i],W[i] if sector=='Wrho' else None)
            assert np.array_equal(np.atleast_1d(independent_value),vals[i]),(sector,i)
        columns=[]
        for it in patterns:
            if sector=='Wrho':columns.append(a.evaluate(it,Ff,D,W))
            else:
                odd=2*(a.evaluate(it,QF,S,F2=Ff)+a.evaluate(it,Ff,S,F2=QF)-a.evaluate(it,QS,R,F2=Ff)-a.evaluate(it,Ff,R,F2=QS))
                columns.append(np.concatenate([odd,a.evaluate(it,Ff,D)]))
        assert np.array_equal(np.array(columns).T,saved['closure_matrix'])
    A=np.load(root/'k07_F2rho_certificate.npz')['closure_matrix']
    v=np.array([8,0,1],dtype=np.int64)
    assert not np.any(A[:12]@v)
    assert modrank(A[:12])==2
    nonzero=int(A[12]@v);assert nonzero==-57344
    minor=A[[0,1,12]];det=det3(minor);assert det
    report={'status':'PASS_EXACT_K07_REPLAY','cubic_odd_kernel':[8,0,1],
      'cubic_Weyl_on_kernel':nonzero,'cubic_injective_minor_rows':[0,1,12],
      'cubic_injective_minor':minor.tolist(),'cubic_injective_minor_determinant':str(det),
      'quadratic_nonzero_2Q_value':4096,'factorized_integer_cases_each':len(Ff),
      'conclusion':'Within the stated local polynomial engineering-dimension ansatz, k07 vanishes on the cone and can be removed off the cone by a six-form gauge term.',
      'seconds':time.time()-start}
    (root/'k07_exact_replay.json').write_text(json.dumps(report,indent=2));print(report,flush=True)
if __name__=='__main__':main()
