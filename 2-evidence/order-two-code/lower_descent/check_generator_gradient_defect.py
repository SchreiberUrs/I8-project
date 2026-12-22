"""Test the one-term algebraic generator against the omitted gradient(F).

One exact nonzero evaluation is sufficient to prove that this uncompleted
representative is not closed under the full linearized spinorial derivative.
It is not a no-go: derivative-containing g04 terms can cancel this defect.
"""
import cubic_descent_engine as c
from fractions import Fraction as F
import numpy as np,json,time
e=c.e;x=c.x;root=c.root

def gradient(seed):
    meta=json.loads((root/'full_gradient_input.json').read_text(encoding='utf-8'))
    free=np.random.default_rng(seed).integers(-1,2,3003)
    vec=np.array([sum(int(F(v))*int(free[int(k)]) for k,v in meta['gradient_substitution'][str(j)].items()) for j in range(3630)],dtype=np.int64).reshape(11,330)
    return vec

def H12s():
    H=np.zeros((11,330,32),dtype=np.int64)
    for a in range(11):
        for j,inds in enumerate(e.fours):
            if a in inds:
                rem=tuple(v for v in inds if v!=a)
                H[a,j]=2*e.sign((a,)+rem)*int(np.prod(e.eta[list(rem)]))*(e.gm(rem)@e.s)
            else:H[a,j]=-int(np.prod(e.eta[list(inds)]))*(e.gm((a,)+inds)@e.s)
    return H

def main():
    start=time.time();H=H12s();U=c.bilinear_value(2);row=c.gamma_row(1);tests=[]
    for seed in (15000,15010,15020):
        DF=gradient(seed);W=c.weyl(seed+1);rho=c.fermion(seed+2)
        D=np.einsum('aj,bjk->abk',DF,H,optimize=True);D=-D+D.swapaxes(0,1)
        assert not np.any(e.T@np.array([D[a,b] for a,b in e.pairs]).reshape(-1))
        assert not np.any(e.Q@np.array([D[a,b] for a,b in e.pairs]).reshape(-1))
        A=np.einsum('cj,abj->cab',row,D,optimize=True)
        M=np.einsum('cj,abj->cab',row,rho,optimize=True)
        val=x.metric_contract(['ab','cad','ebf','cfde'],[U,A,M,W],e.eta,output='')
        val-=x.metric_contract(['ab','cad','ebf','cfde'],[U,M,A,W],e.eta,output='')
        tests.append({'seed':seed,'twelve_QJ_Fgradient_sector':int(val)})
    report={'status':'NONZERO_GRADIENT_DEFECT' if any(z['twelve_QJ_Fgradient_sector'] for z in tests) else 'SAMPLED_ZERO',
            'tests':tests,'normalization':'D_gradient rho=-partial_a H_b(F)s+partial_b H_a(F)s; H12=12H. Values are12QJ.',
            'meaning':'Nonzero disproves closure of the bare one-term J under full linearized Q. It does not disprove existence of its derivative completion.',
            'maximum_bound':x.maximum_bound,'seconds':time.time()-start}
    (root/'generator_gradient_defect.json').write_text(json.dumps(report,indent=2),encoding='utf-8');print(report,flush=True)
if __name__=='__main__':main()
