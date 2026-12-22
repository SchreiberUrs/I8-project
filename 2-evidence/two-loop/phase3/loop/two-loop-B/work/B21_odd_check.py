"""Independent dense metric, form and Majorana matrix products for mixed odd-switch triangles."""
import argparse
from functools import cache
from B21_common import WORK,controls,record,timing,perf_counter,json
from B21_hessian import HS,dual
from B21_kernels import EYE,dC
from B21_form import OPEN as PURE
from B21_metric_spin import OPEN as SH
from B21_mixed import OPEN as MIX
from B21_fermion import flat
from B21_cartesian_check import read_chosen
from A0012_physical_kernels import free
from flint import fmpz_mat,fmpq

def main(verify):
    tic=perf_counter();doc=json.loads((WORK/'B21-all-odd-metric.json').read_bytes());chosen={}
    for row in doc['Cartesian_contraction_holdouts']:
        v,m,l,f,key,n,d=row;chosen.setdefault((v,l,f),row)
    assert any(z[3]==0 for z in chosen.values())
    wanted=[set(),set(),set()];cases=[]
    for v,m,l,f,key,n,d in chosen.values():
        cden,rd=divmod(key,11);bden,c=divmod(cden,11);a,b=divmod(bden,12)
        lm=m if l==0 else 127^v^m;rm=127^v^lm;ai=89*v+(12+a if f==1 else 1+a)
        bi=128*l+lm if f==1 else 12*(2*lm+l)+(0 if b==11 else 1+b);ci=128*(1-l)+rm
        wanted[0].add(ai);wanted[2 if f else 1].add(bi);wanted[2].add(ci)
        cases.append((v,m,l,f,a,b,c,rd,ai,bi,ci,fmpq(n,d)))
    tables=[read_chosen(file,[nr]*count,w) for file,nr,count,w in zip((PURE,SH,MIX),(165,352,330),(89*128,12*256,256),wanted)]
    @cache
    def mat(tab,ix,nr,nc):
        d,rr=tables[tab][ix];z=[0]*(nr*nc)
        for i,row in enumerate(rr):
            for j,v in row.items():z[nc*i+j]=v
        return fmpz_mat(nr,nc,z),d
    gc=fmpz_mat(free()[0].toarray().tolist());gh=fmpz_mat(66,66)
    for i,(a,b) in enumerate(HS):
        j=HS.index(tuple(sorted((dual[a],dual[b]))));gh[i,j]=9*(1+(a==b))
        if dual[a]==b:
            for j,(t,u) in enumerate(HS):
                if dual[t]==u:gh[i,j]-=2
    @cache
    def sc(ix,d):
        op,den=mat(2,ix,330,352)
        return op.transpose()*fmpz_mat(dC(EYE[dual[d]]).toarray().tolist())*gc,den
    out=[]
    for v,m,l,f,a,b,c,rd,ai,bi,ci,want in cases:
        controls();A,da=mat(0,ai,165,165 if f else 66)
        if not f:A=-A.transpose()
        B,db=sc(bi,b) if f else mat(1,bi,352,66)
        C,dc=sc(ci,c);R=fmpz_mat(flat()[1][rd].toarray().tolist())
        p=R.transpose()*B*(gc if f else gh)*A*gc
        q=fmpq(-sum(z*w for z,w in zip(p.entries(),C.entries())),da*db*dc*(1 if f else 9))
        assert q==want and q,(v,m,l,f,want,q)
        out.append([v,m,l,f,a,b,c,rd,str(q)])
    res=dict(independent_dense_sews=out,definition='An independent sequence of full integer matrices contracts the 352-dimensional Majorana numerator, the form inverse and, where applicable, the trace-subtracted 66-dimensional graviton inverse. Each form switch is rebuilt from its open four-form Pauli variation and the actual exterior derivative on a lowered three-form.')
    print(record('odd-metric-Cartesian-check',res,verify),len(out),flush=True)
    timing('odd-metric-Cartesian-check',dict(wall_seconds=perf_counter()-tic),verify)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');main(p.parse_args().verify)

