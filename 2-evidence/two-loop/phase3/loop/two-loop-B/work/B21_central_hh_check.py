"""Direct two-metric Fourier variations of the curved RS action, plus fresh off-shell Einstein Euler vectors."""
import argparse
from B21_common import WORK,controls,record,timing,perf_counter,json
from B21_frame import I,ETA,Z32
from B21_hessian import HS,subsets,Z,dual
from B21_fermion import ZERO,flat,shaped
from B21_pair_sources import spin_blades,IJ
from B21_pair_hh_spin import OUT as SPIN,fold
from B21_pair_hh_einstein import background,fork,probe,OUT as FULL
from B21_cartesian_check import read_chosen
from B21_cubic_frames import coordinate_waves
from flint import fmpq,fmpq_mat

def action(bg,W,ps,mask,A,k,B,r):
    ids=[j for j in range(5) if mask>>j&1];bit=1<<len(ids);top=4*bit-1
    orig={m:sum(1<<j for idx,j in enumerate(ids) if m>>idx&1) for m in range(bit)}
    x=fork(bg);x.n=len(ids)+2
    x.P=[tuple(bg.P[orig[m%bit]][i]+(k[i] if m&bit else 0)+(r[i] if m&(2*bit) else 0) for i in range(11)) for m in range(4*bit)]
    b={0:I};e={0:I};gm={};sp={};left={};xx={};q={};Y={};VB={};J={}
    sb=spin_blades().entries();blade=[fmpq_mat(32,32,sb[1024*j:1024*(j+1)]) for j in range(55)]
    for m in range(top+1):
        ss=subsets(m)
        if m:
            x.h[m]=(bg.h[orig[m]] if m<bit else A if m==bit else B if m==2*bit else Z);x.c[m]={};x.refresh(m)
            b[m]=(x.inv[m]*ETA-sum((b[s]*b[m^s] for s in ss if s and s!=m),start=Z))/2
            e[m]=-sum((e[m^s]*b[s] for s in ss if s),start=Z)
        for mu in range(11):
            gm[m,mu]=fmpq_mat(11,11,[x.G[m][i,11*mu+j] for i in range(11) for j in range(11)]) if m else Z
            left[m,mu]=x.P[m][mu]*b[m]+sum((gm[s,mu]*b[m^s] for s in ss if gm[s,mu] and b[m^s]),start=Z)
            omega=ETA*sum((e[s]*left[m^s,mu] for s in ss if e[s] and left[m^s,mu]),start=Z)
            assert not omega+omega.transpose()
            sp[m,mu]=sum((omega[a,c]*blade[j] for j,(a,c) in enumerate(IJ) if omega[a,c]),start=Z32)
        current=W[1][orig[m]] if m<bit else ZERO
        for j in range(11):
            xx[m,j]=(ps[1][j]+x.P[m][dual[j]])*current+sum((W[1][orig[m^s]]*sp[s,dual[j]].transpose() for s in ss
                 if m^s<bit and W[1][orig[m^s]] and sp[s,dual[j]]),start=ZERO)
            q[m,j]=sum((b[s]*xx[m^s,j] for s in ss if b[s] and xx[m^s,j]),start=ZERO)
        v=[ZERO+ZERO for i in range(11)]
        for s in ss:
            t=m^s
            for i in range(11):
                for j in range(11):
                    z=b[s][i,j]
                    if z and q[t,j]:v[i]+=z*q[t,j]
        vec=fmpq_mat(11*352,1,[z for a in v for z in a.entries()]);num,den=vec.numer_denom()
        Y[m]=shaped(fmpq_mat(flat()[2]*num)/den)
        VB[m]=sum((x.V[s]*b[m^s].transpose() for s in ss if x.V[s] and b[m^s]),start=Z)
        J[m]=sum((VB[s]*Y[m^s] for s in ss if VB[s] and Y[m^s]),start=ZERO)
    return sum((sum(a*c for a,c in zip(W[0][orig[s]].entries(),J[top^s].entries())) for s in range(bit)),fmpq(0))

def main(verify):
    controls();tic=perf_counter();bg,rr=background();W=coordinate_waves();ps=json.loads((WORK/'B21-site.json').read_bytes())['momenta'][-2:]
    masks=(0,1,3,4,20);s=read_chosen(SPIN,[66]*(32*12),{12*m+j for m in masks for j in range(12)})
    h=read_chosen(FULL,[66]*(32*78),{78*m+j for m in masks for j in range(78)});checks=[]
    for n,m in enumerate(masks):
        controls();A=Z+Z;B=Z+Z
        ha=[(int((i*7+n*3+2)%13)-6 if i%3!=0 else 0) for i in range(66)]
        hb=[(int((i*11+n*5+3)%17)-8 if i%4!=2 else 0) for i in range(66)]
        for av,bv,(i,j) in zip(ha,hb,HS):A[i,j]=A[j,i]=av;B[i,j]=B[j,i]=bv
        k=[((i*11+n*3+2)%9)-4 for i in range(11)]
        r=[-k[i]-bg.P[32+m][i] for i in range(11)]
        direct=action(bg,W,ps,m,A,k,B,r)
        def apply(tab,offset,coeffs):
            ans=[fmpq(0) for i in range(66)]
            for j,co in enumerate(coeffs):
                if not co:continue
                d,rows=tab[offset+j]
                for i,row in enumerate(rows):ans[i]+=fmpq(co*sum(z*ha[a] for a,z in row.items()),d)
            return ans
        sv=apply(s,12*m,[1,*k]);hv=apply(h,78*m,[1,*k,*(k[i]*k[j] for i,j in HS)])
        expect=sum(a*b for a,b in zip(sv,hb));assert direct==expect and direct,(m,str(direct),str(expect))
        e=fold(probe(bg,rr,A,k,m)[m|96]);assert [a+b for a,b in zip(sv,e)]==hv,('fresh Euler vector',m)
        checks.append([m,k,str(direct),sum(bool(z) for z in e)])
    res=dict(two_metric_RS_Taylor_checks_and_graviton_probes=checks,independent_Einstein_vector_coordinates=66*len(checks),
        definition='Evaluate the original curved first-order RS action with two additional independently labelled metric Fourier waves and fixed coordinate W0,W1; no adjoint metric, open mixed Hessian, stationary matter equation or integrated stress identity is used in this derivation. The remaining Einstein part is compared at each of 66 output coordinates with fresh off-shell Einstein variations at new momenta.')
    print(record('central-HH-Cartesian-check',res,verify),len(checks),flush=True);timing('central-HH-Cartesian-check',dict(wall_seconds=perf_counter()-tic),verify)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');main(p.parse_args().verify)

