"""Direct off-shell metric and spin-connection variation at fresh routes for the metric--gravitino Hessian."""
import argparse
from B21_common import WORK,controls,record,timing,perf_counter,json
from B21_frame import base,geometry,ETA,I32,Z32
from B21_hessian import HS,Z,dual,subsets
from B21_fermion import ZERO,flat,shaped,apply_integer,matrices
from B21_cubic_frames import coordinate_waves,differential
from B21_cubic_check import four
from B21_kernels import IDX
from B21_cartesian_check import read_chosen
from B21_metric_spin import OPEN
from A0012_physical_kernels import free
from A0022_boson_tree import trace,dualform,accum
from flint import fmpq_mat,fmpq

def direct(bg,fr,W,p0,H,k,scope):
    ks=subsets(scope);X,dT=differential(bg,fr,[W,W],H);dB={};dE={};dV={}
    for m in ks:
        ss=subsets(m);dB[m]=sum((fr.B[s]*X[m^s] for s in ss),start=Z)
        dE[m]=-sum((X[s]*fr.E[m^s] for s in ss),start=Z)
        dV[m]=sum(bg.V[s]*trace(bg.inv[m^s]*H)/2 for s in ss)
    gamma=[fmpq_mat(g.toarray().tolist()) for g in free()[1]]
    blades={(a,b):(gamma[dual[a]]*gamma[dual[b]]-ETA[a,b]*I32)/2 for a in range(11) for b in range(a+1,11)}
    G={};dO={};col=fmpq_mat(11,1,k);L={};dL={};dG={}
    for m in ks:
        for mu in range(11):
            G[m,mu]=fmpq_mat(11,11,[bg.G[m][i,11*mu+j] for i in range(11) for j in range(11)]) if m else Z
            hmu=fmpq_mat(11,1,[H[i,mu] for i in range(11)])
            dG[m,mu]=bg.inv[m]*(k[mu]*H+hmu*col.transpose()-col*hmu.transpose())/2-sum(
                (bg.inv[s]*H*G[m^s,mu] for s in subsets(m)),start=Z)
            L[m,mu]=bg.P[m][mu]*fr.B[m]+sum((G[s,mu]*fr.B[m^s] for s in subsets(m)),start=Z)
            dL[m,mu]=(k[mu]+bg.P[m][mu])*dB[m]+sum((dG[s,mu]*fr.B[m^s]+G[s,mu]*dB[m^s] for s in subsets(m)),start=Z)
            om=ETA*sum((dE[s]*L[m^s,mu]+fr.E[s]*dL[m^s,mu] for s in subsets(m)),start=Z)
            assert not om+om.transpose()
            dO[m,mu]=sum((om[a,b]*v for (a,b),v in blades.items() if om[a,b]),start=Z32)
    P=matrices({m:fr.flux[m] for m in ks});dF={m:{} for m in ks}
    for s in ks:
        for bit,z in dualform(bg.F.get(s,{})).items():
            _,var=four(fr,dB,IDX[bit],scope^s)
            for t,f in var.items():accum(dF[s|t],f,z)
    dP=matrices(dF);T={};D={};dD={};Q={};dQ={};Y={};dY={};VB={};dVB={}
    for m in ks:
        ss=subsets(m);w=W[m];T[m]=sum((fr.B[s]*W[m^s] for s in ss),start=ZERO)
        for j in range(11):
            D[m,j]=(p0[j]+bg.P[m][dual[j]])*w+sum((W[m^s]*fr.spin[s,dual[j]].transpose() for s in ss if (s,dual[j]) in fr.spin),start=ZERO)
            dD[m,j]=sum((W[m^s]*dO[s,dual[j]].transpose() for s in ss),start=ZERO)
            Q[m,j]=sum((fr.B[s]*D[m^s,j] for s in ss),start=ZERO)
            dQ[m,j]=sum((dB[s]*D[m^s,j]+fr.B[s]*dD[m^s,j] for s in ss),start=ZERO)
        v=[ZERO+ZERO for a in range(11)];dv=[ZERO+ZERO for a in range(11)]
        for s in ss:
            t=m^s
            for i in range(11):
                for j in range(11):
                    b=fr.B[s][i,j];db=dB[s][i,j]
                    if b:v[i]+=b*Q[t,j];dv[i]+=b*dQ[t,j]
                    if db:dv[i]+=db*Q[t,j]
        def kernel(vectors):
            z=fmpq_mat(11*352,1,[x for a in vectors for x in a.entries()]);num,den=z.numer_denom()
            return shaped(fmpq_mat(flat()[2]*num)/den)
        Y[m]=kernel(v)-sum((apply_integer(*P[s],T[m^s]) for s in ss if s in P),start=ZERO)/4
        dY[m]=kernel(dv)-sum((apply_integer(*P[s],dT[0][m^s]) for s in ss if s in P),start=ZERO)/4
        dY[m]-=sum((apply_integer(*dP[s],T[m^s]) for s in ss if s in dP),start=ZERO)/4
        VB[m]=sum((bg.V[s]*fr.B[m^s].transpose() for s in ss),start=Z)
        dVB[m]=sum((dV[s]*fr.B[m^s].transpose()+bg.V[s]*dB[m^s].transpose() for s in ss),start=Z)
    return sum((dVB[s]*Y[scope^s]+VB[s]*dY[scope^s] for s in ks),start=ZERO)

def main(verify):
    controls();tic=perf_counter();bg=base();fr=geometry(bg);W=coordinate_waves()
    ps=json.loads((WORK/'B21-site.json').read_bytes())['momenta'][-2:];cases=[(0,0),(1,1),(0,32),(1,3),(0,35),(1,64)]
    ids={12*(2*m+l)+j for l,m in cases for j in range(12)};data=read_chosen(OPEN,[352]*(256*12),ids)
    answers=[]
    for n,(l,m) in enumerate(cases):
        controls();H=Z+Z;hs=[((a*17+3*n+5)%13)-6 for a in range(66)]
        for z,(a,b) in zip(hs,HS):H[a,b]=z;H[b,a]=z
        k=[((a*7+2*n+3)%11)-5 for a in range(11)]
        ext=direct(bg,fr,W[l],ps[l],H,k,m).entries();expected=[fmpq(0)]*352
        for j,sc in enumerate([1]+k):
            if not sc:continue
            d,rr=data[12*(2*m+l)+j]
            for i,row in enumerate(rr):expected[i]+=fmpq(sc*sum(q*hs[b] for b,q in row.items()),d)
        assert ext==expected and any(ext),(l,m)
        answers.append([l,m,k,sum(bool(q) for q in ext),str(sum(ext))])
    res=dict(direct_Frechet_Euler_vectors=answers,exact_Cartesian_scalar_checks=352*len(answers),
        method='Directly varies the stationary RS equation on a fresh Fourier mode. The spin connection is reconstructed from delta(E(dB+Gamma B)); the flux variation is obtained by differentiating its four separate frame columns. Every one of the 352 canonical response coordinates is compared at each probe.')
    print(record('metric-spin-check',res,verify),len(answers),flush=True);timing('metric-spin-check',dict(wall_seconds=perf_counter()-tic),verify)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');main(p.parse_args().verify)

