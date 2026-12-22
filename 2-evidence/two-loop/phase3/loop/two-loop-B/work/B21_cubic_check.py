"""Independent directional derivative of the five-leg curved Pauli tensor at selected cubic entries."""
import argparse
from functools import cache
import gzip
from B21_common import WORK,controls,record,timing,perf_counter,json
from B21_cubic import path,periods
from B21_cubic_frames import coordinate_waves,differential
from B21_frame import base,geometry,ETA
from B21_hessian import subsets,HS,metric_column,Z
from B21_kernels import C4,IDX
from B21_fermion import ZERO
from A0022_boson_tree import exterior,accum,trace
from A0012_physical_kernels import pauli_templates,csr
from flint import fmpq


def four(fr,dB,b,limit):
    ks=subsets(limit);v={m:({0:fmpq(1)} if not m else {}) for m in ks};d={m:{} for m in ks}
    for ax in C4[b]:
        bs={m:{1<<i:fr.B[m][i,ax] for i in range(11) if fr.B[m][i,ax]} for m in ks}
        ds={m:{1<<i:dB[m][i,ax] for i in range(11) if dB[m][i,ax]} for m in ks}
        vv={};dd={}
        for m in ks:
            a={};b={}
            for s in subsets(m):
                t=m^s
                if v[s] and bs[t]:accum(a,exterior(v[s],bs[t]))
                if d[s] and bs[t]:accum(b,exterior(d[s],bs[t]))
                if v[s] and ds[t]:accum(b,exterior(v[s],ds[t]))
            vv[m]=a;dd[m]=b
        v,d=vv,dd
    return v,d


def main(verify):
    controls();tic=perf_counter();samples=[]
    for kk in (0,52,66):
        for line in gzip.decompress(path(kk).read_bytes()).splitlines():
            w=line.split()
            if w[0]==b'q':
                h,leg,m,i,j,n,d=map(int,w[1:]);samples.append((h,leg,m,i,j,fmpq(n,d)))
    assert len(samples)>12
    # One nonzero per independent direction, spinor, mask; preserve all probe types without duplicate work.
    picks={}
    for h,leg,m,i,j,val in samples:picks.setdefault((h,leg,m),(i,j,val))
    bg=base();fr=geometry(bg);W=coordinate_waves()
    _,fs,aa,bb,w=pauli_templates();tab=csr(352*fs+bb,aa,w,(330*352,352))
    @cache
    def pairs(bit,b):
        t=352*IDX[bit]+b;i,j=tab.indptr[t:t+2]
        return [(int(a),int(w)) for a,w in zip(tab.indices[i:j],tab.data[i:j])]
    out=[]
    for h in sorted({v[0] for v in picks}):
        H=metric_column(h) if h<66 else ETA;X,_=differential(bg,fr,W,H)
        dB={m:sum((fr.B[s]*X[m^s] for s in subsets(m)),start=Z) for m in range(128)}
        tr=[trace(bg.inv[m]*H)/2 for m in range(128)]
        dV=[sum(bg.V[s]*tr[m^s] for s in subsets(m)) for m in range(128)]
        for (hh,j,m),(blade,xi,want) in picks.items():
            if h!=hh:continue
            controls();ff,df=four(fr,dB,blade,m);ks=subsets(m)
            f={};d={};T={};dt={}
            for a in ks:
                v={};dv={}
                for s in subsets(a):
                    t=a^s
                    if ff[t]:
                        if bg.V[s]:accum(v,ff[t],bg.V[s])
                        if dV[s]:accum(dv,ff[t],dV[s])
                    if df[t] and bg.V[s]:accum(dv,df[t],bg.V[s])
                f[a]=v;d[a]=dv
                T[a]=sum((fr.B[s]*W[j][a^s] for s in subsets(a)),start=ZERO).entries()
                dt[a]=sum((dB[s]*W[j][a^s] for s in subsets(a)),start=ZERO).entries()
            val=fmpq(0);vr,sp=divmod(xi,32)
            for s in ks:
                for a in subsets(m^s):
                    b=m^s^a
                    for i in range(11):
                        bv=fr.B[b][i,vr];db=dB[b][i,vr]
                        if not bv and not db:continue
                        for bit in set(f[s])|set(d[s]):
                            q=f[s].get(bit,0);dq=d[s].get(bit,0);ls=pairs(bit,32*i+sp)
                            t=sum((w*T[a][e] for e,w in ls),fmpq(0))
                            u=sum((w*dt[a][e] for e,w in ls),fmpq(0))
                            val+=(bv*dq+db*q)*t+bv*q*u
            assert val==want,(h,j,m,blade,xi,val,want)
            out.append([h,j,m,blade,xi,str(val)])
    a,b=periods()
    res=dict(independent_action_derivatives=out,Dirichlet_and_sequential_tensor_periods_over_pi=list(map(str,(a,b))),
        definition='Directly polarizes the volume, each of four separate vielbein legs of the virtual field strength, and both spinors in the Cartesian Pauli trilinear. Uses the physical coordinate spinor currents and exact subset exterior products. The two tensor moments are evaluated by independent simultaneous and sequential integrations.')
    print(record('cubic-endpoint-check',res,verify),len(out),flush=True)
    timing('cubic-endpoint-check',dict(wall_seconds=perf_counter()-tic),verify)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');main(p.parse_args().verify)
