"""Full three-form Gram matrix for the EH principal tensor and exact metric variations of the Maxwell flux."""
import argparse
from io import BytesIO
import gzip
from B21_common import WORK,controls,record,timing,perf_counter,sha256,json
from B21_hessian import base,subsets,metric_column,HS,K,dual,all_sources
from B21_mixed_inputs import matrix
from B21_kernels import save
from A0012_physical_kernels import M3,IX3,IX4
from A0022_boson_tree import accum,op,lith,trace,contract
from flint import fmpq

OUT=WORK/'B21-boson-symbol-inputs.bin.gz'


def main(verify):
    controls();tic=perf_counter();bg=base();buf=BytesIO()
    gram=[[[] for _ in range(165)] for m in range(128)]
    for j,b in enumerate(M3):
        if j%20==0:controls()
        for m,F in all_sources(bg,{b:fmpq(1)},127).items():
            for bit,v in F.items():
                if v:gram[m][IX3[bit]].append((j,v))
    ng=[matrix(buf,x) for x in gram];t1=perf_counter()
    for m in range(128):
        M=bg.G.get(m);ls=[[(j,M[i,j]) for j in range(121) if M[i,j]] for i in range(11)] if m else [[] for i in range(11)]
        matrix(buf,ls)
    old=[[[] for _ in range(66)] for m in range(128)];routeCH={};routeHC={}
    source=WORK/'B21-boson-hessian.txt.gz'
    with gzip.open(source,'rb') as f:
        for line in f:
            u,i,j,z=line.split();m=int(u);i=int(i);j=int(j)
            if i<66 and j<66:old[m][i].append((j,fmpq(z.decode())))
            elif i>=66 and j<66:routeCH[m,i-66,j]=fmpq(z.decode())
            elif i<66 and j>=66:routeHC[m,i,j-66]=fmpq(z.decode())
    for M in old:matrix(buf,M)
    flux={}
    for m in range(128):
        z={}
        for s in subsets(m):
            if m^s and bg.V[s]:accum(z,bg.up[m^s],bg.V[s])
        flux[m]=z
    outputs=[[[] for j in range(66)] for m in range(128)];checked=[0,0]
    for j in range(66):
        if j%8==0:controls()
        H=metric_column(j);UH=[bg.inv[s]*H for s in range(128)]
        tr=[trace(t)/2 for t in UH];ops=[op(t) for t in UH]
        for m in range(1,128):
            u={}
            for s in subsets(m):
                t=m^s
                if not flux[t]:continue
                if tr[s]:accum(u,flux[t],tr[s])
                if ops[s]:accum(u,lith(ops[s],flux[t]),-1)
            outputs[m][j]=[(IX4[bit],v) for bit,v in u.items() if v]
            q=[a+b for a,b in zip(K,bg.P[m])]
            for vals,archive,rev in ((contract(q,u),routeCH,False),(contract(K,u),routeHC,True)):
                for bit,v in vals.items():
                    i=IX3[bit]
                    key=(m,j,i) if rev else (m,i,j)
                    assert archive.pop(key)==(-v if rev else v)
                    checked[int(rev)]+=1
    assert not routeCH and not routeHC
    nm=[matrix(buf,a) for a in outputs];raw=buf.getvalue();save(OUT,raw,verify)
    res=dict(payload_SHA256=sha256(raw).hexdigest(),three_form_Gram_nonzeros=ng,mixed_open_flux_nonzeros=nm,all_routed_mixed_nonzeros_compared=checked,
         definition='V wedge^3 U, the full Levi-Civita coefficients, and the independently measured HH values at K. The last 128 tables are the complete metric first variations of J=V F^sharp. The exact operators CH(k)=i_(k+P) delta J and HC(k)=-[i_k delta J]^t hold for every virtual momentum. Both are compared entrywise against the direct differentiated equations at K.')
    print(record('boson-symbol-inputs',res,verify),checked,flush=True)
    timing('boson-symbol-inputs',dict(all_3form_Gram_seconds=t1-tic,wall_seconds=perf_counter()-tic),verify)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');main(p.parse_args().verify)
