"""All four routed bosonic Hessian blocks on all 127 stationary background subsets."""
import argparse
from collections import Counter
from fractions import Fraction as F
from io import BytesIO
import gzip
from B21_common import WORK, controls, record, timing, sha256, perf_counter, process_time, json
from B21_hessian import base,linear,K,Z,NN,HS,BITS,metric_column,all_sources,deriv,source,convert
from B21_kernels import save
from A0022_boson_tree import contract,accum,fmpq


def assemble(verify):
    controls();t0,cpu=perf_counter(),process_time();bg=base();prepared=perf_counter()
    labels=('HH','CH','HC','CC');counts={s:[0]*NN for s in labels}
    buf=BytesIO();samples={};seen=Counter()
    index={m:i for i,m in enumerate(BITS)}
    def add(block,m,i,j,v):
        if not v:return
        counts[block][m]+=1
        buf.write(f'{m} {i} {j} {v}\n'.encode('ascii'))
        if m in (18,37,66,127):
            key=(m,block)
            if seen[key]==(i*17+j*19)%37 or key not in samples:samples[key]=(i,j,str(v))
            seen[key]+=1
    for col in range(66):
        controls();h=metric_column(col)
        rr,jj,u=linear(bg,K,h,{},with_flux_density=True)
        for m in range(1,NN):
            for j,(a,b) in enumerate(HS):add('HH',m,j,col,(1 if a==b else 2)*rr[m][a,b])
            shift=tuple(x+y for x,y in zip(K,bg.P[m]))
            assert contract(shift,u[m])==jj[m]
            for x,z in jj[m].items():add('CH',m,66+index[x],col,z)
            for x,z in contract(K,u[m]).items():add('HC',m,col,66+index[x],-z)
        if (col+1)%11==0:print('completed all metric variations through column',col+1,round(perf_counter()-t0,2),flush=True)
    metric_time=perf_counter()
    for j,b in enumerate(BITS):
        controls();v=deriv(K,{b:fmpq(1)});dens=all_sources(bg,v,127)
        for m in range(1,NN):
            H,C=source(bg,m,K,v,dens[m]);accum(H,C)
            for x,z in H.items():add('CC',m,66+index[x],66+j,z)
    form_time=perf_counter();hold=[]
    for (m,tag),(i,j,v) in sorted(samples.items()):
        controls();kr=tuple(-a-b for a,b in zip(K,bg.P[m]))
        h=metric_column(i) if i<66 else Z
        c={BITS[i-66]:fmpq(1)} if i>=66 else {}
        rr,jj=linear(bg,kr,h,c,m)
        other=convert(rr[m],jj[m])[j];assert str(other)==v,(tag,m,i,j,other,v)
        hold.append([m,tag,i,j,v])
    datas=buf.getvalue();save(WORK/'B21-boson-hessian.txt.gz',datas,verify)
    r=dict(routed_lower_momentum=K,background_subsets=127,all_entries=127*231**2,
        dimensions={'metric':66,'form':165},counts_by_block_and_subset=counts,nonzero_totals={k:sum(v) for k,v in counts.items()},
        full_seven_mark_by_block={k:v[-1] for k,v in counts.items()},payload_sha256=sha256(datas).hexdigest(),
        independent_reversed_momentum_first_variations=hold,external_fourier_convention='Lower-index metric h and three-form A in real derivative symbols. All mask-positive flat linear gauge-fixing Hessians vanish. HH includes the action density and the trace reversal of the Einstein equation. HC and CH include every Maxwell metric variation. CC includes metric and CS terms. This is the complete routed bosonic Hessian on a purely bosonic stationary background.')
    print(record('boson-hessian',r,verify),r['nonzero_totals'],r['full_seven_mark_by_block'],flush=True)
    timing('boson-hessian',dict(current_solve_seconds=prepared-t0,all_metric_variations_and_mixed_blocks_seconds=metric_time-prepared,
           full_form_variations_seconds=form_time-metric_time,independent_controls_and_serialization_seconds=perf_counter()-form_time,
           wall_seconds=perf_counter()-t0,cpu_seconds=process_time()-cpu),verify)


if __name__=='__main__':
    cli=argparse.ArgumentParser();cli.add_argument('--verify',action='store_true')
    assemble(cli.parse_args().verify)

