"""Close all stationary bosonic currents carrying the two physical gravitini, with the full Euler Hessian."""
import argparse
import os
import subprocess
from B21_common import WORK,controls,record,timing,perf_counter,json
from B21_mixed import IN,CSC,payload
from B21_boson_symbol import OPEN as HH
from B21_form import OPEN as FORM
from B21_pair_sources import OUT as SOURCE
from B21_cartesian_check import read_chosen
from B21_hessian import HS,BITS,dual
from B19_scratch import scratch
from flint import fmpq

OUT=WORK/'B21-both-spin-trees.bin.gz'


def controls_on_currents(path):
    tab=read_chosen(path,[1]*256,set(range(256)))
    site=json.loads((WORK/'B21-site.json').read_bytes());ps=site['momenta'];amputated=[];ward=0;counts=[0,0]
    for m in range(127):
        q=[ps[7][i]+ps[8][i]+sum(ps[j][i] for j in range(7) if m>>j&1) for i in range(11)]
        den,rr=tab[2*m];v=rr[0];h={(i,j):v.get(a,0) for a,(i,j) in enumerate(HS)}
        def H(i,j):return h[tuple(sorted((i,j)))]
        tr=sum(H(i,dual[i]) for i in range(11))
        assert all(2*sum(q[i]*H(i,j) for i in range(11))==q[dual[j]]*tr for j in range(11))
        u={}
        for b,bit in enumerate(BITS):
            c=v.get(66+b,0)
            if not c:continue
            for a in range(11):
                if bit>>a&1:
                    key=bit^(1<<a);u[key]=u.get(key,0)+(-1)**((bit%(1<<a)).bit_count())*q[a]*c
        assert all(z==0 for z in u.values())
        if m.bit_count()<6:
            ward+=1;counts[0]+=sum(i<66 for i in v);counts[1]+=sum(i>=66 for i in v)
        else:
            assert not v;ad,ar=tab[2*m+1];rhs=ar[0]
            leg=(127^m).bit_length()-1;row=site['currents'][(1<<leg)-1];hm=dict(row['metric']);cm=row['three_form']
            x=sum(fmpq(hm.get(11*i+j,'0'))*rhs.get(a,0) for a,(i,j) in enumerate(HS))
            x+=sum(fmpq(cm.get(str(b),'0'))*rhs.get(66+a,0) for a,b in enumerate(BITS))
            assert x==0,(leg,m,x)
            amputated.append([m,leg,len(rhs),str(x/ad)])
    return ward,counts,amputated


def main(verify):
    controls();tic=perf_counter()
    with scratch('check-native-') as t:
        env={**os.environ,'TEMP':str(t),'TMP':str(t)};exe=t/'B21PairSolve.exe';p=t/'tree.gz';st=t/'stats.txt'
        src=['B21Mixed.cs','B21Sew.cs','B21PairSolve.cs']
        subprocess.run([CSC,'/nologo','/optimize+','/platform:x64','/r:System.Numerics.dll','/main:B21PairSolve','/out:'+str(exe),
                       *(WORK/f for f in src)],env=env,cwd=WORK,check=True)
        t1=perf_counter();subprocess.run([exe,IN,HH,FORM,SOURCE,p,st],env=env,cwd=WORK,check=True);t2=perf_counter()
        n,counts,amp=controls_on_currents(p);h,nb=payload(p)
        if verify or OUT.is_file():assert payload(OUT)==(h,nb)
        else:p.replace(OUT)
        table=[list(map(int,z.split())) for z in st.read_bytes().splitlines()]
    assert n==120 and len(amp)==7
    res=dict(decoded_SHA256=h,raw_bytes=nb,two_spin_proper_bosonic_currents=n,proper_nonzeros_metric_and_form=counts,
         eight_label_amputated_sources_and_complement_wave=amp,transfer_mass_and_component_counts=table,
         complete_nine_label_proper_stationary_currents=127+2*127+n,
         definition='All complete tree currents with one or both external gravitini and with every compatible boson subset are now covered. In the two-spin branch one convolves the full momentum polynomial of the coupled 231-component bosonic Hessian with every proper subcurrent and the variational fermion source. The resulting force is transverse, the de Donder/Lorenz inverse solves every ungauge-fixed equation, and the current obeys both flat gauges. Seven eight-label poles are kept only as amputated sources; each pairs to zero with the complementary physical wave.')
    print(record('both-spin-trees',res,verify),n,counts,flush=True)
    timing('both-spin-trees',dict(compile_seconds=t1-tic,native_recursive_solve_seconds=t2-t1,wall_seconds=perf_counter()-tic),verify)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');main(p.parse_args().verify)
