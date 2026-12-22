"""The complete two-free-form-line physical cubic family on the rank-six limiting waves."""
import argparse,gzip,os,subprocess
from fractions import Fraction as F
from B21_common import WORK,TRACK,controls,record,timing,perf_counter,sha256,json
from B21_hessian import HS,dual
from B21_hcc_inputs import OUT as INPUT
from B21_mixed import CSC,payload
from B21_kernels import save
from B19_scratch import scratch
DIR=WORK/'B21-HCC';SAMPLES=(0,20,48,66);MS=(0,1,31,96)
def path(i):return DIR/('h%02d.txt.gz'%i)
def binary(i):return DIR/('h%02d.bin.gz'%i)
def run(ids,verify):
    controls();t=perf_counter();DIR.mkdir(exist_ok=True)
    with scratch('check-native-') as tmp:
        env={**os.environ,'TMP':str(tmp),'TEMP':str(tmp)};exe=tmp/'HCC.exe'
        subprocess.run([CSC,'/nologo','/optimize+','/platform:x64','/r:System.Numerics.dll','/main:B21HCC','/out:'+str(exe),WORK/'B21Mixed.cs',WORK/'B21Sew.cs',WORK/'B21HCC.cs'],env=env,cwd=WORK,check=True)
        p=subprocess.Popen([exe,WORK,tmp,','.join(map(str,ids))],cwd=WORK,env=env,stdout=subprocess.PIPE,text=True)
        seen=[]
        try:
            for line in p.stdout:
                print(line.rstrip(),flush=True)
                if not line.startswith('direction '):continue
                i=int(line.split()[1]);raw=(tmp/('h%02d.txt'%i)).read_bytes().replace(b'\r\n',b'\n');save(path(i),raw,verify)
                if i in SAMPLES:
                    out=tmp/('h%02d.gz'%i);dst=binary(i)
                    if verify or dst.is_file():assert payload(out)==payload(dst)
                    else:out.replace(dst)
                seen.append(i);controls()
            assert p.wait()==0 and seen==ids
        finally:
            if p.poll() is None:p.terminate();p.wait()
    key='HCC-all-directions' if len(ids)==67 else 'HCC-pilot-'+','.join(map(str,ids))
    timing(key,dict(wall_seconds=perf_counter()-t,graviton_directions=ids),verify)
def aggregate(verify):
    controls();t=perf_counter();sums=[F() for m in range(128)];counts=[0,0];cycle=0;nz=0;hashes=[];byh=[]
    for h in range(67):
        controls();raw=gzip.decompress(path(h).read_bytes());hashes.append(sha256(raw).hexdigest())
        w=-F(2,9) if h==66 else 1+int(HS[h][0]==HS[h][1]);z=F();seen=[]
        for line in raw.splitlines():
            if not line.startswith(b's '):continue
            m,da,db,n,cy,num,den=map(int,line.split()[1:]);v=w*F(num,den);sums[m]+=v;z+=v;seen.append(m)
            if h<66:counts[0]+=da;counts[1]+=db
            cycle+=cy;nz+=n
        assert seen==[m for m in range(128) if (m&32>0)==(m&64>0)];byh.append(str(z))
    # Each Maxwell action is -1/2 F^t D F. Two C derivatives cancel that 1/2;
    # the two differentiated form momenta at the opposite endpoint give a positive product.
    # The graph's two identical C paths give 1/2 after both endpoint placements.
    result=[-v/2 for v in sums];active=[i for i,v in enumerate(result) if v]
    assert sum(result) and len(active)<=64
    res=dict(A22_ungrouped_HCC_orbits=64,nonzero_integrals=len(active),active_paired_boson_masks=active,
        exact_values_with_action_and_symmetry_over_pi=list(map(str,result)),signed_total_over_pi=str(sum(result)),
        pure_paired_boson_masks=[m for m in range(128) if bool(m&32)==bool(m&64)],
        paired_and_pure_open_nonzeros=counts,possible_per_side=64*66*330**2,projected_nonzero_Cartesian_monomials=nz,
        nonempty_Cartesian_cycles=cycle,per_graviton_contractions_before_graph_factor=byh,decoded_shard_SHA256=hashes,
        definition='The two form paths and the graviton path are free. One end has both exterior physical fermions as a stationary metric variation, and the other all complementary boson roots. The Maxwell action is the only local action with a virtual H and two virtual C fields; the CS term is metric independent and the curved Pauli term is linear in C. Only a pure end carrying zero or two of the two external forms can have a nonzero stationary metric. The exact A22 unmarked signature has 64 orbits. In the real-field sunset the connected Euclidean sign is minus, and permuting the two identical form paths gives the symmetry factor one half after summing the two assignments of the paired endpoint. Every virtual metric component and the de Donder trace subtraction are included.')
    print(record('physical-HCC-cubic-pair',res,verify),len(active),counts,cycle,flush=True);timing('physical-HCC-cubic-pair',dict(wall_seconds=perf_counter()-t),verify)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--directions',default='all');p.add_argument('--aggregate',action='store_true');p.add_argument('--verify',action='store_true')
    a=p.parse_args()
    if a.aggregate:aggregate(a.verify)
    else:run(list(range(67)) if a.directions=='all' else list(map(int,a.directions.split(','))),a.verify)

