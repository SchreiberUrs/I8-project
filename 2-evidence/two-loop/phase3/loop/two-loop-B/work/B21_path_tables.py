"""Export the original A22 endpoint masks and path counts for an independently implemented coordinate calculation."""
import argparse,gzip,os,subprocess
from B21_common import WORK,TRACK,controls,record,timing,perf_counter,sha256
from B21_compiled_site import RULES,source
from B21_graded_inventory import replace_once
from B21_kernels import save
from B21_mixed import CSC
from B19_scratch import scratch
def path(i):return WORK/('B21-path-tables-'+str(i)+'.txt.gz')
def main(verify):
    controls();t=perf_counter();hashes={}
    with scratch('check-native-') as tmp:
        env={**os.environ,'TEMP':str(tmp),'TMP':str(tmp),'B21_SITE_FILTER':str(tmp/'rules.txt'),'B21_ROOT_ONLY':'0','B21_POLY_ONLY':'0'};(tmp/'rules.txt').write_bytes(gzip.decompress(RULES.read_bytes()))
        f=tmp/'Dressed.cs';s=source();old='static bool Local(int a,int b,int c,int m,out int d){'
        new=old+'''
        if(nullLabel>=0 && m!=0 && m!=full && (nullLabel==0 || (m!=nullLabel && m!=(full^nullLabel)))){d=-1;return false;}
'''
        s=replace_once(s,old,'static int nullLabel=int.Parse(Environment.GetEnvironmentVariable("B21_NULL_LABEL"));\n    '+new)
        f.write_text(s,encoding='utf8');exe=tmp/'Tables.exe'
        subprocess.run([CSC,'/nologo','/optimize+','/platform:x64','/main:B21PathTables','/out:'+str(exe),f,WORK/'B21PathTables.cs',WORK/'B21SiteRules.cs'],env=env,cwd=TRACK,check=True)
        for i in [-1,0,*(1<<i for i in range(9))]:
            controls();out=tmp/('data%d.txt'%i);p=subprocess.run([exe,out],cwd=TRACK,env={**env,'B21_NULL_LABEL':str(i)},check=True)
            raw=out.read_bytes().replace(b'\r\n',b'\n');save(path(i),raw,verify);hashes[i]=sha256(raw).hexdigest()
    print(record('physical-path-tables',dict(decoded_table_hashes=hashes,definition='Unmodified A22 path recursion and cubic endpoint tests with the validated two-weight rule. The additional null-transfer runs restrict the external subsets allowed at each individual quantum vertex.'),verify),flush=True)
    timing('physical-path-tables',dict(wall_seconds=perf_counter()-t),verify)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');main(p.parse_args().verify)

