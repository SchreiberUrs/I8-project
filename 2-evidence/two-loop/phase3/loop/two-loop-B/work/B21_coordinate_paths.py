"""Fully indexed Cartesian physical propagator reachability on the supplied stationary background."""
import argparse,gzip,os,subprocess
from collections import Counter
from io import BytesIO
from struct import Struct
from B21_common import WORK,AW,TRACK,controls,record,timing,perf_counter,sha256,json
from B21_mixed import CSC,payload
from B21_graded_inventory import replace_once as change
from B21_compiled_site import source,RULES,WORDS as PREVIOUS
from B21_spectator import parse
from B21_hessian import HS,dual
from B21_fermion import flat
from B21_kernels import free,save
from B19_scratch import scratch
INC=WORK/'B21-coordinate-incidences.bin.gz';PROP=WORK/'B21-coordinate-propagators.bin.gz';WORDS=WORK/'B21-coordinate-path-words.txt.gz'
def read(s):return json.loads((WORK/('B21-'+s+'.json')).read_bytes())
def extractor():
    s=(WORK/'B21WeightPairs.cs').read_text(encoding='utf-8-sig')
    for a,b in [
        ('static int mask,left,right;', '''static BinaryWriter coords;static HashSet<int> exact=new HashSet<int>();
    static int[,] cform=new int[330,11];
    static void Keep(int i,int j){exact.Add(512*i+j);if(left==right)exact.Add(512*j+i);}
    static int mask,left,right;'''),
        ('mask=m;pairs.Clear();','mask=m;pairs.Clear();exact.Clear();'),
        ('var sorted=pairs.OrderBy(x=>x).ToArray();','''coords.Write(mask);coords.Write(left);coords.Write(right);coords.Write(exact.Count);
        foreach(int ij in exact.OrderBy(z=>z))coords.Write(ij);
        var sorted=pairs.OrderBy(x=>x).ToArray();'''),
        ('(i,j)=>Check(x[i],y[j],mom)','(i,j)=>{Keep(i,j);Check(x[i],y[j],mom);}'),
        ('foreach(var a in F[i])Check(wf-coord[a],spin,coord[a]);','foreach(var a in F[i]){Keep(cform[i,a],j);Check(wf-coord[a],spin,coord[a]);}'),
        ('Check(w[2][32*a+s],w[2][32*b+j],mom);','Keep(32*a+s,32*b+j);Keep(32*b+s,32*a+j);Check(w[2][32*a+s],w[2][32*b+j],mom);'),
        ('using(output=new StreamWriter(args[1])){','''var lookup=new Dictionary<int,int>();for(int i=0;i<C.Count;i++)lookup[C[i].Sum(z=>1<<z)]=i;
        for(int i=0;i<F.Count;i++)foreach(int a in F[i])cform[i,a]=lookup[F[i].Where(z=>z!=a).Sum(z=>1<<Dual[z])];
        using(coords=new BinaryWriter(new GZipStream(File.Create(args[3]),CompressionLevel.Fastest)))using(output=new StreamWriter(args[1])){''')]:
        s=change(s,a,b)
    return s

def free_support():
    gh=[set() for a in HS]
    for i,(a,b) in enumerate(HS):
        gh[i].add(HS.index(tuple(sorted((dual[a],dual[b])))))
        if dual[a]==b:gh[i].update(j for j,(c,d) in enumerate(HS) if dual[c]==d)
    C=free()[0].tocsr();cc=[set(map(int,C.indices[C.indptr[i]:C.indptr[i+1]])) for i in range(165)];rs=[set() for i in range(352)]
    for R in flat()[1]:
        R=R.tocsr();R.eliminate_zeros()
        for i in range(352):rs[i].update(map(int,R.indices[R.indptr[i]:R.indptr[i+1]]))
    shape=Struct('<i');buf=BytesIO()
    for group in [gh,cc,rs]:
        assert all(s and all(i in group[j] for j in s) for i,s in enumerate(group))
        for row in group:
            buf.write(shape.pack(len(row)))
            for j in sorted(row):buf.write(shape.pack(j))
    return buf.getvalue(),[sum(map(len,x)) for x in [gh,cc,rs]]

def extract(verify):
    controls();t=perf_counter();raw,sz=free_support();save(PROP,raw,verify)
    with scratch('check-native-') as tmp:
        f=tmp/'Weight.cs';f.write_text(extractor(),encoding='utf8');exe=tmp/'W.exe';out=tmp/'coords.gz';env={**os.environ,'TEMP':str(tmp),'TMP':str(tmp)}
        subprocess.run([CSC,'/nologo','/optimize+','/platform:x64','/out:'+str(exe),f],cwd=TRACK,env=env,check=True)
        subprocess.run([exe,WORK,tmp/'weights.txt','HH,form,formp,SH,SC,RS,HHp',out],cwd=TRACK,env=env,check=True)
        h,n=payload(out)
        if verify or INC.is_file():assert payload(INC)==(h,n)
        else:out.replace(INC)
    print(record('coordinate-incidences',dict(open_physical_supports_decoded_sha256=h,decoded_bytes=n,
        free_propagator_nonzeros_by_species=sz,free_propagator_bytes_SHA256=sha256(raw).hexdigest(),
        definition='The full arbitrary-momentum Cartesian support is read from the same complete physical Hessians as the measured torus-pair archive. A four-form Pauli coordinate with exterior derivative along a is converted to its covariant three-form coordinate by Witt duality. Transpose-equivalent physical slot orientations are included conservatively. The massless graviton inverse, three-form inverse and union of all eleven Grassmann propagator numerators are independently exported as coordinate relations.'),verify),sz,n,flush=True)
    timing('coordinate-incidences',dict(wall_seconds=perf_counter()-t),verify)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('phase',choices=['extract','count']);p.add_argument('--verify',action='store_true');a=p.parse_args()
    if a.phase=='extract':extract(a.verify)
    else:
        from B21_component_flow import main
        main(a.verify)

