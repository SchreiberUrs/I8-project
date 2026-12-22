"""All exact one-point upper charged currents and signed charged-trace products.
A product record carries both current lists indexed by disjoint neutral subsets.
For a local marked insertion sum over disjoint retained subsets and leave all
other labels as bare neutral forms. For a first compensator remove its label.
"""
from A0012_onepoint_contact import *
from A0012_mixed_response import Pop,inv,divspin,Km,mul
import gzip,hashlib
def ints(z,tag):
    if tag=='H':return {11*i+j:v for (i,j),v in z.items() if i<=j}
    return z
def encode(z,q,tag):
    z=ints(z,tag)
    if not z:return None
    v,s=to_int(z);idx=sorted(v);sg=1 if v[idx[0]]>0 else -1
    return [tag,str(q*s*sg),[[int(i),int(v[i])*sg] for i in idx]]
def spinwave(H,V,P,ori,a):
    top=states(H,ori,a)[1];i=9-ori;n=slot_n(H[i],H[i],H[i])
    _,(_,rs)=moved(top[i],H[i],n,V[i],Q(1))
    return {32*j+k:v for (j,k),v in rs.items()}
def spins(P,fs,S,idx):
    cur={0:S};live={0:S};checks=0
    for t in range(1,8):
        nxt={}
        for s in combinations(range(8),t):
            m=sum(1<<i for i in s);J={}
            for i in s:
                v=live.get(m^(1<<i))
                if v:
                    f,c=fs[i]
                    BR.cmpadd(J,-c/4,Pop(f,v))
            if not J:continue
            p=add(P[idx],*(P[i] for i in s))
            assert not divspin(p,J)
            w=mul(-1,inv(p,J));assert Km(p,w)==mul(-1,J)
            checks+=1
            if w:nxt[m]=w
        cur.update(nxt);live=nxt
        if not live:break
    return cur,checks
def payload(limit):
    start=perf_counter();H,V,P=chart();fs,weights=vp.load_public();indices=[j for j,w in enumerate(weights) if w][:limit]
    BR.chart=lambda *args:(H,V,P);mem={(i,a):states(H,i,a) for i in range(2) for a in range(4)}
    BR.states=lambda h,i,a:mem[i,a];BR.vp.load_public=lambda:(fs,weights)
    spinbase={(i,a):spinwave(H,V,P,i,a) for (i,a) in mem}
    dets=json.loads((TRACK/'work/A0012-charged-volume.json').read_bytes())['0']
    masks=lambda m:tuple(i for i in range(8) if m&(1<<i))
    info=Counter();total=Counter();by=Counter();nchecks=Counter();records=0;digest=hashlib.sha256()
    name=f'A0012-upper-payload-{limit}.jsonl.gz';dest=TRACK/'work'/name
    with dest.open('wb') as fd,gzip.GzipFile(fileobj=fd,mode='wb',compresslevel=3,mtime=0) as f:
        for j in indices:
            for ori,a in mem:
                if any((b/k).exists() for b in (TRACK,TRACK.parent) for k in ('STOP','PAUSE')):raise SystemExit('control file')
                T,F,_=BR.full(j,ori,a,7,return_data=True);S,nc=spins(P,F,spinbase[ori,a],9-ori)
                co=Q(int(weights[j])*(-1)**ori,8)/Q(dets[4*ori+a][0]);bos=[];spin=[]
                for m,(h,c,flux) in T.items():
                    for (v,w),tag in ((h,'H'),(c,'C')):
                        if v:bos.append([m,encode(v,w,tag)]);total[tag,m.bit_count()]+=1
                for m,v in S.items():
                    spin.append([m,encode(v,Q(1),'S')]);total['S',m.bit_count()]+=1
                for bm,(b,_,_) in bos:
                    for sm,_ in spin:
                        if not bm&sm:
                            n=10-(bm|sm).bit_count();by[b,n]+=1
                            # One term per rigid read, one per eligible neutral compensator.
                            info['rigid']+=1;info['neutral compensators']+=8-(bm|sm).bit_count()
                info['charged boson compensator']+=len(spin);info['charged spin compensator vars']+=len(bos)
                nchecks['boson conservation']+=508;nchecks['spin conservation and inversion']+=nc
                rec=[j,ori,a,str(co),bos,spin]
                line=(json.dumps(rec,separators=(',',':'))+'\n').encode('ascii');f.write(line);digest.update(line);records+=1
            if j%17==0:f.flush();fd.flush()
    format_counter=lambda v:{','.join(map(str,k)) if isinstance(k,tuple) else k:x for k,x in sorted(v.items())}
    return dict(file=name,records=records,raw_sha256=digest.hexdigest(),compressed_sha256=hashlib.sha256(dest.read_bytes()).hexdigest(),
       compressed_bytes=dest.stat().st_size,counts_by_current=format_counter(total),raw_rigid_by_anchored_boson_and_arity=format_counter(by),
       local_read_placements=dict(info),checks=dict(nchecks),seconds=perf_counter()-start,
       units='BR conventions and K=Gamma[a,p,b], Pauli -D(F)/4. Charged-trace coefficient with Gate A2 common action normalization and six-generator convention factored out. Raw marked insertions plus optional first compensators.',
       record_schema=['public fixture','orientation','axis','charged-trace coefficient','boson currents','spin currents'])
if __name__=='__main__':print(json.dumps(payload(int(sys.argv[1]) if len(sys.argv)>1 else 231),indent=2))

