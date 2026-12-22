"""Direct determining minor on all positive three-forms, with identifying rows for rational verification."""
from B9_ten_extraphysical import *
from B9_ten_rare import tailtag
def initial_raw(tag):return readraw(tag)
def baseinfo():
    final=W/'B9-ten-final-basis.json'
    d=json.loads((final if final.is_file() else W/'B9-ten-complete-basis.json').read_bytes())
    d.setdefault('row_map',[['base',i] for i in d['rows']]);return d
def fullframe(d,s,l):
    tag=f'B9-basis10-7600-{s}'+(f'-L{l}' if l else '')
    ii=[i for key,i in d['row_map'] if key=='base'];jj=[i for key,i in d['row_map'] if key=='rare'];a=readraw(tag)[ii]
    if jj:
        path=root/(tailtag(tag)+'-out.bin')
        if path.is_file():v=readraw(tailtag(tag))[jj]
        else:v=native(*spec(s,l),d['graphs'][len(ii):],f'B9-ten-rare-final-{s}-{l}-{len(jj)}')
        a=np.vstack((a,v))
    assert len(a)==d['r'];return a,tag,len(ii)
def examine(specs):
    d=baseinfo();n=d['r'];tag='r'+str(n)+'-'+'-'.join(str(s)+'L'+str(l) for s,l in specs)
    old='53L0-71L0-83L1-97L2-107L5-113L5';old29=json.loads((W/f'B9-ten-extra-{old}.json').read_bytes())['selections']
    blocks=[];start=monotonic()
    for s,l in specs:
        h,c=spec(s,l);V,name,nbase=fullframe(d,s,l);prior=obs_cases(s,l);extras=old29.get(f'{s}L{l}',[])
        cases=pool(s,l) if extras else []
        cuts,obs=tests(h,c,prior+[cases[i] for i in extras])
        p=W/f'B9-ten-alltests-{s}-{l}.npz'
        if p.is_file():
            oldval=np.load(p)['tests'][[i for key,i in d['row_map'] if key=='base']]
            if extras:oldval=np.hstack((oldval,applyrows(V[:nbase],obs[-len(extras):])))
            A=np.vstack((oldval,applyrows(V[nbase:],obs))) if n>nbase else oldval
        else:A=applyrows(V,obs)
        assert A.shape==(n,len(obs));blocks.append((s,l,A,cuts))
    K=None;witness=[];obs_ids=[];ledger=[]
    def addblock(A,kind,s,l,ids):
        nonlocal K
        B=np.ascontiguousarray(A.T)
        if not B.shape[0] or (K is not None and not K.shape[1]):return []
        reduced=B if K is None else multiply(B,K);er=pickrows(reduced)
        if er:
            sub,p=kernel(reduced[er]);assert p==len(er);K=sub if K is None else multiply(K,sub)
            witness.append(B[er]);obs_ids.extend((kind,s,l,int(ids[i])) for i in er)
        ledger.append([kind,s,l,len(er),n if K is None else K.shape[1]])
        print(ledger[-1],'elapsed',round(monotonic()-start,1),flush=True)
        return [int(ids[i]) for i in er]
    for st,kind in enumerate(('hard','shear','cubic','physical')):
        for s,l,A,z in blocks:
            ends=[0]+list(z.values());b,e=ends[st:st+2]
            addblock(A[:,b:e],kind,s,l,list(range(e-b)))
    outstanding={}
    for s,l in specs:
        if not K.shape[1]:break
        if l==5:continue
        V,_,_=fullframe(d,s,l);h,c=spec(s,l);cases=pool(s,l)
        selected=[i for i in range(len(cases)) if i not in old29.get(f'{s}L{l}',[])]
        zz,obs=tests(h,c,[cases[i] for i in selected]);X=applyrows(V,obs[zz['cubic']:])
        outstanding[f'{s}L{l}']=addblock(X,'extra',s,l,selected)
    C=np.vstack(witness);pc=sorted(pickrows(C.T));det=detmod(C[:,pc]);assert det and len(pc)==len(C)==len(obs_ids)
    basis_path=W/'B9-ten-final-basis.json';basis_path=basis_path if basis_path.is_file() else W/'B9-ten-complete-basis.json'
    doc=dict(tag=tag,basis=n,test_rank=len(pc),det_mod1009=det,graph_columns=pc,observations=obs_ids,ledger=ledger,
             extra_plan=outstanding,prior_extra=old29,inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in
             (Path(__file__),basis_path,W/'B9-ten-root-3633.json',W/'B9_ten_tests.py',W/'B9-ten-extra-exact-53-0-53L0-71L0-83L1-97L2-107L5-113L5.json')})
    dest=W/f'B9-ten-determining-{tag}.json';dest.write_text(json.dumps(doc,separators=(',',':'))+'\n')
    print('determining rank',len(C),'minor',det,'pending rational rows',sum(map(len,outstanding.values())),sha256(dest.read_bytes()).hexdigest(),flush=True)
    return doc
if __name__=='__main__':
    if sys.argv[1]=='rank':examine([tuple(map(int,x.split(','))) for x in sys.argv[2:]])
    else:
        d=json.loads((W/sys.argv[2]).read_bytes())
        for key,ids in d['extra_plan'].items():
            if ids:
                s,l=map(int,key.split('L'));exact_read(s,l,ids,d['tag'])

