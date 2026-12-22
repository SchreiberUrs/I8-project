"""Choose further independent physical reads, then replay just those profiles against the rational candidate."""
from B9_ten_joint import *
def pool(seed,lab):
    h,c=spec(seed,lab);return profiles(h,c,520,112357+31*seed+13*lab)[8:]
def more(tag,configs):
    base=json.loads((W/'B9-ten-complete-basis.json').read_bytes());K=np.load(W/('B9-ten-kernel-'+tag+'-3.npy'))
    result={};t=monotonic()
    for s,lab in configs:
        if not K.shape[1]:break
        h,c=spec(s,lab);A=pool(s,lab)
        src=f'B9-basis10-7600-{s}'+(f'-L{lab}' if lab else '')
        if (root/(src+'-out.bin')).is_file():V=readraw(src)[base['rows']]
        else:V=native(h,c,base['graphs'],f'B9-ten-selected-{s}-{lab}-'+str(len(base['graphs'])))
        ends,tests0=tests(h,c,A);obs=applyrows(V,tests0[ends['cubic']:]);R=multiply(obs.T,K)
        ids=pickrows(R);Z,k=kernel(R[ids]);assert len(ids)==k
        K=multiply(K,Z);result[f'{s}L{lab}']=ids
        print('select',s,lab,len(ids),'remaining',K.shape[1],'elapsed',round(monotonic()-t,1),flush=True)
    out=W/f'B9-ten-extra-{tag}.json';out.write_text(json.dumps(dict(selections=result,remaining=K.shape[1],base=tag,
        definition_hash=sha256(Path(__file__).read_bytes()).hexdigest()),separators=(',',':'))+'\n')
    print(out.name,sha256(out.read_bytes()).hexdigest(),flush=True)
def exact_read(seed,lab,choose,tag):
    h,c=spec(seed,lab);available=pool(seed,lab);cases=[available[i] for i in choose];G=json.loads((W/'B9-raw-9-2600-0.json').read_bytes())['graphs']
    sol=json.loads((W/'B9-exact-common-53.json').read_bytes());x=[Q(v) for v in sol['coefficients']]
    d=lcm(*[v.denominator for v in x]);w=fmpz_mat([[int(v*d) for v in x]])
    physfile=W/f'B9-ten-extra-physical-{seed}-{lab}-{tag}.json'
    if physfile.exists():
        saved=json.loads(physfile.read_bytes());assert saved['ids']==choose
        actual=[F(Q(z)) for z in saved['values']]
    else:
        actual=[F(v) for v in physical(h,c,cases)]
        physfile.write_text(json.dumps(dict(ids=choose,seed=seed,lab=lab,values=[str(v) for v in actual]),separators=(',',':'))+'\n')
    H=[(v+(0,),vec(e,t)) for v,t in zip(h,c)]
    name=f'B9-parent-{seed}-{ {53:176,71:160}.get(seed,0)}-{lab}';gp=save_graphs(G,name+'-extra');out=[fmpq(0)]*len(cases)
    for a,b in combinations(range(10),2):
        rest=[i for i in range(10) if i not in (a,b)]
        hh=[tuple(x+y for x,y in zip(h[a],h[b]))]+[h[i] for i in rest];cc=[c[a]+c[b]]+[c[i] for i in rest]
        J,L,V,den,C,Y=make_exact(hh,cc,name+f'-{a}-{b}',gp,len(G))
        v=(w*fmpz_mat(V.tolist())).entries();jet=[fmpq(z,d*den)+o for z,o in zip(v,L)]
        measure=exact_geometry(J);merged=cache(lambda x,y:bracket(H[a],x,H[b],y))
        for i,case in enumerate(cases):
            merge=merged(case[a],case[b])
            if any(merge[1]) or any(merge[2]):
                s,q=measure((merge,)+tuple(case[r] for r in rest));out[i]+=s+sum(p*jet[k] for k,p in q.items())
    diff=[10*v-w for v,w in zip(actual,out)];bad=[i for i,v in enumerate(diff) if v]
    doc=dict(seed=seed,lab=lab,indices=choose,raw_physical=[str(x) for x in actual],attachment=[str(x) for x in out],mismatches=bad,
        inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),W/'B9-exact-common-53.json',physfile)})
    dest=W/f'B9-ten-extra-exact-{seed}-{lab}-{tag}.json';dest.write_text(json.dumps(doc,separators=(',',':'))+'\n')
    print('exact checks',len(diff),'mismatches',bad,sha256(dest.read_bytes()).hexdigest(),flush=True)
    assert not bad
if __name__=='__main__':
    action,tag=sys.argv[1:3];cfg=[tuple(map(int,x.split(','))) for x in sys.argv[3:]]
    if action=='select':more(tag,cfg)
    elif action=='verify':
        sel=json.loads((W/f'B9-ten-extra-{tag}.json').read_bytes())['selections']
        for s,l in cfg:
            if sel.get(f'{s}L{l}'):exact_read(s,l,sel[f'{s}L{l}'],tag)

