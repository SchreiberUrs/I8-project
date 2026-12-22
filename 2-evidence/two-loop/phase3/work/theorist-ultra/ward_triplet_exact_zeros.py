"""Verify every omitted hard-profile output by integral contractions onto its irreducible highest covector."""
from ward_triplet_image import *
def check(save):
    f=ROOT/'ward-triplet-image-65521.json';src=json.loads(f.read_bytes())
    rawmod=268435399;table=Triplet(rawmod)
    bound=(6**8)*(7**8)*2**4;assert bound<2**63 and rawmod>2*7**8
    coords={d:{v:i for i,v in enumerate(leg_masks(d))} for d in range(9)}
    align={d:np.array([coords[d].get(i,-1) for i in range(256)],np.int64) for d in range(9)}
    blocks={d:physical_blocks(d,65521)[0] for d in range(9)}
    assert max(int(abs(B).max()) for x in blocks.values() for n,s,B in x)<=2
    fields={}
    for d in range(9):
        for field in {s for n,s,b in blocks[d]}:
            fields[field,4-d]=np.column_stack([b for _,s,b in blocks[d] if s==field])
    checks=[];controls=set();start=monotonic()
    for raw,m,wins in src['rows']:
        profile=tuple(tuple(z) for z in raw)
        for name,field,base in blocks[m]:
            want=name in wins
            if want and m in controls:continue
            high=full(base[:,0],m);count=0;nonzero=0;maxval=0
            for t in sorted(set(permutations(profile))):
                ds=[4-q for s,q in t];a,b,c,out,cc=table.maps(ds)
                sc=cc.astype(np.int64);sc=np.where(sc>rawmod//2,sc-rawmod,sc)
                z=np.zeros(tuple(len(leg_masks(d)) for d in ds),np.int64)
                z[align[ds[0]][a],align[ds[1]][b],align[ds[2]][c]]=sc*high[out]
                # The integer bound also covers partial contractions.
                v=np.einsum('ijk,ia,jb,kc->abc',z,fields[t[0]],fields[t[1]],fields[t[2]],optimize=True)
                count+=v.size;nonzero+=np.count_nonzero(v);maxval=max(maxval,int(abs(v).max()))
                if want and nonzero:break
            assert bool(nonzero)==want,(profile,m,name,nonzero,want)
            if want:controls.add(m)
            checks.append([profile,m,name,count,int(nonzero),maxval])
    assert len(controls)==9
    missing=sum(not row[-2] for row in checks)
    pins={s.name:hashlib.sha256(s.read_bytes()).hexdigest() for s in (Path(__file__),f,ROOT/'ward_triplet_image.py',ROOT/'ward_physical_fock.py')}
    z=dict(input_sha256=pins,integer_bound=bound,missing_profile_irrep_pairs=missing,positive_controls=len(controls),
           exact_zero_entries=sum(x[3] for x in checks if not x[-2]),checks=checks)
    if save:(ROOT/'ward-triplet-exact-zeros.json').write_text(json.dumps(z,separators=(',',':'))+'\n',encoding='ascii')
    print(missing,'missing pairs',z['exact_zero_entries'],'exact zeros',len(controls),'positive controls','seconds',round(monotonic()-start,1))
if __name__=='__main__':check('--save' in sys.argv)

