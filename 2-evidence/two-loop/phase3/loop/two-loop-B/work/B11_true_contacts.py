"""Fresh, correctly graded high and angular-two contact ranks on common rationally liftable integral flags."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations,product
from math import gcd,lcm
from pathlib import Path
from zipfile import ZipFile
import argparse,json
import numpy as np
from B11_contacts import W,PROJ,CHI,SOURCE,PM,PERM,O,es,ts,emap,tmap,exterior,closed_masks,positions,TYPES,digest
from B11_hook_exact import qt
from B11_fibre import rank_rows
from B11_legacy import MEMBERS,ARCHIVE
from seven_gram_symmetric_cartan import base_indices
from seven_gram_crossed_cartan import crossed_indices
ORI=np.kron(np.eye(7,dtype=int),np.array(((0,1),(-1,0)),dtype=int))
def coeff(T,c,p):
    if not len(c):return int(T.sum()%p)
    v=T
    for e,w in c:v=v*w[:,e]%p
    return int(v.sum()%p)
def rankmod(A,p):
    piv=[]
    M=A.copy()%p
    for j in range(M.shape[1]):
        r=len(piv)
        if r==M.shape[0]:break
        valid=np.flatnonzero(M[r:,j])
        if not len(valid):continue
        k=r+valid[0];M[[r,k]]=M[[k,r]]
        M[r]=M[r]*pow(int(M[r,j]),-1,p)%p
        v=M[:,j].copy();v[r]=0;M=(M-v[:,None]*M[r])%p;piv.append(j)
    return piv
def flag(L,seed,p):
    rng=np.random.default_rng(seed);Z=[list(map(int,row)) for row in L]
    def reduced(A):return np.array([[int(v)%p for v in a] for a in A],dtype=np.int64)
    for m in range(4,7):
        F=np.asarray(Z,dtype=object)@ORI
        ix=rankmod(reduced(F),p)
        assert len(ix)==m
        free=[j for j in range(14) if j not in ix]
        pivot=qt([[f[j] for j in ix] for f in F])
        while True:
            a=[0]*14
            for j in free:a[j]=int(rng.integers(-4,5))
            vals=pivot.solve(qt([[-sum(f[j]*a[j] for j in free)] for f in F]))
            for j,v in zip(ix,vals.entries()):a[j]=Q(str(v))
            den=lcm(*(Q(v).denominator for v in a));a=[int(x*den) for x in a];g=gcd(*a)
            if not g:continue
            a=[x//g for x in a]
            if len(rankmod(reduced([*Z,a]),p))==m+1:break
        assert all(sum(x*y for x,y in zip(f,a))==0 for f in F);Z.append(a)
    Lm=reduced(Z)
    assert not np.any(Lm@ORI@Lm.T%p)
    return np.asarray(Z,dtype=object),Lm
def read(name):
    f=SOURCE/('seven-gram-'+name+'.json')
    if f.is_file():return json.loads(f.read_bytes())
    with ZipFile(ARCHIVE) as z:return json.loads(z.read('research/work/'+f.name))
def orbit_bundle(l,z,p):
    d4=exterior(l,p);d6=exterior(z[:6],p);d7=exterior(z,p);d5=exterior(z[:5],p)
    ma=d4[closed_masks(es)][emap];T=d6[closed_masks(ts)][tmap]
    X=np.zeros((5040,4,4),dtype=np.int64)
    C=np.zeros((3,5040),dtype=np.int64);bil=l.T@O@l%p
    for ix,phase,b,k in crossed_indices():
        term=phase*d6[ix]%p
        X+=term[:,None,None]*((l[:,b].T[:,:,None]*l[:,k].T[:,None,:])%p)
        for j,off in enumerate((0,2,4)):
            a=2*PM[:,off]
            C[j]+=term*((bil[b,a]*bil[k,a+1]-bil[b,a+1]*bil[k,a])%p)
    return d7,d5,ma,T,X%p,C%p
def restrict(l,z,p,db,want=('scalar','alternating','historical','hook','square')):
    from seven_gram_angular_two_hook import slots
    d7,d5,ma,T,X,C=orbit_bundle(l,z,p);out={}
    if 'scalar' in want:
        out['scalar']=[coeff(np.ones(5040,dtype=np.int64),[(es.index(tuple(e)),ma) for e in pat],p) for pat in db['scalar']]
    def dot(A,B,q):return (A*B[q]).sum(axis=(1,2))%p
    DX=O@X@O.T%p
    if 'alternating' in want:
        vals=[];cache={}
        for kind,pat in db['alternating']:
            if kind=='triples':
                ti,edges=pat;i,j=TYPES[ti];v=T[:,i]*T[:,j]%p
            elif kind=='cross':
                i,j,edges=pat;v=C[i]*T[:,j]%p
            elif kind=='double':
                i,j,seq,edges=pat;v=C[i]*C[j,PERM(seq)]%p
            else:
                seq,edges=pat;key=tuple(seq)
                if key not in cache:cache[key]=dot(X,DX,PERM(seq))
                v=cache[key]
            vals.append(coeff(v,[(e,ma) for e in edges],p))
        out['alternating']=vals
    if 'square' in want:
        sq=db['square'];G=[dot(X,DX,PERM(seq)) for seq in sq['pair_types']];vals=[]
        for kind,*args in sq['patterns']:
            if kind=='4T':
                t,edges=args;v=np.ones(5040,dtype=np.int64)
                for i in t:v=v*T[:,i]%p
            elif kind=='Y2T2':
                a,(b,c),e=args;v=G[a]*T[:,b]%p*T[:,c]%p;edges=[e]
            else:
                a,b,seq=args;v=G[a]*G[b][PERM(seq)]%p;edges=[]
            vals.append(coeff(v,[(e,ma) for e in edges],p))
        out['square']=vals
    if 'hook' in want:
        ts={};sc=[];basis=[(4,5),(0,4),(0,1)]
        for a,b in basis:
            vv=np.zeros(5040,dtype=np.int64)
            for s in (0,1):
                x,si=slots(s);y,sj=base_indices(a,b,3,1-s)
                vv+=((-1)**s)*si*sj*d7[x]*d5[y]
            sc.append(vv%p)
        def tensor(ends):
            if ends in ts:return ts[ends]
            a,b,d=ends;v=np.zeros((5040,4,4),dtype=np.int64)
            for s,t in product((0,1),repeat=2):
                x,si=slots(s);y,sj=base_indices(a,b,d,t)
                c=(-1)**(s+t)*si*sj*d7[x]*d5[y]%p
                h=l[:,2*PM[:,3]+1-s].T;j=l[:,2*PM[:,d]+1-t].T
                v+=c[:,None,None]*(h[:,:,None]*j[:,None,:]%p)
            v%=p;ts[ends]=(v,O@v@O.T%p);return ts[ends]
        vals=[]
        for a,b,seq,e,f in db['hook_base']['patterns']:
            v=sc[a]*sc[b][PERM(seq)]%p;vals.append(coeff(v,[(e,ma),(f,ma)],p))
        cached={}
        for variant in ('hook_bridge','hook_more'):
            rg=db[variant];base=tuple(rg.get('base',(4,5,6)))
            for small,seq,e,*same in rg['patterns']:
                key=(tuple(small),tuple(seq),not same or same[0],base)
                if key not in cached:
                    R=tensor(tuple(small))[1]
                    if not key[2]:R=R.swapaxes(1,2)
                    cached[key]=dot(tensor(base)[0],R,PERM(seq))
                vals.append(coeff(cached[key],[(e,ma)],p))
        out['hook']=vals
    if 'historical' in want:
        from B11_legacy import compute
        data=db['hist'];m,_=compute(l,z[4:6],data['patterns'],data['base_pairs'],p)
        out['historical']=[m[:,0,0].tolist(),((2*(m[:,0,2]+m[:,2,0])-4*m[:,1,1])%p).tolist()]
    return out
def load_data():
    return dict(scalar=json.loads((CHI/'SCALAR-CONTACT-BLOCK.json').read_bytes())['patterns'],
                alternating=json.loads((CHI/'ALTERNATING-CONTACT-BLOCK.json').read_bytes())['recipes'],
                hist=read('polarized-bridges'),square=read('angular-two-square'),hook_base=read('angular-two-hook'),
                hook_bridge=read('hook-bridges'),hook_more=read('hook-overlap'))
def run(n,p):
    import sys
    sys.path.insert(0,str(CHI/'work/hooks'))
    from seven_gram_two_triples import fixture
    from seven_gram_angular_two_hook import extend_flag
    db=load_data()
    p0=1009
    s0=db['hook_base']['seeds'][0];f=fixture(s0,True);z=extend_flag(f[3],s0)
    ref=restrict(f[2],z,p0,db,('hook','square'))
    assert db['square']['seeds'][0]==s0
    assert ref['hook']==db['hook_more']['matrix'][0]
    assert ref['square']==db['square']['matrix'][0]
    files=sorted((CHI/'work/symmetric-contact-block').glob('frame-*.json'))[:n]
    outputs={};frame_info=[];accepted=[]
    for j,path in enumerate(files):
        a=json.loads(path.read_bytes());L=np.array(a['L'],dtype=object)
        lm=np.array([[int(x)%p for x in row] for row in L],dtype=np.int64)
        biv=np.array([[lm[h,2*i]*lm[k,2*i+1]-lm[h,2*i+1]*lm[k,2*i] for h,k in combinations(range(4),2)] for i in range(7)])%p
        if len(rankmod(lm,p))<4 or len(rankmod(biv,p))!=5:continue
        Z,zm=flag(L,473813+a['seed'],p);raw=restrict(lm,zm,p,db)
        for k,v in raw.items():
            if k=='historical':outputs.setdefault(k,[]).extend(v)
            else:outputs.setdefault(k,[]).append(v)
        frame_info.append(dict(source=path.name,source_sha256=digest(path),added_isotropic_rows=[[str(c) for c in r] for r in Z[4:]]))
        accepted.append(a['seed'])
        if len(accepted)%35==0:print('flags',len(accepted),flush=True)
    data={k:np.array(v,dtype=np.int64) for k,v in outputs.items()};result={}
    for k,v in data.items():
        i,ix=rank_rows(v,p);mat=v[i][:,ix]
        from B11_restore import det_mod
        result[k]=dict(rank_at_least=len(i),minor_mod_p=int(det_mod(mat,p)),rows=i,columns=ix,physical_spinor_degree=24)
    b=W/f'B11-true-matrices-{p}.npz';np.savez_compressed(b,**data)
    dst=W/f'B11-true-contacts-{p}.json'
    deps=[Path(__file__),W/'B11_contacts.py',W/'B11_fibre.py',W/'B11_legacy.py',W/'B11_restore.py',
        CHI/'SCALAR-CONTACT-BLOCK.json',CHI/'ALTERNATING-CONTACT-BLOCK.json']
    for name in ('angular-two-hook','hook-bridges','hook-overlap','angular-two-square'):
        f=SOURCE/('seven-gram-'+name+'.json')
        if f.is_file():deps.append(f)
    from hashlib import sha256
    with ZipFile(ARCHIVE) as z:
        member_hashes={s:sha256(z.read(s)).hexdigest() for s in [MEMBERS[0],*[f'research/work/seven-gram-{k}.json' for k in ('angular-two-hook','hook-bridges','hook-overlap','angular-two-square')]]}
    dst.write_text(json.dumps(dict(prime=p,frames=len(accepted),archive_first_frame_controls={k:len(v) for k,v in ref.items()},blocks=result,integral_flags=frame_info,
         archive_members=member_hashes,matrices=b.name,matrices_sha256=digest(b),inputs={s.name:digest(s) for s in deps}),separators=(',',':'))+'\n',encoding='utf-8')
    print({k:(a['rank_at_least'],a['minor_mod_p']) for k,a in result.items()},digest(dst),flush=True)
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--count',type=int,default=244);ap.add_argument('--prime',type=int,default=1009)
    v=ap.parse_args();run(v.count,v.prime)

