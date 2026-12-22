"""Exact integral Fourier margins for quadratic toric shear, with determinant bounds and independent source."""
from small_shear_margins import np,frame,pieces,nodeweights,NODES,interpolate,MARG,W,hc,Projection,pivots,fastprice
from shear_dag import evaluate
from lagrangian_exact_detector import primes
from clebsch_fourier_exact import system,flint_types
from clebsch_jet_probe import source_graphs
from neutral_pair_space import determinant
from hashlib import sha256
from itertools import product
from math import factorial,comb,prod
from time import monotonic
from collections import Counter
import json,sys
def path(pat,fid):return hc.HERE/('small-shear-exact-%s-f%d.npz'%(pat,fid))
def cap(K,T):
    F=[[(tuple(map(int,k+a*W))) for k,t in zip(ks,ts) for a in range(t+1)] for ks,ts in zip(K,T)]
    modes=list(product(*F));H=[tuple(x+y for x,y in zip(k,l)) for k,l in modes]
    t=max(abs(determinant((k,l,a,b))) for k,l in modes for a in H for b in H)
    d=max(abs(determinant((k,l,a,b))) for k,l in modes for a,b in modes)
    _,weights=source_graphs();ww=max(1,sum(map(abs,weights)));bound=0
    for m,n in MARG:
        r=sum(x*y for x,y in zip(m+n,T[0]+T[1]))
        if r>=2:
            num=factorial(8)**2//prod(map(factorial,m+n))*comb(r,2)
            bound=max(bound,num*ww*t**6*d)
    return bound,t,d,ww
def one(tag,fid,save):
    pt=path(tag,fid)
    if pt.exists():print('reusing verified exact frame',tag,fid,flush=True);return
    st=monotonic();K,T=frame(fid,tuple(map(int,tag)));F=pieces(K,T);bd,th,dh,ww=cap(K,T);used=[]
    V=np.zeros((405,788),dtype=object);M=1
    for p in primes():
        rows=[]
        for i in range(0,405,12):
            w=nodeweights(NODES[i:i+12])
            raw=[(w@(z%p).reshape(3,6,-1)%p).reshape(3,len(w),z.shape[2],6) for z in F]
            a,y=evaluate(raw,p);rows.append(np.column_stack((a[2],y[2])))
        z=interpolate(np.vstack(rows),p);V+=M*np.asarray((z-np.asarray(V%p,np.int64))*pow(M,-1,p)%p,dtype=object)
        M*=p;used.append(p);print('exact shear',tag,fid,'CRT bits',M.bit_length(),'required',(2*bd).bit_length(),'elapsed',round(monotonic()-st,1),flush=True)
        if M>2*bd:break
    V=np.where(V*2>M,V-M,V);assert int(abs(V).max())<=bd
    ref=np.load(hc.HERE/('small-shear-'+tag+'.npz'))['binary'][fid].astype(np.int64);ref[:,-1]=80*ref[:,-1]%1009
    assert np.array_equal(np.asarray(V%1009,np.int64),ref)
    if save:np.savez_compressed(pt,raw=V.astype('S'),primes=np.asarray(used),limit=str(bd),max_t=th,max_d=dh,source_weight_norm=ww)
    print('verified frame',fid,'all',V.size,'signed integers','maximum actual bits',max(map(lambda x:abs(x).bit_length(),V.flat)),flush=True)
def rational(filename,save):
    sel=hc.HERE/filename;d=json.loads(sel.read_bytes());labels=d['selected'];files={(q,i):path(q,i) for q,i,j,c in labels};data={k:np.load(p)['raw'] for k,p in files.items()}
    A=np.array([[int(a) for a in data[q,i][j]] for q,i,j,c in labels],dtype=object);n=len(A)
    T=system(A[:,:-1],A[:,-1]);m=np.asarray(T%1009,np.int64);col=pivots(m,1009)[0];assert 375 in col
    ix=pivots(m[:,col].T,1009)[0];Z,R=flint_types();b=R(Z(T[ix][:,col].tolist()).transpose()).solve(R(Z([[80*int(j==375)] for j in col])),algorithm='dixon')
    num,den=b.numer_denom();v=[int(num[j,0]) for j in range(len(ix))];den=int(den)
    assert all(sum(x*T[k,j] for k,x in zip(ix,v))==den*80*int(j==375) for j in range(376))
    use=[(labels[k],x) for k,x in zip(ix,v) if k<n and x];cost=sum(t[-1] for t,x in use)
    rec=dict(selection_sha256=sha256(sel.read_bytes()).hexdigest(),frames_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in files.values()},
           pinned_public={p.name:s for p,s in hc.PINS.items()},support=[t for t,x in use],numerators=[str(x) for t,x in use],
           denominator=str(den),auxiliary=[k-n for k,x in zip(ix,v) if k>=n and x],auxiliary_numerators=[str(x) for k,x in zip(ix,v) if k>=n and x],
           certified_columns=376,raw_ten_wave_product_occurrences=cost,marked_total_shift_order=2)
    if save:(hc.HERE/('small-shear-normalized-'+sel.stem+'.json')).write_text(json.dumps(rec,indent=2)+'\n',encoding='utf-8')
    print('rational normalized finite nine-Killing detector',len(use),'margins',cost,'ordinary trace constituents',len(str(den)),'denominator digits, checked all 376 identities',flush=True)
if __name__=='__main__':
    if sys.argv[1]=='frame':
        for j in range(int(sys.argv[3]),int(sys.argv[4])):one(sys.argv[2],j,'--save' in sys.argv)
    else:rational(sys.argv[2],'--save' in sys.argv)

