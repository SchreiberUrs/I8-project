"""Independently project final primitive ordinary waves back onto every strict column at several primes."""
from itertools import product,permutations
from fractions import Fraction as Q
from time import process_time
import argparse,json,sys
from one_center_upper import centered,fmatrix,primitive,vertices
from single_site_tensor import COST,FREQ,DIMS,PAT,np,read,check_stop
from single_site_selection import inttable
from single_site_literal import source_graphs
from rank_three_quadratic_center import inverse,det,transpose
from bench_b21_join import single_core

def mod(q,p):
    q=Q(q);return q.numerator%p*pow(q.denominator%p,-1,p)%p
def dehex(x):return int(x,16)
def evaluate(A,fs,p):
    v=A.reshape(DIMS+(-1,))
    for i,f in enumerate(fs):v=(f@v.reshape(len(f),-1)%p).reshape(v.shape[1:])
    return v

def main():
    ap=argparse.ArgumentParser();ap.add_argument('kind');ap.add_argument('--geometry',action='store_true');ap.add_argument('--rays',action='store_true');ap.add_argument('--hybrid',action='store_true');ap.add_argument('--linear',action='store_true');ap.add_argument('--anchored',action='store_true');z=ap.parse_args();assert z.kind.replace('-','').isalnum()
    single_core();check_stop();sys.set_int_max_str_digits(0);st=process_time()
    if z.rays:
        src=f'ray-exact-upper-4-0-{z.kind}.json';parent=read(COST/src);rule=min(parent['offers'],key=lambda r:r['total'])
        dirs=parent['primitive_physical_rays'];terms=[]
        for r in rule['rows']:
            sc=int(r['numerator'])*Q(r['wave_scale']);legs=[dirs[t][0] for t in r['rays']]
            terms.append(dict(multiplier=[hex(sc.numerator),hex(sc.denominator)],physical=[[hex(x) for x in b] for b in legs]))
    else:
        src=f'anchored-upper-{z.kind}.json' if z.anchored else f'linear-upper-{z.kind}.json' if z.linear else f'hybrid-upper-{z.kind}.json' if z.hybrid else f'geometry-upper-{z.kind}.json' if z.geometry else f'block-priced-upper-{z.kind}-0.json'
        rule=read(COST/src);terms=rule['terms']
    with np.load(COST/'single-site-exact-tensor.npz') as f:base=inttable(f['tensor']);V=inttable(f['aux'])
    cen=rule['center'] if z.geometry or z.hybrid or z.linear else centered()['old'][4];hp0=vertices(cen);IT=inverse(fmatrix(cen['center']))
    files=sorted((COST/'single-site-raw-grid').glob('raw-*.npy'));raw=np.vstack([np.load(f) for f in files])[:,-1]
    S,W=source_graphs();ss=(0,1,3,4,5,6);P=np.asarray(list(permutations(range(8))),np.int16)
    slots=[i for i,n in enumerate(PAT) for j in range(n)]
    result=[];tested=0
    for p in (1009,10007,65521,100003,65537):
        if tested>=3:break
        if int(rule['denominator'])%p==0 or any(dehex(r['multiplier'][1])%p==0 for r in terms):continue
        check_stop();m=np.array([[mod(y,p) for y in row] for row in IT],np.int64)
        hp=[tuple(mod(x,p) for x in row) for row in hp0]
        M=np.asarray(base%p,np.int64);A=np.asarray(V%p,np.int64);final=np.zeros(376,np.int64)
        literal=[]
        for k,r in enumerate(terms):
            if z.anchored:
                cr=rule['centers'][r['site']];mt=inverse(fmatrix(cr['center']));hpt=vertices(cr)
                m=np.array([[mod(y,p) for y in row] for row in mt],np.int64);hp=[tuple(mod(x,p) for x in row) for row in hpt]
            fields=[tuple(dehex(x)%p for x in ps) for ps in r['physical']];fs=[]
            for i,b in enumerate(fields):
                v=m@np.asarray(b,np.int64)%p;h=FREQ[i];j=next(j for j,x in enumerate(h) if x)
                a,b0,c=[(int(v[t])-int(v[j])*h[t]*pow(h[j]%p,-1,p))%p for t in range(4) if t!=j]
                fs.append(np.array([a*a-a*b0-a*c,b0*b0-a*b0-b0*c,c*c-a*c-b0*c,a*b0,a*c,b0*c] if i<2 else [a,b0,c],np.int64)%p)
            weight=dehex(r['multiplier'][0])%p*pow(dehex(r['multiplier'][1])%p,-1,p)%p
            final=(final+weight*evaluate(M,fs,p))%p
            if k in (0,len(terms)//2,len(terms)-1) or (not any(s['source'] for s in literal) and evaluate(raw%p,fs,p).item()%p):
                h=[hp[i] for i in slots];b=[fields[i] for i in slots];D=np.zeros((8,8),np.int64);T=np.zeros((8,8,8),np.int64)
                for i,j in product(range(8),repeat=2):
                    D[i,j]=int(det(transpose([h[i],b[i],h[j],b[j]])))%p
                    for l in range(8):T[i,j,l]=int(det(transpose([h[i],b[i],h[j],h[l]])))%p
                got=0
                for g,w in zip(S,W):
                    if not w:continue
                    v=D[P[:,2],P[:,7]].copy()
                    for t,s0 in enumerate(ss):v=v*T[P[:,s0],P[:,g[2*t]],P[:,g[2*t+1]]]%p
                    got=(got+int(w)*int(v.sum()))%p
                expected=4*int(evaluate(raw%p,fs,p).item())%p;assert expected==got
                literal.append(dict(term=k,source=got))
        for j,x in rule['auxiliary']:final=(final+int(x)%p*A[j])%p
        assert np.all(final[:-1]==0) and final[-1]==80*int(rule['denominator'])%p
        tested+=1;result.append(dict(prime=p,columns=len(final),fully_labelled_source=literal,normalized=80))
    assert tested==3 and any(u['source'] for r in result for u in r['fully_labelled_source'])
    out=dict(source=src,controls=result,cpu_s=process_time()-st)
    check_stop();(COST/(('anchored-controls-' if z.anchored else 'linear-controls-' if z.linear else 'ray-controls-' if z.rays else 'hybrid-controls-' if z.hybrid else 'geometry-controls-' if z.geometry else 'block-controls-')+z.kind+'.json')).write_text(json.dumps(out)+'\n','ascii')
    print(z.kind,'reprojected physical products',len(terms),'independent strict tests',376*tested,'raw source controls',result,'CPU',round(out['cpu_s'],2),flush=True)
if __name__=='__main__':main()
