"""Exact hyperoctahedral branching of five-soft occupation spaces of S_lambda(C^5)."""
from collections import Counter,defaultdict
from functools import cache
from itertools import product,combinations,combinations_with_replacement
from math import factorial,prod
from time import process_time
import argparse,json
from cyclic_nine_grades import np
from all_ward_menus import COST,read,check_stop,shapes,dimension
from A0022_orthogonal import schur
from horizontal_grade_tests import sopair

@cache
def partitions(n,cap=None):
    if not n:return ((),)
    return tuple((v,)+u for v in range(min(n,cap or n),0,-1) for u in partitions(n-v,v))

@cache
def sn(sh,cycles):
    # Murnaghan-Nakayama with beta numbers: sliding one bead k places
    # removes a rim hook. Crossed beads record its leg length.
    sh=tuple(x for x in sh if x)
    if not cycles:return int(not sh)
    if sum(sh)!=sum(cycles):return 0
    k=cycles[0];b=tuple(x+len(sh)-1-i for i,x in enumerate(sh));ans=0
    for i,a in enumerate(b):
        new=a-k
        if new<0 or new in b:continue
        u=sorted(b[:i]+b[i+1:]+(new,),reverse=True);n=len(u)
        nu=tuple(y+i+1-n for i,y in enumerate(u) if y+i+1>n)
        ans+=(-1)**sum(new<v<a for v in b)*sn(nu,cycles[1:])
    return ans

def zfactor(x):
    return prod(k**m*factorial(m) for k,m in Counter(x).items())

def group():
    # The same bipartition list indexes signed conjugacy classes and irreps.
    classes=[(a,b) for k in range(6) for a in partitions(5-k) for b in partitions(k)]
    X=[];sizes=[]
    for a,b in classes:
        cy=a+b;sizes.append(3840//(2**len(cy)*zfactor(a)*zfactor(b)))
        row=[]
        for A,B in classes:
            val=0
            for mask in range(1<<len(cy)):
                pos=tuple(sorted((x for j,x in enumerate(cy) if not(mask>>j&1)),reverse=True))
                if sum(pos)!=sum(A):continue
                neg=tuple(sorted((x for j,x in enumerate(cy) if mask>>j&1),reverse=True))
                val+=(-1)**((mask>>len(a)).bit_count())*sn(A,pos)*sn(B,neg)
            row.append(val)
        X.append(row)
    C=np.asarray(X,np.int64);size=np.array(sizes,np.int64);assert sum(sizes)==3840
    assert np.array_equal(C.T@(size[:,None]*C),3840*np.eye(len(X),dtype=np.int64))
    return classes,C,size

@cache
def symmetric_power_trace(cycles_and_powers):
    # Coefficient of prod(h_a[p_d]) in the power-sum basis; common
    # denominator prod(a!). Average exactly over permutations in each slot.
    stage={():1};denom=1
    for d,a in cycles_and_powers:
        denom*=factorial(a);parts=[(tuple(d*k for k in mu),factorial(a)//zfactor(mu)) for mu in partitions(a)]
        after=defaultdict(int)
        for mu,count in stage.items():
            for nu,coeff in parts:after[tuple(sorted(mu+nu,reverse=True))]+=count*coeff
        stage=after
    assert sum(stage.values())==denom
    return stage,denom

def assignments(ds,n):
    if not ds:
        if n==0:yield ()
        return
    for a in range(min(8,n//ds[0])+1):
        for t in assignments(ds[1:],n-a*ds[0]):yield (a,)+t

def branches(bs,classes,X,size):
    ch=[]
    for pos,neg in classes:
        h=[1]+[0]*16
        for cy,sg in ((pos,1),(neg,-1)):
            for d in cy:
                for j in range(d,17):h[j]+=sg*h[j-d]
        ch.append([schur(b,h,True,0) for b in bs])
    mat=np.asarray(ch,np.int64).T@(size[:,None]*X);assert np.all(mat%3840==0)
    br=mat//3840;assert np.all(br>=0)
    return br

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--profile',default='seeded-ward-profiles');z=ap.parse_args()
    tic=process_time();sdata=read(COST/('five-soft-prices-'+z.profile+'.json'))
    pay={(x['w'],tuple(x['h'])):x['rates'] for x in sdata['occupations']}
    jets=read(COST/'partial-shape-capacity.json')['rows']
    labelmap={tuple(x['shape']):[(tuple(b),m) for b,m,u in x['labels']] for x in jets}
    bs=sorted({b for v in labelmap.values() for b,m in v});idx={b:i for i,b in enumerate(bs)}
    classes,X,size=group();B=branches(bs,classes,X,size);idc=classes.index(((1,1,1,1,1),()))
    dims=X[idc];assert np.all(dims>0) and int(dims@dims)==3840
    for i,b in enumerate(bs):
        a,c=sopair(b);assert B[i]@dims==(2*a+3)*(2*c+1)*(a-c+1)*(a+c+2)//6
    rates=[];ncheck=0
    for w in (2,4,6,8,10):
        check_stop();n=20-2*w;ss=shapes(w);hists=sorted(h for ww,h in pay if ww==w);ix={h:j for j,h in enumerate(hists)}
        pr=np.array([pay[w,h] for h in hists])
        mus=list(partitions(n));mix={mu:j for j,mu in enumerate(mus)}
        chars=np.array([[sn(tuple(sh),mu) for mu in mus] for sh in ss],np.int64)
        traces=np.zeros((len(ss),len(hists),len(classes)),np.int64)
        computed={}
        for c,(pos,neg) in enumerate(classes):
            ds=pos+neg
            for aa in assignments(ds,n):
                h=tuple(sorted(v for d,v in zip(ds,aa) for _ in range(d)))
                key=tuple(sorted((d,a) for d,a in zip(ds,aa) if a))
                if key not in computed:
                    coeff,den=symmetric_power_trace(key);v=np.zeros(len(mus),np.int64)
                    for mu,k in coeff.items():v[mix[mu]]=k
                    vv=chars@v;assert den*int(np.abs(chars).max())<2**63 and np.all(vv%den==0);computed[key]=vv//den
                sig=(-1)**sum(aa[len(pos):]);traces[:,ix[h],c]+=sig*computed[key]
        mult=traces@(size[:,None]*X);assert not np.any(mult%3840)
        mult//=3840;assert not np.any(mult<0)
        for j,sh in enumerate(ss):
            moments=mult[j];assert int(moments.sum(axis=0)@dims)==dimension(sh)
            assert np.array_equal(moments@dims,traces[j,:,idc])
            old=next(t for t in sdata['full_shapes'] if tuple(t['s'])==sh)
            assert dict((tuple(h),v) for h,v in old['weight_spaces'])=={h:int(v) for h,v in zip(hists,traces[j,:,idc]) if v}
            expected=sum(m*B[idx[b]] for b,m in labelmap[sh]);assert np.array_equal(expected,moments.sum(axis=0))
            for b,m in labelmap[sh]:
                active=B[idx[b]]>0
                # A grade h contains an entire signed-permutation orbit of
                # soft occupations. The remaining grades are its complement.
                req=np.any(moments[:,active]>0,axis=1)
                assert np.any(req);f=pr[req].max(axis=0).tolist()
                rates.append(dict(w=w,shape=','.join(map(str,sh)),b=b,rates=f,required=int(req.sum())))
            ncheck+=len(hists)*len(classes)
        print('weight',w,'shape x occupations',len(ss)*len(hists),'seconds',round(process_time()-tic,2),flush=True)
    out=dict(profile=z.profile,rows=rates,bipartitions=classes,orthogonal_branch=[[b,B[i].tolist()] for i,b in enumerate(bs)],
             block_counts_verified=ncheck,group_order=3840,cpu_s=process_time()-tic)
    check_stop();(COST/('five-soft-label-prices-'+z.profile+'.json')).write_text(json.dumps(out,separators=(',',':'))+'\n','ascii')
if __name__=='__main__':main()
