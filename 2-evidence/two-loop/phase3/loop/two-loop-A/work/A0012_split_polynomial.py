"""Exact polynomial for both conditional Wick traces of the one-pair split.
Propagate the eleven tangent matrices and their Witt Laplacian together.
"""
from A0012_pauli_metric_split import *
from A0012_quartic_polynomial import simplex,differences,powers
import hashlib,gzip
def lincomb(q,series):
    base=series[0]
    for a,x in zip(q,series[1:]):
        if a and x.nnz:base=base+a*x
    return base
def make_engine(path,label,cnf):
    hs,pol,ferm,S=raw_fields(1,*cnf);coord=[unit(11,i) for i in range(11)]
    pols=[{} for _ in range(14)] # E1, E3, gradients, Laplacian
    for j in range(5):pols[0][(j,)]=e1(label,cnf,j)
    def take(k,x,A,n=1):
        if any(i>=5 for i in x) or not n:return
        pols[k][x]=pols[k].get(x,0)+n*A
    for x in combinations_with_replacement(range(11),3):
        if sum(i>=5 for i in x)>1 and x.count(10)<2:continue
        A=e3(label,cnf,x);take(1,x,A)
        for j,i in enumerate(x):
            rem=x[:j]+x[j+1:];take(2+i,rem,A)
            for l,k in enumerate(rem):
                if k==dual(i):take(13,rem[:l]+rem[l+1:],A)
    # Slice the initial form labels and the final spinor labels simultaneously.
    rr=set();cc=set()
    for v in pols:
        for A in v.values():
            a=A.tocoo();rr.update(a.row);cc.update(a.col)
    cstart=sorted(rr);send=sorted(cc)
    ends=[]
    for z in pols:
        ix=[];js=[];vals=[];terms=[]
        for x,mat in sorted(z.items()):
            a=mat[cstart,:][:,send].T.tocoo()
            if a.nnz:
                ix.extend([len(terms)]*a.nnz);js.extend((a.row*len(cstart)+a.col).tolist());vals.extend(a.data.tolist());terms.append(x)
        ends.append((terms,csr(ix,js,vals,(len(terms),len(send)*len(cstart)))))
    C=free()[0];plans=[];p=ZERO;spin=False
    for i in path:
        nxt=add(p,hs[i])
        if i in ferm:
            sg=-1 if spin else 1;base=scale(-1,nxt) if spin else p
            def arrow(x):
                t=(dC(x).T@S[i]).tocsr()
                return t if spin else t.T.tocsr()
            factors=[arrow(base)]+[sg*arrow(x) for x in coord]
            spin=not spin
        elif spin:factors=[S[i]]
        else:factors=[rawCS(pol[i],v,hs[i]) for v in (p,*coord)]
        plans.append(factors)
        plans.append([rawN(nxt)]+[rawN(v) for v in coord] if spin else [C])
        p=nxt
    assert spin
    # Last free numerator only emits spin rows tested by the bubble.
    plans[-1]=[v[send,:] for v in plans[-1]]
    plans=[(v,tuple(zm(x) for x in v[1:])) for v in plans]
    def endpoint(k,M,q):
        if not M:return 0
        terms,D=ends[k];res=0
        if not terms:return 0
        mon=[prod(q[i] for i in x) for x in terms]
        for j,x in enumerate(M):
            if x is None:continue
            v=x.reshape((-1,1)).tocsr()
            assert min(D.nnz,v.nnz)*max(1,bound(D))*(1<<19)<2**62
            arr=(D@v).tocoo()
            res+=sum(mon[i]*int(c) for i,c in zip(arr.row,arr.data))*(1<<20)**j
        return res
    def evaluate(q):
        M=zm(C[:,cstart]);grad=[()]*11;lap=()
        for factors,h in plans:
            a=zm(lincomb(q,factors));new=tuple(zmul(a,x) for x in grad)
            l=zmul(a,lap)
            if h:
                cross=()
                for i,x in enumerate(h):cross=zadd(cross,zmul(x,grad[dual(i)]))
                l=zadd(l,zadd(cross,cross))
                new=tuple(zadd(v,zmul(x,M)) for v,x in zip(new,h))
            M=zmul(a,M);grad=new;lap=l
            if not M and not lap and not any(grad):return (0,)*5
        u=endpoint(0,M,q)
        v=endpoint(1,lap,q)+endpoint(13,M,q)+2*sum(endpoint(2+i,grad[dual(i)],q) for i in range(11))
        return u,v,0,0,0
    return evaluate,len(cstart),len(send)
def main():
    rows=json.loads((TRACK/'work/A0012-pauli-split-pivots.json').read_bytes())['pivots'];id=int(sys.argv[1]) if len(sys.argv)>1 else 0
    row=rows[id];path=row['path'];label=row['label'];cnf=(0,0,0);st=perf_counter()
    ev,cols,rows=make_engine(path,label,cnf)
    q=(1,3,-2,1,2);v=ev(q);assert v[:2]==tuple(map(int,row['actual_Q'])),(v,row)
    if '--pilot' in sys.argv:
        print(json.dumps(dict(cols=cols,rows=rows,values=v,seconds=perf_counter()-st)));return
    d=12;pts=list(simplex(5,d));vals={};log=TRACK/f'work/A0012-split-poly-{id}-checkpoint.txt'
    if log.exists():
        for line in log.read_text().splitlines():
            t=json.loads(line);vals[tuple(t[0])]=tuple(map(int,t[1]))
    last=perf_counter()
    with log.open('a',encoding='ascii') as f:
        for j,p in enumerate(pts):
            if j%16==0:
                f.flush()
                if any((root/name).exists() for root in (TRACK,TRACK.parent) for name in ('STOP','PAUSE')):raise SystemExit('control file')
            if p not in vals:
                vals[p]=ev(p);f.write(json.dumps([p,list(map(str,vals[p]))],separators=(',',':'))+'\n')
    sample=perf_counter()-last;poly=powers(differences(vals,pts,d),d)
    for p in [(1,3,-2,1,2),(3,1,-1,4,2)]:
        x=tuple(sum(co[i]*prod(t**n for t,n in zip(p,e)) for e,co in poly.items()) for i in range(2))
        assert x==traces(path,label,p+(0,)*6,cnf)
    raw=json.dumps([[e,list(map(str,c[:2]))] for e,c in sorted(poly.items())],separators=(',',':')).encode()
    (TRACK/f'work/A0012-split-poly-{id}.json.gz').write_bytes(gzip.compress(raw,mtime=0))
    print(json.dumps(dict(id=id,label=label,path=path,cnf=cnf,grid=len(pts),cols=cols,rows=rows,
       coefficient_sha256=hashlib.sha256(raw).hexdigest(),nonzero_monomials=len(poly),
       maximum_degree=max(map(sum,poly)),sample_pass_seconds=sample,total_seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()

