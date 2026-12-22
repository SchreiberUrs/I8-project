"""Ordinary amplitude-kernel bounds with the marked soft polarization fully padded."""
from B7_five_relative_windows import *
def calc(w,cut,R0=3):
    import B7_five_relative_windows as B
    origopts=B.options;origdim=B.actual;origfun=B.RWindow.single
    mark=Leg(1,w,True);base=Leg(0,0,False);terms=[(base,4),(mark,1)]
    def opt(g,r):
        if g.tag!=1:return origopts(g,r)
        return [(a,2) for a in range(r)]+[(r,1)]
    def sz(g,n):
        if g.tag==1:return 128*multpol(g)
        return origdim(g,n)
    @cache
    def single(T,g,j,n,K):
        if g.tag!=1:return origfun(T,g,j,n,K)
        H=T.b4((2*w,0,0,0),j)
        if K==1:return H
        P=T.b4((3,1,1,1),j) if (w+n)%2 else (T.b4((2,2,2,0),j)+T.b4((4,0,0,0),j))
        return H*P%T.p
    B.options=opt;B.actual=sz;B.RWindow.single=single
    try:
        B.torus.cache_clear()
        return window(terms,{base:R0,mark:cut})
    finally:
        B.options=origopts;B.actual=origdim;B.RWindow.single=origfun
if __name__=='__main__':
    rows=[]
    for w in (0,2,4):
        for un in (2,3,4):
            for r in range(5):
                v,L,ps=calc(w,r,un);ds=concise(v);print(w,un,r,ds,flush=True)
                rows.append(dict(w=w,cut=(un,r),dimensions=ds,rows=v,period=L,primes=ps))
    p=R/'B7-relaxed-mark.json';p.write_text(json.dumps(dict(rows=rows,inputs={q.name:sha256(q.read_bytes()).hexdigest() for q in (Path(__file__),R/'B7_five_relative_windows.py')}),separators=(',',':'))+'\n')
    print(sha256(p.read_bytes()).hexdigest())
