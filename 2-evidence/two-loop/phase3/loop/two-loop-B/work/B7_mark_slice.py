"""Four genuine unmarked minimum legs on the marked-amplitude divisor, by Spin9 screen species."""
from B7_five_relative_windows import *
import B7_five_relative_windows as B
from B7_intrinsic_char import weyldim
def compute(weight,n,r,w=4):
    base=Leg(0,0,False);mark=Leg(1,w,False)
    op,sz,ss=B.options,B.actual,B.RWindow.single
    def options(g,cut):return [(n,2)] if g==mark else op(g,cut)
    def size(g,level):
        if g!=mark:return sz(g,level)
        rr=(7,5,3,1);x=[a+b for a,b in zip(weight,rr)]
        return int(prod(F(a,b) for a,b in zip(x,rr))*prod(F(x[i]**2-x[j]**2,rr[i]**2-rr[j]**2) for i,j in combinations(range(4),2)))
    @cache
    def screen(T,g,j,level,K):return T.b4(weight,j) if g==mark else ss(T,g,j,level,K)
    B.options=options;B.actual=size;B.RWindow.single=screen
    try:
        B.torus.cache_clear()
        return window([(base,4),(mark,1)],{base:r,mark:n})
    finally:B.options=op;B.actual=sz;B.RWindow.single=ss
def main():
    out=[]
    for n,w in ((0,(4,0,0,0)),(0,(2,2,2,0)),(0,(0,0,0,0)),(1,(3,1,1,1)),(2,(4,0,0,0)),(2,(2,2,2,0))):
        for cut in (2,3,4):
            z,L,p=compute(w,n,cut);r=dict(n=n,screen=w,cut=cut,dimensions=concise(z),rows=z,primes=p,period=L)
            out.append(r);print(n,w,cut,r['dimensions'],flush=True)
    p=R/'B7-mark-divisor.json';p.write_text(json.dumps(dict(data=out,inputs={q.name:sha256(q.read_bytes()).hexdigest() for q in (Path(__file__),R/'B7_five_relative_windows.py')}),separators=(',',':'))+'\n')
    print(sha256(p.read_bytes()).hexdigest())
if __name__=='__main__':main()
