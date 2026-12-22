"""Skip one or more powers of the longitudinal hardening in the marked quotient."""
from B7_five_relative_windows import *
import B7_five_relative_windows as B
def calc(old,new,un,cut):
    base=Leg(0,0,False);mark=Leg(1,new,True)
    aa,mp,ss,oo=B.actual,B.multpol,B.RWindow.single,B.options
    @cache
    def actual2(g,n):
        return shape_dim(new,n)-shape_dim(old,n) if g==mark else aa(g,n)
    def mult2(g):
        return comb(8+new,8)-comb(8+old,8) if g==mark else mp(g)
    @cache
    def screen(T,g,j,n,K):
        return ((T.const(((new,j,n,K),))-T.const(((old,j,n,K),)))%T.p if g==mark else ss(T,g,j,n,K))
    def opts(g,r):
        if g!=mark:return oo(g,r)
        return [(n,2) for n in range(r) if actual2(g,n)]+[(r,1)]+[(n,0) for n in range(r,new+4) if actual2(g,n)<128*mult2(g)]
    B.actual=actual2;B.multpol=mult2;B.RWindow.single=screen;B.options=opts
    try:
        B.torus.cache_clear()
        return window([(base,4),(mark,1)],{base:un,mark:cut})
    finally:B.actual=aa;B.multpol=mp;B.RWindow.single=ss;B.options=oo
def main():
    data=[]
    for old,new in ((0,4),(0,6),(2,6)):
        for un in (2,3,4):
            for r in range(0,new+3):
                z,L,p=calc(old,new,un,r);d=concise(z)
                data.append(dict(old=old,new=new,cut=(un,r),dims=d,rows=z,primes=p,period=L))
                if un==3:print(old,new,un,r,d,flush=True)
    p=R/'B7-mark-skip.json';p.write_text(json.dumps(dict(rows=data,inputs={q.name:sha256(q.read_bytes()).hexdigest() for q in (Path(__file__),R/'B7_five_relative_windows.py')}),separators=(',',':'))+'\n')
    print(sha256(p.read_bytes()).hexdigest())
if __name__=='__main__':main()
