"""Ordinary contact extension along the marked amplitude, with four unmarked physical slots."""
from B7_five_relative_windows import *
import B7_five_relative_windows as B
def calc(w,n,cut,relative=False):
    base=Leg(0,0,False);mark=Leg(1,w,relative)
    op=B.options
    def opts(g,r):
        if g==mark:return [(n,2)] if B.actual(g,n) else []
        return op(g,r)
    B.options=opts
    try:return window([(base,4),(mark,1)],{base:cut,mark:0})
    finally:B.options=op
def main():
    data=[]
    for w,rel in [(0,False),(2,False),(2,True),(4,False),(4,True)]:
        for n in range(13):
            z,L,p=calc(w,n,3,rel);r=dict(w=w,relative=rel,n=n,dimensions=concise(z),rows=z,period=L,primes=p)
            data.append(r)
            if z:print(w,rel,n,r['dimensions'],flush=True)
    path=R/'B7-mark-order-filtration.json';path.write_text(json.dumps(dict(data=data,inputs={q.name:sha256(q.read_bytes()).hexdigest() for q in (Path(__file__),R/'B7_five_relative_windows.py')}),separators=(',',':'))+'\n')
    print(sha256(path.read_bytes()).hexdigest())
if __name__=='__main__':main()
