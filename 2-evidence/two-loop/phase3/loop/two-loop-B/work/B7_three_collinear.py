"""Three collinear hard momenta and four minimum first-axis soft modules."""
from B7_five_one_mark_check import *
from math import prod
@cache
def other(lam,k):
    # Polynomial-exterior terms of the four identical minimum soft slots.
    return mul(mul(dchar(lam),power(grav,4-k)),add(bos,fer))
def orbs(h):
    for k in range(5):
        q=4-k
        for i in range(15):
            d=h+10-q-i
            for mu,c in sym(k).items():
                vi=bbd(mu,d-10,k)
                if vi and vi[0]==i:yield k,q,i,d,vi[1],c
def main():
    rows=[];targets=[]
    for h in (1,2,3):
        for k,q,i,d,lam,c in orbs(h):
            if d<0:continue
            A=other(lam,k);v=c*sum(mult(A,(2*a,0,0,0)) for a in range(d,-1,-2))
            if v:rows.append(dict(h=h,k=k,soft_count=q,i=i,d=d,D8=lam,c=c,m=v))
        print('three hard',h,[(r['d'],r['k'],r['i'],r['m']) for r in rows if r['h']==h],flush=True)
    p=R/'B7-three-collinear.json';p.write_text(json.dumps(dict(rows=rows,inputs={q.name:sha256(q.read_bytes()).hexdigest() for q in (Path(__file__),R/'B7_five_one_mark_check.py',R/'B7_five_one_mark.py')}),separators=(',',':'))+'\n')
    print(sha256(p.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':main()
