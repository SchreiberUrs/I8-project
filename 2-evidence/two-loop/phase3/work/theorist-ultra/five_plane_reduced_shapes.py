"""Symplectic Bott terms on the five-plane spinor incidence, at homogeneous momentum degrees up to twenty."""
from four_pencil_allocation import *
from itertools import combinations_with_replacement
from collections import Counter
from functools import cache
def partitions(n,width):return [tuple(reversed(a)) for a in combinations_with_replacement(range(width+1),n)]
@cache
def terms(n,deg):
    s=n-4;out=[]
    for beta in partitions(s,4):
        if sum(beta)%2:continue
        k=4+max(beta,default=0);power=deg-2*k
        for j in range(min(n-1,power)+1):
            d=power-j
            for a in range(d//2+1):
                lam=(d-a-4+k,)*2+(a-4+k,)*2+beta
                rho=tuple(range(n,0,-1));x=[t+v for t,v in zip(lam,rho)];absx=sorted(map(abs,x),reverse=True)
                if not absx[-1] or len(set(absx))<n:continue
                leng=sum(t<0 for t in x)+sum(i<k and (u<v)+(u+v<0) for i,u in enumerate(x) for k,v in enumerate(x))
                if leng>j+1:continue
                hw=tuple(u-v for u,v in zip(absx,rho));assert min(hw)>=0
                out.append((beta,j,a,leng,hw))
    return out
def allsub(hw):
    def loop(i,sz,pre):
        if i==len(hw):yield pre;return
        for t in range(min(sz,hw[i])+1):yield from loop(i+1,t,pre+(t,))
    return loop(0,hw[0],())
def run(save):
    out=[]
    for n in range(4,10):
        v=terms(n,20);highest=set(q[-1] for q in v)
        dom=[a for a in highest if not any(a!=b and all(x<=y for x,y in zip(a,b)) for b in highest)]
        subs=set().union(*(allsub(a) for a in dom));out.append(dict(n=n,terms=v,dominant_shapes=dom,subshapes=len(subs)))
        print(n,len(v),len(highest),len(dom),len(subs),max(map(sum,highest)),flush=True)
    z=dict(input_sha256={Path(__file__).name:sha256(Path(__file__).read_bytes()).hexdigest()},rows=out)
    if save:(ROOT/'five-plane-reduced-shapes.json').write_text(json.dumps(z,separators=(',',':'))+'\n',encoding='ascii')
if __name__=='__main__':run('--save' in sys.argv)
