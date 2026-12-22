"""Independent GL3 highest multiplicities of the image of the angular rotation."""
from itertools import permutations
import B5_fourspan_cluster as C
P=C.P
def main():
    group=C.M.order;rr={}
    for w in C.weights(group):
        if w<tuple(-i for i in w[::-1]):
            # compact dual symmetry will fill the opposite weight after the matrix run
            continue
        bs,b=C.blocks(w,tuple(group))
        vs=C.np.column_stack(b);r=len(C.rr(vs,P)[1]);rr[w]=rr[tuple(-i for i in w[::-1])]=r
    ans=0
    for w in sorted(rr):
        def lookup(k):return rr.get(tuple(sorted(k,reverse=True)),0)
        s=sum((-1)**sum(p[i]>p[j] for i in range(3) for j in range(i+1,3))*lookup(tuple(w[i]+p[i]-i for i in range(3))) for p in permutations(range(3)))
        assert s>=0,(w,s)
        if not s:continue
        u=tuple(4+x for x in w);a=(sum(u)-4)//4;sh=(12,12,*(a+x for x in u))
        dim=C.F.balanced(7,a+4,sh,a%2)
        print(w,s,dim,s*dim,flush=True);ans+=s*dim
    print('gross physical codomain',ans,flush=True)
if __name__=='__main__':main()
