"""A hard-only merger polynomial for the elementary three-top soft line."""
from itertools import combinations,permutations
from math import prod
def area(p,q):return p[0]*q[1]-p[1]*q[0]
def val(rows,l):
    def ev(p):return sum(x*y for x,y in zip(p,l))
    terms=[]
    for i,j in combinations(range(4),2):
        k,n=sorted(set(range(4))-{i,j})
        order=(i,j,k,n);sg=(-1)**sum(a>b for h,a in enumerate(order) for b in order[h+1:])
        u=tuple(a+b for a,b in zip(rows[i],rows[j]))
        terms.append(sg*area(rows[i],rows[j])*area(rows[k],rows[n])**5*ev(u)*ev(rows[k])*ev(rows[n]))
    return terms
def main():
    rows=((1,0),(0,1),(2,3),(-3,-4));l=(1,2)
    t=val(rows,l)
    assert all(area(rows[i],rows[j]) for i,j in combinations(range(4),2))
    assert sum(t)
    for p in permutations(range(4)):
        sg=(-1)**sum(i>j for h,i in enumerate(p) for j in p[h+1:])
        assert sum(val([rows[i] for i in p],l))==sg*sum(t)
    print('terms',t,'sum',sum(t),flush=True)
if __name__=='__main__':main()

