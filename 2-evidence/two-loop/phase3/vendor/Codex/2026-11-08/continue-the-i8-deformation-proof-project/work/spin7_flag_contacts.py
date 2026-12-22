"""All geometric Spin7 scalar contact domains at four dimensions in weight 20."""
from collections import Counter
from math import prod,factorial
import json
import four_flag_dimension as F
ex=[{1},{8},{7,21},{8,48},{1,7,27,35},{8,48},{7,21},{8},{1}]
def h(a,b):
    if not (0<=a<=8 and 0<=b<=8):return 0
    return len(ex[a]&ex[b])
def count(n,a,b):
    mu=(12,12,a+n//4,b+n//4)
    F.part=mu
    ch=[]
    for k in F.types(6):
        sz=720//prod(d**v*factorial(v) for d,v in Counter(k).items())
        ch.append((k,sz,F.char(k)*(-1)**((6-len(k))*(n//4))))
    return ch
# Content is 4+n/4; Jacobi–Trudi trace enumerates its compositions in the four rows.
def main():
    ans=[]
    for n in (0,4,8,12,16):
        F.weights=list(F.comp(4+n//4,4))
        for a in range((n+1)//2,min(8,n)+1):
            b=n-a;mult=h(a,b)-h(a+1,b-1)
            if not mult:continue
            ch=count(n,a,b)
            assert sum(s*c for k,s,c in ch)%720==0
            dim=sum(s*c for k,s,c in ch)//720
            print('residual',n,'label',a,b,'geometric copies',mult,'contacts per copy',dim,flush=True)
            ans.append(dict(n=n,a=a,b=b,partition=F.part,geometric_multiplicity=mult,contacts_per_copy=dim,class_traces=ch))
    (F.root/'spin7-flag-contacts.json').write_text(json.dumps(ans,indent=1))
if __name__=='__main__':main()
