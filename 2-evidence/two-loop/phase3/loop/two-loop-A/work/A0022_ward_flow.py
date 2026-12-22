"""Independent one-Cartan replay of the complete A21 graph inventory with differentiated tangent forms."""
from inspect import getsource
from time import perf_counter
import json,sys
import A0021_lower_flow as old
from A0019_primitive_price import load
from A0013_angular_transfer import controls
source=getsource(old.read_hist)
first=source.index("            # The two-derivative")
last=source.index("            if abs(charge)",first)
source=source[:first]+"""            # A hard or dressed tangent form costs a derivative carrying no conserved boost.
            if fam=='P':
                d=2-(s.count('S')+z[2])//2
            else:
                d=2-(s.count('w')+s.count('S')+z[2])//2
            d-=min(z[1],2)
            assert d>=0,(s,z,d)
"""+source[last:]
ctx=old.__dict__.copy();exec(compile(source,__file__,'exec'),ctx)
def main():
    st=perf_counter();src=load('A0021-mixed-trees')['rows']
    ids=list(map(int,sys.argv[1:]))
    if not ids:ids=[a['stationary_index'] for a in load('A0021-mixed-screen')['rows'][:3]]
    ans=[]
    for i in ids:
        controls();k,w,ops=src[i];word=''.join(s*n for s,n in zip('HCS',map(int,k.split(','))))
        z=ctx['read_hist'](word,w,True);z.update(hist=k,stationary_index=i);ans.append(z)
    print(json.dumps(dict(rows=ans,seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()

