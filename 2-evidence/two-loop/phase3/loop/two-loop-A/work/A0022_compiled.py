"""Full combined external-current word inventories at every normal-charge row on three charts."""
from time import perf_counter
import json
from A0022_flow import batch
from A0019_primitive_price import load
from A0013_angular_transfer import controls
def main():
    st=perf_counter();controls();raw=load('A0022-all-normal-outer')['rows'];cases=[(k,[w],'dressed',True,0) for k,w,v in raw]
    rows=batch(cases)
    for (k,w,a),b in zip(raw,rows):assert all(x<=y for x,y in zip(a,b))
    print(json.dumps(dict(rows=[[k,w,b] for (k,w,_),b in zip(raw,rows)],distinct_rows=len(rows),seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()

