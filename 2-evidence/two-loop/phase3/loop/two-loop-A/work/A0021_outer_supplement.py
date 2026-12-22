"""Final charge screens on the two seven-form rows and the next two high-rank spin rows."""
from time import perf_counter
import json
from A0019_primitive_price import load
from A0021_lower_flow import read_hist
from A0013_angular_transfer import controls
def main():
    st=perf_counter();rows=load('A0021-mixed-trees')['rows'];original=load('A0021-mixed-screen')
    ids={z[0] for z in original['next_unscreened'][:2]}|{i for i,(k,w,q) in enumerate(rows) if k=='2,7,0'}
    assert len(ids)==4 and ids.isdisjoint({x['stationary_index'] for x in original['rows']})
    ans=[]
    for i in sorted(ids):
        controls();k,w,y=rows[i];word=''.join(s*n for s,n in zip('HCS',map(int,k.split(','))))
        z=read_hist(word,w,True);z['hist']=k;z['stationary_index']=i;ans.append(z)
    print(json.dumps(dict(rows=ans,seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()

