"""Run two-prime physical Ward rank checks at the stages actually purchased in the forecast."""
from contextlib import redirect_stdout
from functools import cache
from hashlib import sha256
from io import StringIO
from time import process_time
import argparse,json
import joint_signed_ward as j
from joint_signed_ward import COST,read,check_stop,BothMenus,np,Ranks,Single

def main():
    ap=argparse.ArgumentParser();ap.add_argument('r',type=int);ap.add_argument('weights',type=int,nargs='+')
    ap.add_argument('--extra',nargs='*',type=float,default=[]);ap.add_argument('--floor',type=float,default=0.86)
    z=ap.parse_args();tic=process_time();m=BothMenus()
    j.make=cache(j.make);v=read(COST/'seeded-ward-profiles.json')['effective_prices']
    cert=read(COST/'all-menus-seeded-ward-profiles.json')['rows']
    R=Ranks(65521,1397);S=Ranks(65519,14491);one=Single(m)
    fees={}
    for w in z.weights:
        raw=sorted({p[z.r-3] for p,qq in zip(v,m.q) if -sum(qq)==2*w})
        row=next(a for a in cert if a['w']==w and a['r']==z.r)
        by=sorted(set(vv[0] for vv in row['by_shape'].values()))
        points=sorted(set([row['mixed'],by[-2] if len(by)>1 else by[-1]]+z.extra))
        levels=set()
        from bisect import bisect_right
        for x in points:
            for frac in (z.floor,.90,.93,.95,.97,.98,.99,.995,1):
                if frac<z.floor:continue
                i=bisect_right(raw,x*frac+1e-5)-1
                if i>=0:levels.add(raw[i])
            hi=bisect_right(raw,x+1e-5)
            levels.update(raw[max(0,hi-4):hi])
        fees[w]=sorted(levels)
    for w in z.weights:
        name=f'joint-ward-sweep-w{w}-r{z.r}.json'
        old=read(COST/name) if (COST/name).exists() else {'trials':[]}
        rows={t['fee']:t for t in old['trials']}
        for v0 in fees[w]:
            check_stop()
            if v0 not in rows:
                with redirect_stdout(StringIO()):
                    s=j.body(m,w,z.r,v0,R,S,one,3500,False)
                rows[v0]=dict(fee=v0,added=s['added'],baseline=s['baseline'],tests=s['tests'],passes=s['passes'],
                              rounds=s['rounds'],examples=s['examples'][:5],cpu_s=s['cpu_s'])
                out=dict(rank=z.r,w=w,primes=[65521,65519],seeds=[1397,14491],trials=list(rows.values()),
                         cpu_this_invocation=process_time()-tic,script_sha256=sha256((COST/'joint_signed_ward.py').read_bytes()).hexdigest())
                check_stop();(COST/name).write_text(json.dumps(out,separators=(',',':'))+'\n',encoding='ascii')
        print('w',w,'r',z.r,'cutoffs',len(rows),'memberships',sum(len(t['added']) for t in rows.values()),
              'distinct gained',len(set(i for t in rows.values() for i in t['added'])),'CPU',round(process_time()-tic,2),flush=True)
if __name__=='__main__':main()
