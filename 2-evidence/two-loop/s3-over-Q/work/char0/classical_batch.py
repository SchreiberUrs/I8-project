"""Resume a bounded group of exact evaluations. Each completed group has its own receipt."""
import sys,time,json
from classical_cochains import guard,RUN,save
from classical_rows import setup,batch
def main(lo,hi):
    guard()
    assert 0<=lo<hi<=262 and hi-lo<=64
    pilot=json.loads((RUN/'pilot.json').read_text())
    done={r['row'] for r in pilot['rows']}
    ids=[i for i in range(lo,hi) if i not in done]
    suf=RUN/f'rows-{lo:03d}-{hi:03d}.json'
    if suf.exists():
        prior=json.loads(suf.read_text())
        assert [r['row'] for r in prior['rows']]==ids
        print('previously saved',suf.name,flush=True);return
    start=time.process_time()
    result=batch(setup(),ids)
    result['including_setup_cpu_seconds']=time.process_time()-start
    save(suf,result)
if __name__=='__main__':main(*map(int,sys.argv[1:]))
