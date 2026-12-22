"""Cache the unselected graph evaluations on the intrinsic and physical functionals of each frame."""
from B9_ten_tests import *
def run(seed,lab):
    tag=f'B9-basis10-7600-{seed}'+(f'-L{lab}' if lab else '')
    p=W/f'B9-ten-alltests-{seed}-{lab}.npz'
    if p.is_file():return
    V=readraw(tag);h,c=spec(seed,lab);cuts,rows=tests(h,c,obs_cases(seed,lab));A=applyrows(V,rows)
    np.savez_compressed(p,tests=A,ends=list(cuts.values()))
    print(seed,lab,A.shape,cuts,flush=True)
def extract(seed,lab):
    base=json.loads((W/'B9-ten-complete-basis.json').read_bytes());q=np.load(W/f'B9-ten-alltests-{seed}-{lab}.npz')
    p=W/f'B9-ten-tests-{seed}-{lab}.npz';np.savez_compressed(p,tests=q['tests'][base['rows']],ends=q['ends'])
    print(p.name,sha256(p.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':
    for x in sys.argv[2:]:
        s,l=map(int,x.split(','))
        (run if sys.argv[1]=='cache' else extract)(s,l)

