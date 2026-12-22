"""The physical component involution on the one eight-field cubic chiral label."""
import inspect
import eight_cubic_fast as core
from eight_cubic_fast import *
def act(m,native):
    out=0;sg=1
    for label in range(4):
        v=(m>>(label*8))&255
        dest=[(i^2 if native else i^4) for i in range(8) if v>>i&1]
        if not native:sg*=(-1)**((v>>4).bit_count())
        sg*=(-1)**sum(y>x for j,x in enumerate(dest) for y in dest[:j])
        out|=sum(1<<i for i in dest)<<(8*label)
    return out,sg
def run(save,tag,l,P,stride,phase):
    # Insert the extra row in the same angular highest-weight map before compressing in label weights.
    src=inspect.getsource(original.calc);needle='            for key,c in angular(m,ops):A[key][i]+=c'
    insertion=needle+"\n            flip,sg=act(m,tag=='native');A[('sign',m)][i]+=1;A[('sign',flip)][i]-=phase*sg"
    src=src.replace(needle,insertion);assert insertion in src
    class FunctionSource:
        def getsource(self,f):return src
    real=inspect.getsource
    import unittest.mock as mock
    # The original wrapper builds its coordinate calculation from inspect.getsource(original.calc).
    with mock.patch.object(inspect,'getsource',lambda f:src if f is original.calc else real(f)),mock.patch.dict(core.__dict__,{'act':act,'phase':phase}):
        # Intercept only the final JSON sink; preserve the wrapper's other reads and the prime controls.
        z=[];oldout=core.np
        # Using its plain source here avoids any mutation of the previous receipt.
        fn=real(core.go).replace("if save:(ROOT/f'eight-fast-{tag}-{l}-{P}-{stride}.json').write_text(json.dumps(data,separators=(',',':'))+'\\n',encoding='ascii')","return data")
        assert 'return data' in fn
        env=dict(core.__dict__);env.update(act=act,phase=phase);exec(fn,env);data=env['go'](False,tag,l,P,stride)
    data['input_sha256'][Path(__file__).name]=sha256(Path(__file__).read_bytes()).hexdigest();data['orientation']=phase
    if save:(ROOT/f'eight-reflected-{tag}-{l}-{P}-{stride}-{phase}.json').write_text(json.dumps(data,separators=(',',':'))+'\n',encoding='ascii')
    return data
if __name__=='__main__':run('--save' in sys.argv,sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]),int(sys.argv[5]))
