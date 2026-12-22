"""Independent full-minor versus split-minor controls at mixed weights."""
import inspect
import numpy as np
import B5_fourspan_mixed_jet as J
M=J.M
def main():
    scope=dict(vars(J))
    src=inspect.getsource(J.Joint).replace('self.fs=fforms(nu)','self.fs=M.forms(nu,(0,0,0))').replace('range(72312,72312+N)','range(89801,89801+N)').replace('sum(dx)+sum(de)!=1','sum(dx)+sum(de)!=0')
    exec(src,scope);cls=scope['Joint']
    import json
    for nu,spec in [((2,2,0),'pmp'),((3,1,0),'ppp'),((4,0,0),'ppp')]:
        tests=cls(nu,2);split=M.Mixed(nu,2,[(0,0,0)])
        rec=json.loads((M.F.root/('B5-4D-'+''.join(map(str,nu))+'-'+spec+'.json')).read_bytes())
        n=0
        for v in rec['columns'][::4]:
            c=v['tensor'];a=tests.eval(c);b=split.evaluate(c)
            assert np.array_equal(a,b),(nu,a,b)
            n+=int(np.any(a))
        print(nu,'matched mixed tensors',n,flush=True)
if __name__=='__main__':main()
