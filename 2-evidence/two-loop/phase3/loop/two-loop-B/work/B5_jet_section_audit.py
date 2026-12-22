"""Verify each derivative evaluation defines a linear function of the same finite set of sections."""
import inspect,sys
import B5_section_dimension_audit as D
import B5_fourspan_mixed_jet as J
M=D.M
def run(label,N,lim):
    nu=tuple(map(int,label));ws=[w for w in M.wtset if M.L.valid(nu,w)]
    mx=M.Mixed(nu,5,ws);jx=J.Joint(nu,5)
    code=inspect.getsource(D.run).replace('return np.concatenate(v)','return np.concatenate([*v,mx.evaluate(c).ravel(),jx.eval(c).ravel()])')
    scope=dict(vars(D),mx=mx,jx=jx)
    exec(code,scope);scope['run'](label,N,lim)
if __name__=='__main__':run(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]))
