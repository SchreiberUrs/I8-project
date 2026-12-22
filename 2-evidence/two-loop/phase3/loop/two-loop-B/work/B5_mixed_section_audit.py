"""Cross-check ranks of all matched split-fibre and generic five-plane polynomial evaluations."""
import inspect,sys
import B5_section_dimension_audit as D
M=D.M
def main(label,N,lim):
    nu=tuple(map(int,label))
    ws=[w for w in M.wtset if M.L.valid(nu,w)]
    mx=M.Mixed(nu,5,ws)
    code=inspect.getsource(D.run).replace('v.append(np.zeros', 'v.append(np.zeros').replace('return np.concatenate(v)','return np.concatenate([*v,mx.evaluate(c).ravel()])')
    scope=dict(vars(D),mx=mx)
    exec(code,scope);scope['run'](label,N,lim)
if __name__=='__main__':main(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]))
