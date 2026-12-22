"""Include self-dual exterior-degree twelve in the even-order output of the first-jet rotation."""
import inspect,sys
import B5_fourspan_mixed_jet as J
import B5_fourspan_jet_dimensions as H
M=J.M;L=J.L
def install():
    old=L.coeff_matrix
    env=dict(vars(L))
    exec(inspect.getsource(old).replace('m.bit_count()<12','m.bit_count()<=12'),env)
    L.coeff_matrix=env['coeff_matrix']
def run(spec,n,lim,flags):
    install()
    nu=tuple(map(int,spec));cols=J.Joint(nu,flags)
    if not cols.fs:return
    ev=M.Mixed.evaluate
    def both(self,c):return J.np.column_stack((ev(self,c),cols.eval(c)))
    M.Mixed.evaluate=both
    try:return M.run(nu,n,lim,prefix='B5-4D-jetmid'+str(flags)+'-')
    finally:M.Mixed.evaluate=ev
if __name__=='__main__':
    if sys.argv[1]=='dims':install();H.main(1)
    else:
        for arg in sys.argv[1:]:
            spec,n,k,j=arg.split(':');print(run(spec,int(n),int(k),int(j)),flush=True)
