"""Use the existing 15-flag candidate list on a larger independently evaluated set."""
import inspect,sys
import B5_fourspan_cluster_five as C
def run(n,lim):
    src=inspect.getsource(C.main).replace("'B5-4D-cluster-'+str(N)+'.json'","'B5-4D-cluster-15.json'")
    scope=dict(vars(C))
    exec(src,scope)
    return scope['main'](n,lim)
if __name__=='__main__':print(run(*map(int,sys.argv[1:])))
