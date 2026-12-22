"""Same numerator/merged Gaussian/Dirichlet benchmark with four-dimensional tangent routings."""
from contextlib import redirect_stdout
from io import StringIO
from time import perf_counter
import json,sys
import A0021_pooled_period as pool
from A0012_lower_periods import main as older
from A0019_primitive_price import load as archived
from A0013_angular_transfer import controls
def main():
    st=perf_counter();res=[];inputs={};rank=int(sys.argv[1]) if len(sys.argv)>1 else 4;assert rank in (4,5)
    for n in (6,8,10):
        controls()
        if n<10 or rank==5:
            capture=StringIO()
            with redirect_stdout(capture):older(n,rank)
            original=json.loads(capture.getvalue())
            def routed(tag):
                if n==10:return original['families']['physical' if 'cs' in tag else 'FP']['period']
                if tag=='A0012-lower-periods-'+str(n):return original
                return archived(tag)
        else:
            original={'physical':archived('A0012-multiray-cs-4'),'FP':archived('A0012-multiray-fp-4')}
            def routed(tag):return original['physical' if 'cs' in tag else 'FP']
        pool.load=routed
        if n==10:
            import inspect
            ctx=pool.__dict__.copy()
            from A0012_multiray_period import inputs as fixed
            if rank==4:pool.cs.inputs=fixed;pool.fp.inputs=fixed
            exec(compile(inspect.getsource(pool.build).replace('k=6;p=',f'k={rank};p='),__file__,'exec'),ctx)
            pool.build=ctx['build']
        row=pool.once(n)
        inputs[n]={'physical':(original['physical'] if n==10 and rank==4 else original['families']['physical']['period'])['strict'],
            'FP':(original['FP'] if n==10 and rank==4 else original['families']['FP']['period'])['strict']}
        res.append(row)
    print(json.dumps(dict(rows=res,independent_strict_inputs=inputs,seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()

