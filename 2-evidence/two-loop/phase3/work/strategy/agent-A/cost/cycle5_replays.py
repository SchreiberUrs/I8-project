"""Run the four dependent historical allocation checks one at a time on one core."""
import subprocess,sys
from price_root_profiles import COST,check_stop
from bench_b21_join import single_core
def main():
    single_core();profile=sys.argv[1];assert profile in ('frozen','sector','census')
    flags=('--ward --'+profile+' --nine --upper --catalog --pair --redesign --partial --jets --angular --single --symplectic --horizontal --simplex').split()
    queue=[['all_ward_menus.py','--profile',profile+'-ward-profiles'],['simplex_label_prices.py','--profile',profile+'-ward-profiles'],
           ['cycle5_allocation.py','88']+flags,['cycle5_allocation.py','92']+flags]
    for args in queue:
        check_stop();subprocess.run([sys.executable,'-B','-X','utf8',str(COST/args[0]),*args[1:]],cwd=COST,check=True,timeout=250)
if __name__=='__main__':main()
