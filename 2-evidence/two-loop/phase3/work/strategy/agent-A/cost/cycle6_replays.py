"""Replay the original Ward, chart and allocation stages with the new exterior-support tariff."""
import subprocess,sys
from price_root_profiles import COST,check_stop
from bench_b21_join import single_core
def main():
    single_core();label=sys.argv[1];assert label in ('formpilot','fullform','midform','midhub','allhub','laterhub','finalhub','closinghub')
    flags=('--ward --'+label+' --nine --upper --catalog --pair --redesign --partial --jets --angular --single --symplectic --horizontal --simplex').split()
    queue=[['uniform_ward_prices.py','--source',label,'--target',label,'--base','frozen'],
           ['all_ward_menus.py','--profile',label+'-ward-profiles'],['simplex_label_prices.py','--profile',label+'-ward-profiles'],
           ['cycle6_allocation.py','88']+flags,['cycle6_allocation.py','92']+flags]
    for args in queue:
        check_stop();subprocess.run([sys.executable,'-B','-X','utf8',str(COST/args[0]),*args[1:]],cwd=COST,check=True,timeout=250)
if __name__=='__main__':main()
