"""Seven residual legs, every local parity character, and the number of Clifford flavours needed."""
from ward_simplex_masks import *
from ward_simplex_representations import calc
def main(f,p,save):
    out=[];bad=[];st=monotonic()
    for k in range(4):
        for a in range(f+1):
            for b in range(a+1):
                v=calc(a,b,p,flavours=f) if k==0 else calc_mask(a,b,k,p,flavours=f)
                v['mask_size']=k;out.append(v)
                if min(v['total_ranks'])!=v['dimension']:bad.append((k,a,b,v['total_ranks'],v['dimension']))
        print('flavours',f,'mask',k,'failures',len(bad),'seconds',round(monotonic()-st,1),flush=True)
    z=dict(flavours=f,prime=p,all_ranks=out,deficits=bad)
    if save:(ROOT/f'ward-simplex-{f}-flavours-{p}.json').write_text(json.dumps(z,indent=2)+'\n',encoding='ascii')
    print('deficits',bad[:24],flush=True)
if __name__=='__main__':main(int(sys.argv[1]),int(sys.argv[2]),'--save' in sys.argv)

