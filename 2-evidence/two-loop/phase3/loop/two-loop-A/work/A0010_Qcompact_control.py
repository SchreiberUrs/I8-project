from A0010_Qcompact import *
def run():
    init();f=json.loads((W/'A0010-3210-rational-contacts-4.json').read_bytes())
    ref=json.loads((W/'A0010-3210-all-lower-flag0.json').read_bytes());out=[]
    for fi,j,t,i in [(4,3,0,2),(0,6,1,4)]:
        d=shortlist(j,t,fi);a,sizes,cap=one(j,i,t,fi,d)
        test=f['values'][f'{j}-{t}-{i}']['values'] if fi==4 else f['control']
        assert list(map(Q,a))==[sum(map(Q,col)) for col in zip(*test)],(fi,j,t,i,a,test)
        out.append(dict(flag=fi,key=[j,t,i],exact=a,seconds=sizes,source_shape=cap));print('verified',fi,j,t,i,sizes,cap,flush=True)
        target=W/'A0010-Qcompact-control.json';temp=target.with_suffix('.partial')
        temp.write_text(json.dumps(out,indent=2));robust(temp,target)
    return out
if __name__=='__main__':run()

