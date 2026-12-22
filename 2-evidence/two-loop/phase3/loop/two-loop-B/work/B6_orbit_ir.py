"""Build exact orbit contraction loops against the installed FLINT C ABI."""
from pathlib import Path
from itertools import combinations,combinations_with_replacement
import subprocess,sys
from B6_exact_six import oddform
W=Path(__file__).parent
LLVM=Path(r'C:\Program Files\Wolfram Research\Wolfram\14.3\SystemFiles\Components\LLVMLink\LLVMResources\Windows-x86-64\bin')

class Function:
    def __init__(self,name,args):
        self.name=name
        self.seq=0
        self.code=['define dllexport void @'+name+'('+', '.join(t+' %'+n for t,n in args)+') {']
        self.label('entry')
    def new(self):
        self.seq+=1
        return 'v'+str(self.seq)
    def emit(self,s):
        self.code.append('  '+s)
    def label(self,n):
        self.here=n
        self.code.append(n+':')
    def val(self,s):
        n='%'+self.new()
        self.emit(n+' = '+s)
        return n
    def gep(self,ptr,offset):
        return self.val('getelementptr i64, ptr '+ptr+', i64 '+str(offset))
    def load(self,p):
        return self.val('load i64, ptr '+p+', align 8')
    def bin(self,op,a,b):
        return self.val(op+' i64 '+str(a)+', '+str(b))
    def loop(self,n,body):
        before=self.here
        head,go,end=(self.new() for i in range(3))
        idx='%'+self.new()
        self.emit('br label %'+head)
        self.label(head)
        k=len(self.code);self.emit('')
        on=self.val('icmp ult i64 '+idx+', '+n)
        self.emit('br i1 '+on+', label %'+go+', label %'+end)
        self.label(go)
        body(idx)
        nxt=self.bin('add',idx,1)
        self.emit('br label %'+head)
        self.code[k]='  '+idx+' = phi i64 [ 0, %'+before+' ], [ '+nxt+', %'+self.here+' ]'
        self.label(end)
    def when(self,on,body):
        go,end=self.new(),self.new()
        self.emit('br i1 '+on+', label %'+go+', label %'+end)
        self.label(go);body();self.emit('br label %'+end);self.label(end)
    def nz(self,p):
        return self.val('icmp ne i64 '+self.load(p)+', 0')
    def op(self,fn,*args):
        self.emit('call void '+fn+'('+', '.join('ptr '+a for a in args)+')')
    def indexed(self,base,indices,i,width):
        row=self.load(self.gep(indices,i))
        return self.gep(base,self.bin('mul',row,width)) if width!=1 else self.gep(base,row)
    def finish(self):
        self.emit('ret void');self.code.append('}')
        return '\n'.join(self.code)

args=lambda a,b:[('i64',x) for x in a.split()]+[('ptr',x) for x in b.split()]
def packing(unpack):
    f=Function('read_words' if unpack else 'write_words',args('n limbs','raw z abi'))
    def item(i):
        bits=f.gep('%raw',f.bin('mul',i,'%limbs'));z=f.gep('%z',i)
        if unpack:f.emit('call void %abi(ptr '+bits+', i64 %limbs, ptr '+z+')')
        else:f.emit('call void %abi(ptr '+z+', ptr '+bits+', i64 %limbs)')
    f.loop('%n',item)
    return f.finish()

def atom(b):
    dim=10 if b==1 else 21
    f=Function('atom'+str(b),args('n','xx yy zz ix iy iz add sub'))
    if b==2:
        terms=[(a,c,d,1) for d,(u,v) in enumerate(combinations_with_replacement(range(6),2)) for a,c in ([(u,v)] if u==v else [(u,v),(v,u)])]
    else:
        (a,c),form=oddform()
        terms=[]
        for h,line in enumerate(form):
            for d,q in enumerate(line):
                if q:
                    assert abs(q)==2
                    terms.extend([(int(a[h]),int(c[h]),d,int(q)//2),(int(c[h]),int(a[h]),d,-int(q)//2)])
    def item(i):
        x=f.indexed('%xx','%ix',i,6);y=f.indexed('%yy','%iy',i,6);z=f.indexed('%zz','%iz',i,dim)
        xp=[f.gep(x,a) for a in range(6)];yp=[f.gep(y,a) for a in range(6)]
        zp=[f.gep(z,a) for a in range(dim)]
        xnz=[f.nz(p) for p in xp];ynz=[f.nz(p) for p in yp]
        for a,c,d,sign in terms:
            test=f.val('and i1 '+xnz[a]+', '+ynz[c])
            f.when(test,lambda:f.op('%add' if sign>0 else '%sub',zp[d],xp[a],yp[c]))
    f.loop('%n',item);return f.finish()

def matadd():
    f=Function('matadd',args('n dim','xx ff zz ix iz add'))
    def item(i):
        x=f.indexed('%xx','%ix',i,'%dim');z=f.indexed('%zz','%iz',i,'%dim')
        def row(k):
            p=f.gep(x,k);fr=f.gep('%ff',f.bin('mul',k,'%dim'))
            def nonzero():
                def col(h):
                    v=f.gep(fr,h)
                    f.when(f.nz(v),lambda:f.op('%add',f.gep(z,h),p,v))
                f.loop('%dim',col)
            f.when(f.nz(p),nonzero)
        f.loop('%dim',row)
    f.loop('%n',item);return f.finish()

def edges():
    f=Function('edgeadd',args('n dim','xx yy mm zz ix iy im iz tmp add zero'))
    def item(i):
        x=f.indexed('%xx','%ix',i,'%dim');y=f.indexed('%yy','%iy',i,'%dim')
        m=f.indexed('%mm','%im',i,1);z=f.indexed('%zz','%iz',i,1)
        f.op('%zero','%tmp')
        def dot(k):
            a=f.gep(x,k);b=f.gep(y,k)
            cond=f.val('and i1 '+f.nz(a)+', '+f.nz(b))
            f.when(cond,lambda:f.op('%add','%tmp',a,b))
        f.loop('%dim',dot)
        f.when(f.nz('%tmp'),lambda:f.op('%add',z,'%tmp',m))
    f.loop('%n',item);return f.finish()

def build():
    ir='target triple = "x86_64-pc-windows-msvc"\n'+ '\n\n'.join([packing(False),packing(True),atom(1),atom(2),matadd(),edges()])+'\n'
    (W/'B6_orbit_native.ll').write_text(ir)
    subprocess.run([LLVM/'llc.exe','-O=3','-filetype=obj','B6_orbit_native.ll','-o','B6_orbit_native.obj'],cwd=W,check=True)
    subprocess.run([LLVM/'lld.exe','-flavor','link','/dll','/noentry','/nodefaultlib','/out:B6_orbit_native.dll','B6_orbit_native.obj'],cwd=W,check=True)

if __name__=='__main__':build()

