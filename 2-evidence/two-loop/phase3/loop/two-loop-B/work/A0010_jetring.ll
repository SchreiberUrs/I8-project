; Exact modular Taylor convolution. The Python wrapper supplies zeroed,
; independent destination storage and reduces after the bounded integer sum.
target triple = "x86_64-pc-windows-msvc"
define dllexport void @jet_accumulate(i32 %n, i32 %width, ptr nocapture readonly %ptrs, ptr nocapture readonly %aa, ptr nocapture readonly %bb, ptr nocapture readonly %x, ptr nocapture readonly %y, ptr noalias nocapture %z) nounwind {
entry:
  %N = zext i32 %n to i64
  %W = zext i32 %width to i64
  br label %kloop
kloop:
  %k = phi i64 [0,%entry],[%kn,%kdone]
  %kn = add nuw i64 %k,1
  %ko = mul i64 %k,%W
  %ps = getelementptr i32, ptr %ptrs,i64 %k
  %pe = getelementptr i32, ptr %ptrs,i64 %kn
  %q0i = load i32, ptr %ps,align 4
  %q1i = load i32, ptr %pe,align 4
  %q0 = zext i32 %q0i to i64
  %q1 = zext i32 %q1i to i64
  br label %block
block:
  %start = phi i64 [0,%kloop],[%next,%qdone]
  %next = add nuw i64 %start,128
  %tail = icmp ult i64 %next,%W
  %stop = select i1 %tail,i64 %next,i64 %W
  br label %qloop
qloop:
  %q = phi i64 [%q0,%block],[%qn,%pdone]
  %a = getelementptr i32, ptr %aa,i64 %q
  %b = getelementptr i32, ptr %bb,i64 %q
  %ai = load i32,ptr %a,align 4
  %bi = load i32,ptr %b,align 4
  %ai64 = zext i32 %ai to i64
  %bi64 = zext i32 %bi to i64
  %ao = mul i64 %ai64,%W
  %bo = mul i64 %bi64,%W
  %xs = getelementptr i64,ptr %x,i64 %ao
  %ys = getelementptr i64,ptr %y,i64 %bo
  %zs = getelementptr i64,ptr %z,i64 %ko
  br label %ploop
ploop:
  %p = phi i64 [%start,%qloop],[%pn,%ploop]
  %xp = getelementptr i64,ptr %xs,i64 %p
  %yp = getelementptr i64,ptr %ys,i64 %p
  %zp = getelementptr i64,ptr %zs,i64 %p
  %xx = load i64,ptr %xp,align 8
  %yy = load i64,ptr %yp,align 8
  %zz = load i64,ptr %zp,align 8
  %prod = mul i64 %xx,%yy
  %sum = add i64 %prod,%zz
  store i64 %sum,ptr %zp,align 8
  %pn = add nuw i64 %p,1
  %pd = icmp eq i64 %pn,%stop
  br i1 %pd,label %pdone,label %ploop
pdone:
  %qn = add nuw i64 %q,1
  %qd = icmp eq i64 %qn,%q1
  br i1 %qd,label %qdone,label %qloop
qdone:
  br i1 %tail,label %block,label %kdone
kdone:
  %kd = icmp eq i64 %kn,%N
  br i1 %kd,label %done,label %kloop
done:
  ret void
}

