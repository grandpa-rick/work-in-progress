import sys, time, numpy as np
from fastcert import Ctx, Acert, P
n,N=int(sys.argv[1]),int(sys.argv[2]); a0=eval(sys.argv[3]); mu=eval(sys.argv[4]); s=sys.argv[5]; g=sys.argv[6]; Lmax=int(sys.argv[7])
t0=time.time(); C=Ctx(n,N); I,O,inM=C.IO(mu); print('IO',int(I.sum()),int(O.sum()),round(time.time()-t0),flush=True)
rng=np.random.default_rng(1)
vs=[]
for M in (I,O):
    v=np.zeros(C.nw); v[M]=rng.integers(1,P,size=M.sum()); vs.append(C.apply_vec(v,a0))
sidx=int(''.join(str(int(c)-1) for c in s),n)
e=np.zeros(C.nw); e[sidx]=1; vs.append(C.apply_vec(e,a0))
print('after a0: nonzero I,O,s:',[bool(np.any(v)) for v in vs],flush=True)
perm0=tuple(range(N)); red={perm0:()}; fr=[perm0]
for L in range(Lmax):
    nf=[]
    for x in fr:
        for i in range(N-1):
            if x[i]<x[i+1]:
                y=x[:i]+(x[i+1],x[i])+x[i+2:]
                if y not in red: red[y]=red[x]+(i+1,); nf.append(y)
    fr=nf
hits=[]
for x,rw in sorted(red.items(),key=lambda t:len(t[1])):
    ok=True; out=[]
    for k,v in enumerate(vs):
        w=v
        for i in rw:
            w=np.mod(w-np.bincount(C.mv[i-1],weights=w,minlength=C.nw),P)
        if k<2 and np.any(w): ok=False; break
        out.append(w)
    if ok and np.any(out[2]): hits.append(rw)
print('hits',len(hits),round(time.time()-t0)); 
T=lambda x: tuple(int(c) for c in x)
for rw in hits[:8]:
    print(rw, 'Acert', Acert(N,a0+[(1,('w',rw))],T(s),T(g)),flush=True)
