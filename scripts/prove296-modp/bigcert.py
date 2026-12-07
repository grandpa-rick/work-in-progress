"""Memory-lean vectorised B-check for large (n,N).  I-generators via |Asc| criterion (all-positive mu).
O-generators: words of other weights with Asc subset S(mu)."""
import sys, time, numpy as np
from split import w0word
from fastcert import Acert
P=1000003
n,N=int(sys.argv[1]),int(sys.argv[2]); fs=eval(sys.argv[3]); mu=eval(sys.argv[4])
t0=time.time(); nw=n**N; idx=np.arange(nw,dtype=np.int64)
pw=[n**(N-1-i) for i in range(N)]
dig=[((idx//pw[i])%n).astype(np.int8) for i in range(N)]   # letter-1
ascm=np.zeros(nw,dtype=np.int32); mv=[]
for i in range(N-1):
    a=dig[i].astype(np.int64); b=dig[i+1].astype(np.int64); asc=a<b
    ascm|=(asc.astype(np.int32)<<i)
    mv.append(np.where(asc, idx+(b-a)*pw[i]+(a-b)*pw[i+1], idx))
cnt=np.zeros((n,nw),dtype=np.int8)
for i in range(N):
    for c in range(n): cnt[c]+= (dig[i]==c)
inM=np.ones(nw,bool)
for c in range(n): inM&=(cnt[c]==mu[c])
del cnt,dig
S=0;acc=0
for x in [x for x in mu if x>0][:-1]: acc+=x; S|=1<<(acc-1)
pc=np.zeros(nw,dtype=np.int8)
for i in range(N-1): pc+=((ascm>>i)&1).astype(np.int8)
assert all(x>0 for x in mu)
Igen=inM&((pc<=n-2)|((pc==n-1)&(ascm!=S)))
Ogen=(~inM)&((ascm&~S)==0)
def closure(m):
    m=m.copy(); fr=m.copy()
    while fr.any():
        new=np.zeros_like(m)
        for i in range(N-1): new[mv[i][fr]]=True
        fr=new&~m; m|=new
    return m
I=closure(Igen); O=closure(Ogen); print('|M|',int(inM.sum()),'|I|',int(I.sum()),'|O|',int(O.sum()),round(time.time()-t0),flush=True)
def apply_vec(v):
    for b,J in fs:
        word=J[1] if J and J[0]=='w' else w0word(list(J))
        for i in word:
            pv=np.bincount(mv[i-1],weights=v,minlength=nw)
            v=np.mod(v-pv,P) if b else np.mod(pv,P)
    return v
rng=np.random.default_rng(0); bad=0
for M in (I,O):
    for _ in range(2):
        v=np.zeros(nw); v[M]=rng.integers(1,P,size=int(M.sum()))
        if np.any(apply_vec(v)): bad+=1
print('B bad trials',bad,round(time.time()-t0),flush=True)
if len(sys.argv)>5:
    T=lambda x: tuple(int(c) for c in x)
    for g in sys.argv[6].split(','): print('partner',g,'(|z|,orbit,#nonzero comps):',Acert(N,fs,T(sys.argv[5]),T(g)),round(time.time()-t0),flush=True)
