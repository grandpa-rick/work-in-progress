"""Fast per-weight single-weight defect census (float64 BLAS mod p, p^2*d<2^53).
delta_mu = dim U_B|M_mu - dim U_A|M_mu,  U_B=Ann(I_mu+O_mu), U_A=Ann(V_{!=mu}).
Ann via kernel tracking with adaptive random vectors (stop after STALE no-change vectors).  Randomised, mod p."""
import sys, itertools, time, numpy as np
p=1000003.0; P=1000003
n,N=int(sys.argv[1]),int(sys.argv[2]); STALE=int(sys.argv[3]) if len(sys.argv)>3 else 2
rng=np.random.default_rng(int(sys.argv[4]) if len(sys.argv)>4 else 1)
only=eval(sys.argv[5]) if len(sys.argv)>5 else None
W=list(itertools.product(range(1,n+1),repeat=N)); idx={w:k for k,w in enumerate(W)}; nw=len(W)
mv=[np.array([idx[w[:i]+(w[i+1],w[i])+w[i+2:]] if w[i]<w[i+1] else idx[w] for w in W],dtype=np.int32) for i in range(N-1)]
perm0=tuple(range(N)); F=[np.arange(nw,dtype=np.int32)]; seen={perm0:0}; fr=[perm0]
while fr:
    nf=[]
    for x in fr:
        for i in range(N-1):
            if x[i]<x[i+1]:
                y=x[:i]+(x[i+1],x[i])+x[i+2:]
                if y not in seen: seen[y]=len(F); F.append(mv[i][F[seen[x]]]); nf.append(y)
    fr=nf
F=np.array(F); d=len(F); print('d',d,flush=True)
wt=lambda w: tuple(w.count(c) for c in range(1,n+1))
mus=sorted({wt(w) for w in W}); byw={m:[] for m in mus}
for w in W: byw[wt(w)].append(w)
asc=lambda w: frozenset(i+1 for i in range(len(w)-1) if w[i]<w[i+1])
Sv={m:asc(tuple(c for c in range(1,n+1) for _ in range(m[c-1]))) for m in mus}
def closure(ws):
    S=set(idx[w] for w in ws); st=list(S)
    while st:
        v=st.pop()
        for i in range(N-1):
            u=int(mv[i][v])
            if u not in S: S.add(u); st.append(u)
    return frozenset(S)
def E_of(T):
    T=np.array(sorted(T)); loc=-np.ones(nw,dtype=np.int64); loc[T]=np.arange(len(T)); m=len(T)
    sub=loc[F[:,T]]; base=(np.arange(d)[:,None]*m)
    pv=rng.integers(0,P,size=m).astype(np.float64)
    M=np.bincount((base+sub).ravel(),weights=np.broadcast_to(pv,(d,m)).ravel(),minlength=d*m).reshape(d,m)
    return np.mod(M,p)
def mm(A,B): return np.mod(A@B,p)
def leftker(M):
    """basis (rows) of {y : y M = 0 mod p}, M k x m."""
    A=np.mod(M.T.copy(),p); m,k=A.shape; piv=[]; r=0
    for c in range(k):
        if r==m: break
        nz=np.nonzero(A[r:,c])[0]
        if len(nz)==0: continue
        j=r+nz[0]
        if j!=r: A[[r,j]]=A[[j,r]]
        inv=float(pow(int(A[r,c]),P-2,P)); A[r]=np.mod(A[r]*inv,p)
        col=A[:,c].copy(); col[r]=0
        nzr=np.nonzero(col)[0]
        if len(nzr): A[nzr]=np.mod(A[nzr]-np.outer(col[nzr],A[r]),p)
        piv.append(c); r+=1
    free=[c for c in range(k) if c not in set(piv)]
    Y=np.zeros((len(free),k))
    for t,f in enumerate(free):
        Y[t,f]=1.0
        for i,c in enumerate(piv): Y[t,c]=np.mod(-A[i,f],p)
    return Y
def add(K,T):
    """K: kernel rows (k x d) or None for identity. intersect with Ann(span T)."""
    stale=0
    while stale<STALE:
        if K is not None and K.shape[0]==0: return K
        E=E_of(T)
        KE=E if K is None else mm(K,E)
        Y=leftker(KE); k0=d if K is None else K.shape[0]
        if Y.shape[0]==k0: stale+=1; continue
        stale=0; K=Y if K is None else mm(Y,K)
    return K
def ann(pieces,K=None):
    for T in sorted(pieces,key=len,reverse=True): K=add(K,T)
    return np.eye(d) if K is None else K
dim=lambda K: d if K is None else K.shape[0]
t0=time.time()
Wset={m:closure(byw[m]) for m in mus}
# leave-one-out via segment tree
loo={}
def seg(lo,hi,K):
    if hi-lo==1: loo[mus[lo]]=dim(K); return
    mid=(lo+hi)//2
    KL=K
    for j in range(mid,hi): KL=add(KL,Wset[mus[j]])
    seg(lo,mid,KL)
    KR=K
    for j in range(lo,mid): KR=add(KR,Wset[mus[j]])
    seg(mid,hi,KR)
seg(0,len(mus),None)
KV=ann([Wset[m] for m in mus]); dAV=dim(KV); print('dim A =',d-dAV,'loo done',round(time.time()-t0),flush=True)
rev=lambda m: tuple(reversed(m))
tot=0; res={}
for mu in mus:
    if only and mu not in only: continue
    if rev(mu) in res: res[mu]=res[rev(mu)]; print(mu,'mirror',res[mu]); continue
    I=closure([w for w in byw[mu] if any(asc(w)<=Sv[nu] for nu in mus if nu!=mu)])
    if len(I)==len(Wset[mu]): res[mu]=(0,0,0); continue   # U_B kills M_mu => delta=0
    O=[closure([w for w in byw[nu] if asc(w)<=Sv[mu]]) for nu in mus if nu!=mu]
    O=[o for o in O if o]
    KIO=ann(([I] if I else [])+O)
    KMO=add(KIO,Wset[mu]) if dim(KIO)>0 else KIO
    dB=dim(KIO)-dim(KMO); dA=loo[mu]-dAV
    res[mu]=(dB,dA,dB-dA)
    print(mu,'|M|',len(Wset[mu]),'|I|',len(I),'dB',dB,'dA',dA,'delta',dB-dA,round(time.time()-t0),flush=True)
print('sum delta',sum(v[2] for v in res.values()))
