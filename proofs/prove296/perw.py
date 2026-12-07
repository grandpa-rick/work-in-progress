"""Per-weight single-weight defect census.
delta_mu = dim{a|M_mu : a in H, a kills I_mu+O_mu} - dim{a|M_mu : a in Ann(V_{!=mu})}.
delta_mu>0  =>  some a.1_mu in B\\A (criterion of PROVE295).  Ann computed by kernel tracking with r random
vectors per submodule piece, mod p.  Randomised: rank can only be underestimated per piece -> Ann overestimated."""
import sys, itertools, time, numpy as np
from flint import nmod_mat
p=2147483647
n,N=int(sys.argv[1]),int(sys.argv[2]); STALE=int(sys.argv[3]) if len(sys.argv)>3 else 2
rng=np.random.default_rng(int(sys.argv[4]) if len(sys.argv)>4 else 1)
W=list(itertools.product(range(1,n+1),repeat=N)); idx={w:k for k,w in enumerate(W)}; nw=len(W)
mv=[]
for i in range(N-1):
    mv.append(np.array([idx[w[:i]+(w[i+1],w[i])+w[i+2:]] if w[i]<w[i+1] else idx[w] for w in W],dtype=np.int32))
# F[x] for x in S_N via BFS over permutations (right mult by s_i increasing length)
perm0=tuple(range(N)); F=[np.arange(nw,dtype=np.int32)]; seen={perm0:0}; fr=[perm0]
while fr:
    nf=[]
    for x in fr:
        for i in range(N-1):
            if x[i]<x[i+1]:
                y=x[:i]+(x[i+1],x[i])+x[i+2:]
                if y not in seen:
                    seen[y]=len(F); F.append(mv[i][F[seen[x]]]); nf.append(y)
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
    return S
def E_of(T):
    T=np.array(sorted(T)); loc=-np.ones(nw,dtype=np.int64); loc[T]=np.arange(len(T)); m=len(T)
    sub=loc[F[:,T]]; base=(np.arange(d)[:,None]*m)
    pv=rng.integers(0,p,size=m).astype(np.float64)
    M=np.bincount((base+sub).ravel(),weights=np.broadcast_to(pv,(d,m)).ravel(),minlength=d*m).reshape(d,m)
    return np.mod(M.astype(np.int64),p)
def tomat(A): return nmod_mat(A.shape[0],A.shape[1],[int(v) for v in A.ravel()],p)
def ann(pieces,K=None,stalemax=STALE):
    pieces=sorted(pieces,key=len,reverse=True)
    for T in pieces:
        stale=0
        while stale<stalemax:
            if K is not None and K.shape[0]==0: return K
            E=E_of(T)
            KE=E if K is None else np.array((tomat(K)*tomat(E)).entries(),dtype=np.int64).reshape(K.shape[0],E.shape[1])
            X,nul=tomat(KE).transpose().nullspace()
            k0=d if K is None else K.shape[0]
            if nul==k0: stale+=1; continue
            stale=0
            Y=np.array(X.entries(),dtype=np.int64).reshape(X.nrows(),X.ncols())[:,:nul].T
            K=Y if K is None else np.array((tomat(Y)*tomat(K)).entries(),dtype=np.int64).reshape(nul,d)
    return K if K is not None else np.eye(d,dtype=np.int64)
t0=time.time()
Wset={m:closure(byw[m]) for m in mus}
KV=ann([Wset[m] for m in mus]); dAV=KV.shape[0]; print('dim A =',d-dAV,round(time.time()-t0),flush=True)
only=eval(sys.argv[5]) if len(sys.argv)>5 else None
tot=0
for mu in mus:
    if only and mu not in only: continue
    I=closure([w for w in byw[mu] if any(asc(w)<=Sv[nu] for nu in mus if nu!=mu)])
    O=[closure([w for w in byw[nu] if asc(w)<=Sv[mu]]) for nu in mus if nu!=mu]
    O=[o for o in O if o]
    KIO=ann(([I] if I else [])+O)
    KMO=ann([Wset[mu]],KIO)
    dB=KIO.shape[0]-KMO.shape[0]
    Kne=ann([Wset[nu] for nu in mus if nu!=mu])
    dA=Kne.shape[0]-dAV
    tot+=dB-dA
    print(mu,'|M|',len(Wset[mu]),'|I|',len(I),'dB',dB,'dA',dA,'delta',dB-dA,round(time.time()-t0),flush=True)
print('sum delta',tot)
