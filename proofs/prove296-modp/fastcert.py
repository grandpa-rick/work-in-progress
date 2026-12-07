"""Vectorised B-check (randomised, mod p) + exact A-certificate (bipartite components) for a.1_mu.
fs factors: (b,J) b=1 pibar,0 pi; J = tuple of gens (w0 of parabolic) or ('w',reduced word)."""
import sys, itertools, numpy as np
from collections import defaultdict
from split import w0word, move, act_pi, act_pibar
P=1000003
class Ctx:
    def __init__(s,n,N):
        s.n,s.N=n,N; nw=n**N; s.nw=nw
        digs=np.array(list(itertools.product(range(1,n+1),repeat=N)),dtype=np.int8); s.digs=digs
        pw=n**np.arange(N-1,-1,-1)
        s.mv=[]
        for i in range(N-1):
            a,b=digs[:,i].astype(np.int64),digs[:,i+1].astype(np.int64)
            asc=a<b; idx=np.arange(nw)
            sw=idx+(b-a)*pw[i]+(a-b)*pw[i+1]
            s.mv.append(np.where(asc,sw,idx))
        s.ascm=np.zeros(nw,dtype=np.int64)
        for i in range(N-1): s.ascm|=((digs[:,i]<digs[:,i+1]).astype(np.int64)<<i)
        s.wt=np.zeros((nw,n),dtype=np.int16)
        for c in range(n): s.wt[:,c]=(digs==c+1).sum(1)
        s.key=(s.wt.astype(np.int64)*((N+1)**np.arange(n))).sum(1)
    def closure(s,mask):
        m=mask.copy(); fr=m.copy()
        while fr.any():
            new=np.zeros_like(m)
            for i in range(s.N-1): new[s.mv[i][fr]]=True
            fr=new&~m; m|=new
        return m
    def Smask(s,mu):
        c=np.cumsum(mu)[:-1]; S=0
        for j in c:
            if 0<j<s.N and True: S|=1<<(int(j)-1)
        # only positions between consecutive nonzero parts: partial sums of positive parts
        S=0; acc=0; pos=[x for x in mu if x>0]
        for x in pos[:-1]: acc+=x; S|=1<<(acc-1)
        return S
    def IO(s,mu):
        mu=tuple(mu); kmu=sum(mu[c]*(s.N+1)**c for c in range(s.n))
        inM=s.key==kmu
        mus=np.unique(s.wt,axis=0)
        Smu=s.Smask(mu)
        Ogen=(~inM)&((s.ascm & ~Smu)==0)
        Igen=np.zeros(s.nw,bool)
        for nu in mus:
            nu=tuple(int(x) for x in nu)
            if nu==mu: continue
            Sn=s.Smask(nu); Igen|=inM&((s.ascm&~Sn)==0)
        return s.closure(Igen),s.closure(Ogen),inM
    def apply_vec(s,v,fs):
        for b,J in fs:
            word=J[1] if J and J[0]=='w' else w0word(list(J))
            for i in word:
                pv=np.bincount(s.mv[i-1],weights=v,minlength=s.nw)
                v=np.mod(v-pv,P) if b else np.mod(pv,P)
        return v
    def Bcheck(s,mu,fs,trials=2):
        I,O,inM=s.IO(mu); rng=np.random.default_rng(0); bad=0
        for M in (I,O):
            for _ in range(trials):
                v=np.zeros(s.nw); v[M]=rng.integers(1,P,size=M.sum())
                if np.any(s.apply_vec(v,fs)): bad+=1
        return int(I.sum()),int(O.sum()),int(inM.sum()),bad
def Acert(N,fs,s,g):
    def app(vec):
        for b,J in fs:
            word=J[1] if J and J[0]=='w' else w0word(list(J))
            for i in word: vec=(act_pibar if b else act_pi)(vec,i)
            if not vec: break
        return vec
    z=app({s:1}); st={(s,g)}; fr=[(s,g)]
    while fr:
        nf=[]
        for (a,b) in fr:
            for i in range(1,N):
                t=(move(a,i),move(b,i))
                if t not in st: st.add(t); nf.append(t)
        fr=nf
    par={}
    def f(x):
        while par.setdefault(x,x)!=x: x=par[x]
        return x
    for a,b in st: par[f((0,a))]=f((1,b))
    sums=defaultdict(int)
    for t,c in z.items(): sums[f((0,t))]+=c
    return len(z),len(st),sum(1 for v in sums.values() if v)
if __name__=='__main__':
    n,N=int(sys.argv[1]),int(sys.argv[2]); fs=eval(sys.argv[3]); mu=eval(sys.argv[4])
    T=lambda x: tuple(int(c) for c in x)
    C=Ctx(n,N); print('B (|I|,|O|,|M|,#bad trials):',C.Bcheck(mu,fs))
    if len(sys.argv)>5:
        for g in sys.argv[6].split(','): print('partner',g,'(|z|,orbit,#nonzero comps):',Acert(N,fs,T(sys.argv[5]),T(g)))
