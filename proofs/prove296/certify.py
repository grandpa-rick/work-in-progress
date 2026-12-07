"""Exact certificate for a.1_mu in B\\A.  fs = factor list ((b,J): b=1 pibar_{w0 J}, b=0 pi_{w0 J}; J may be a reduced word given as ('w',(i,..)) ).
B: a kills every word of I_mu (in M_mu) and O_mu (other weights)  [PROVE295 single-weight criterion].
notA: partner word g (other weight): exists bipartite component C of the simultaneous-move orbit of (s,g) with sum_{a in C_1} (s.a)_a != 0."""
import sys, itertools
from collections import defaultdict
from split import asc, move, act_pi, act_pibar, w0word
def mk(n,N,fs):
    def app(vec):
        for b,J in fs:
            word=J[1] if J and J[0]=='w' else w0word(list(J))
            for i in word: vec=(act_pibar if b else act_pi)(vec,i)
            if not vec: break
        return vec
    return app
def Bcheck(n,N,app,mu):
    W=list(itertools.product(range(1,n+1),repeat=N))
    wt=lambda w: tuple(w.count(c) for c in range(1,n+1))
    mus=sorted({wt(w) for w in W}); byw={m:[] for m in mus}
    for w in W: byw[wt(w)].append(w)
    Sv={m:asc(tuple(c for c in range(1,n+1) for _ in range(m[c-1]))) for m in mus}
    def closure(ws):
        S=set(ws); st=list(S)
        while st:
            v=st.pop()
            for i in range(1,N):
                u=move(v,i)
                if u not in S: S.add(u); st.append(u)
        return S
    I=closure([w for w in byw[mu] if any(asc(w)<=Sv[nu] for nu in mus if nu!=mu)])
    O=set()
    for nu in mus:
        if nu!=mu: O|=closure([w for w in byw[nu] if asc(w)<=Sv[mu]])
    bad=[w for w in I|O if app({w:1})]
    return len(I),len(O),bad
def Acert(N,app,s,g):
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
    for t,c in z.items():
        if (0,t) in par: sums[f((0,t))]+=c
        else: sums[('alone',t)]+=c   # word not reached?? cannot happen (z in s.H)
    good=[(k,v) for k,v in sums.items() if v]
    return len(z),len(st),good
if __name__=='__main__':
    n,N=int(sys.argv[1]),int(sys.argv[2]); fs=eval(sys.argv[3]); mu=eval(sys.argv[4])
    T=lambda x: tuple(int(c) for c in x); s=T(sys.argv[5]); gs=[T(x) for x in sys.argv[6].split(',')]
    app=mk(n,N,fs)
    nI,nO,bad=Bcheck(n,N,app,mu); print('B-check: |I|',nI,'|O|',nO,'survivors',len(bad))
    for g in gs:
        nz,no,good=Acert(N,app,s,g); print('partner',''.join(map(str,g)),'|z|',nz,'orbit',no,'#components with nonzero z-sum',len(good),good[:3])
