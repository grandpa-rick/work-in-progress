"""For factor list fs and weight mu: list words in cross-image sets I_mu (in M_mu) and O_mu (other weights) NOT killed by a."""
import sys, itertools
from split import asc, move, act_pi, act_pibar, w0word
n,N=int(sys.argv[1]),int(sys.argv[2]); fs=eval(sys.argv[3]); mu=eval(sys.argv[4])
W=list(itertools.product(range(1,n+1),repeat=N))
wt=lambda w: tuple(w.count(c) for c in range(1,n+1))
mus=sorted({wt(w) for w in W}); byw={m:[] for m in mus}
for w in W: byw[wt(w)].append(w)
Sv={m:asc(tuple(c for c in range(1,n+1) for _ in range(m[c-1]))) for m in mus}
def apply(vec):
    for b,J in fs:
        for i in w0word(list(J)): vec=(act_pibar if b else act_pi)(vec,i)
        if not vec: break
    return vec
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
S=lambda w:''.join(map(str,w))
surv=[w for w in I if apply({w:1})]; survO=[w for w in O if apply({w:1})]
print('I survivors',len(surv),sorted(S(w) for w in surv)[:20]); print('O survivors',len(survO),sorted(S(w) for w in survO)[:20])
print('nonI words and images:')
for w in byw[mu]:
    if w not in I: print(' ',S(w),'->',len(apply({w:1})),'terms')
