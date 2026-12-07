import sys, itertools
from split import asc, move
n,N=map(int,sys.argv[1:3])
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
for mu in mus:
    I=closure([w for w in byw[mu] if any(asc(w)<=Sv[nu] for nu in mus if nu!=mu)])
    if len(I)<len(byw[mu]): print(mu,len(byw[mu]),len(I), [''.join(map(str,w)) for w in byw[mu] if w not in I][:6])
