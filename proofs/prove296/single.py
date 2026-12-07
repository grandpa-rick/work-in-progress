"""For N=2n, y>=2: s=w_y, z=s.a_n. Find words g (other weight) with (z,0) notin span{(s x, g x)}."""
import sys, itertools
from collections import defaultdict
from flint import fmpz_mat
from split import asc, move, act_pi, act_pibar, w0word
n=int(sys.argv[1]); N=2*n; y=int(sys.argv[2])
fs=[(1,range(1,n)),(0,[n]),(1,range(n+1,2*n))]
def apply(vec):
    for b,J in fs:
        for i in w0word(list(J)): vec=(act_pibar if b else act_pi)(vec,i)
    return vec
s=tuple(range(1,n+1))+(y,)+tuple(range(2,n+1))
z=apply({s:1}); print('s',s,'z',z)
wt=lambda w: tuple(w.count(c) for c in range(1,n+1))
def test(g):
    st={(s,g)}; fr=[(s,g)]
    while fr:
        nf=[]
        for (a,b) in fr:
            for i in range(1,N):
                t=(move(a,i),move(b,i))
                if t not in st: st.add(t); nf.append(t)
        fr=nf
    keys={}
    def key(k):
        if k not in keys: keys[k]=len(keys)
        return keys[k]
    rows=[]
    for (a,b) in st:
        rows.append({key((0,a)):1, key((1,b)):1})
    tg={key((0,t)):c for t,c in z.items()}
    nk=len(keys)
    M=[[r.get(k,0) for k in range(nk)] for r in rows]
    return fmpz_mat(M+[[tg.get(k,0) for k in range(nk)]]).rank()==fmpz_mat(M).rank()+1
cands=sys.argv[3] if len(sys.argv)>3 else None
W=itertools.product(range(1,n+1),repeat=N)
hits=[]
for g in W:
    if wt(g)==wt(s): continue
    if cands=='asc' and asc(g)!=asc(s): continue
    if test(g): hits.append(g)
print(len(hits))
for g in hits[:60]: print(''.join(map(str,g)),wt(g),sorted(asc(g)))
