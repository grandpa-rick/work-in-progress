"""Shared helpers for scope297 (Q77 a_{n,m} B-half).  Right action, convention I:
v_w.pi_i = v_{w s_i} if w_i<w_{i+1} else v_w ; pibar_i = 1 - pi_i.  Exact over Z (dict vectors)."""
from collections import defaultdict
def asc(w): return frozenset(i+1 for i in range(len(w)-1) if w[i]<w[i+1])
def move(w,i):
    if w[i-1]<w[i]: return w[:i-1]+(w[i],w[i-1])+w[i+1:]
    return w
def act(vec,i,bar):
    out=defaultdict(int)
    for w,c in vec.items():
        u=move(w,i)
        if bar:
            if u!=w: out[w]+=c; out[u]-=c      # fixed words are killed by pibar
        else: out[u]+=c
    return {w:c for w,c in out.items() if c}
def w0word(a,b):
    """reduced word of w0 of parabolic on gens a..b (consecutive)"""
    word=[]
    for r in range(b-a+1): word+=list(range(a,b+1-r))
    return word
def factors(n,m):
    """a_{n,m} = pibar_{w0[1,n-1]} . pi_n . pibar_{w0[n+1,n+m-1]} . pibar_x  as list of (gen, bar)"""
    fs=[(i,1) for i in w0word(1,n-1)]+[(n,0)]+[(i,1) for i in w0word(n+1,n+m-1)]
    xw=[]
    for j in range(m): xw+=list(range(n-1+j,m+j-1,-1))   # runs (n-1+j,...,m+j)
    fs+=[(i,1) for i in xw]
    return fs, xw
def apply(vec,fs):
    for i,b in fs:
        vec=act(vec,i,b)
        if not vec: break
    return vec
def wt(w,n): return tuple(w.count(c) for c in range(1,n+1))
def Sset(mu):
    S=set(); acc=0; pos=[x for x in mu if x>0]
    for x in pos[:-1]: acc+=x; S.add(acc)
    return frozenset(S)
def is_cross(w,n):
    """exists mu' != wt(w) with Asc(w) subset S(mu')  (i.e. w is a cross S-word generator)"""
    A=asc(w)
    if len(A)<n-1: return True
    if len(A)>n-1: return False
    # mu' forced: block lengths of the cut set A, all n letters positive
    cuts=[0]+sorted(A)+[len(w)]
    mup=tuple(cuts[k+1]-cuts[k] for k in range(n))
    return mup!=wt(w,n)
def downset(u):
    """all words w with u reachable from w by moves (reverse moves = un-sort a descent)"""
    S={u}; st=[u]; N=len(u)
    while st:
        v=st.pop()
        for i in range(1,N):
            if v[i-1]>v[i]:
                x=v[:i-1]+(v[i],v[i-1])+v[i+1:]
                if x not in S: S.add(x); st.append(x)
    return S
S_=lambda w:''.join(map(str,w))
