"""Check the two Coxeter facts used in the Support Lemma proof sketch, for all 1<=m<=n<=12:
 (Z1) z := w0(J).x is length-additive, J=[1,n-2] u [n+1,N-1];
 (Z2) I(z) (pairs of original positions reversed) = all pairs inside [1,n-1], all pairs inside [n+1,N],
      and the cross pairs [1,n-m] x ({n} u [n+2,N]).   (Nothing else.)"""
from common import w0word, factors
def arrangement(word,N):
    p=list(range(1,N+1))
    for i in word: p[i-1],p[i]=p[i],p[i-1]
    return p
def invpairs(p): return {(b,a) for i,a in enumerate(p) for b in p[i+1:] if a>b}
ok=True
for n in range(1,13):
    for m in range(1,n+1):
        N=n+m; fs,xw=factors(n,m)
        J=(w0word(1,n-2) if n>=3 else [])+(w0word(n+1,N-1) if m>=2 else [])
        word=J+xw; I=invpairs(arrangement(word,N))
        Z1=len(I)==len(word)
        pred={(a,b) for a in range(1,n) for b in range(a+1,n)}|{(a,b) for a in range(n+1,N+1) for b in range(a+1,N+1)}
        pred|={(p,q) for p in range(1,n-m+1) for q in [n]+list(range(n+2,N+1))}
        Z2=I==pred; ok&=Z1 and Z2
        if not(Z1 and Z2): print('FAIL',n,m,Z1,Z2)
print('Z1,Z2 hold for all 1<=m<=n<=12:',ok)
