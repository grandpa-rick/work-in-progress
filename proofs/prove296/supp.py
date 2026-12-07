import sys, itertools
from collections import Counter
from split import act_pi, act_pibar, w0word
n,N=int(sys.argv[1]),int(sys.argv[2]); fs=eval(sys.argv[3])
def app(vec):
    for b,J in fs:
        word=J[1] if J and J[0]=='w' else w0word(list(J))
        for i in word:
            vec=(act_pibar if b else act_pi)(vec,i)
            if not vec: return vec
    return vec
# words not killed: prefix must be 12..n (first factor), so enumerate tails only
pre=tuple(range(1,n+1)); out=[]
for t in itertools.product(range(1,n+1),repeat=N-n):
    w=pre+t
    if app({w:1}): out.append(w)
# sanity: a word without prefix 12..n is killed by the first factor (proved), skip
print(len(out)); print(Counter(tuple(w.count(c) for c in range(1,n+1)) for w in out))
for w in out[:40]: print(''.join(map(str,w)))
