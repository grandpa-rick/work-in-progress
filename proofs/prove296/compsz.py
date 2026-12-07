import sys
from collections import defaultdict, Counter
from split import move, act_pi, act_pibar, w0word
N=int(sys.argv[1]); fs=eval(sys.argv[2]); T=lambda x: tuple(int(c) for c in x); s=T(sys.argv[3]); g=T(sys.argv[4])
def app(vec):
    for b,J in fs:
        word=J[1] if J and J[0]=='w' else w0word(list(J))
        for i in word: vec=(act_pibar if b else act_pi)(vec,i)
    return vec
z=app({s:1}); st={(s,g)}; fr=[(s,g)]
while fr:
    nf=[]
    for (a,b) in fr:
        for i in range(1,N):
            t=(move(a,i),move(b,i))
            if t not in st: st.add(t); nf.append(t)
    fr=nf
first=defaultdict(set); second=defaultdict(set)
for a,b in st: first[a].add(b); second[b].add(a)
# component size of each z word: is it {u,u'} with u'->only u ?
iso=0; sizes=Counter()
for u in z:
    bs=first[u]
    if len(bs)==1 and second[next(iter(bs))]=={u}: iso+=1
    sizes[len(bs)]+=1
print('|z|',len(z),'z-words that are isolated pairs',iso,'#partners distribution',dict(sizes))
S=lambda w:''.join(map(str,w))
lo=min(z,key=lambda w: sum(1 for i in range(len(w)) for j in range(i+1,len(w)) if w[i]>w[j]))
print('min-inversion z word',S(lo),z[lo],'partners',[S(b) for b in first[lo]])
