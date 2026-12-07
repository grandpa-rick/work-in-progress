"""Check: in the move-orbit O of (w_y, w_y'), the only pair with first coord u is (u,u'), and only pair with second coord u' is (u,u').
Also z_u = (-1)^(n-1). Also lower bound check on same pair with c-combination."""
import sys
from split import move, act_pi, act_pibar, w0word
def run(n,y,y2):
    N=2*n
    W=lambda yy: tuple(range(1,n+1))+(yy,)+tuple(range(2,n+1))
    U=lambda yy: tuple(range(2,n+1))+(yy,1)+tuple(range(2,n+1))
    s,g=W(y),W(y2); u,u2=U(y),U(y2)
    st={(s,g)}; fr=[(s,g)]
    while fr:
        nf=[]
        for (a,b) in fr:
            for i in range(1,N):
                t=(move(a,i),move(b,i))
                if t not in st: st.add(t); nf.append(t)
        fr=nf
    A=[p for p in st if p[0]==u]; B=[p for p in st if p[1]==u2]
    vec={s:1}
    for b,J in [(1,range(1,n)),(0,[n]),(1,range(n+1,2*n))]:
        for i in w0word(list(J)): vec=(act_pibar if b else act_pi)(vec,i)
    print(n,y,y2,'orbit',len(st),'pairs with u:',A==[(u,u2)],'pairs with u2:',B==[(u,u2)],'z_u',vec.get(u),'expect',(-1)**(n-1),flush=True)
for n in [3,4,5]:
    for y in range(2,n+1):
        for y2 in range(2,n+1):
            if y!=y2: run(n,y,y2)
