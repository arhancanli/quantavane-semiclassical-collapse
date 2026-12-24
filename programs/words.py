# Exact symbolic test (needs sympy).  The operator (1/2) C (C-6), C = -Du Dv - 4 Du + 3 Dv + 12, Du = d d_u, Dv = d d_v, d = v-u,
# is applied to  d^2 int int g(s) h(t) a(u+s d, u+t d) ds dt  with g = (s(1-s))^2 m(s), h = t(1-t).
# After integration by parts the result is  d^2 [ int int n3 a + int n1 a(u+s d,u) ds + int n2 a(u+s d,v) ds ],  no derivative of a.
# The weights n1, n2, n3 are found by following all words in the letters X = (1-s) d_s, Y = s d_s (and the same in t),
# and the formula is compared with direct differentiation for polynomials a.
from sympy import symbols, diff, expand, integrate, Integer, factor
u,v,s,t=symbols('u v s t'); d=v-u
Du=lambda F: d*diff(F,u)
Dv=lambda F: d*diff(F,v)
C=lambda F: expand(-Du(Dv(F))-4*Du(F)+3*Dv(F)+12*F)
def I(F,*xs):
    F=expand(F)
    for x in xs: F=integrate(F,(x,0,1))
    return expand(F)
def left_Du(W):                         # normal order: words as dict (j,i) -> coefficient of Dv^j Du^i
    R={}
    def put(k,c): R[k]=R.get(k,0)+c
    def rec(j,i,c,pre):
        if j==0: put((pre,i+1),c); return
        rec(j-1,i,c,pre+1); rec(j-1,i,-c,pre); put((pre+j,i),-c)
    for (j,i),c in W.items(): rec(j,i,c,0)
    return R
left_Dv=lambda W:{(j+1,i):c for (j,i),c in W.items()}
def lin(*p):
    R={}
    for c,W in p:
        for k,x in W.items(): R[k]=R.get(k,0)+c*x
    return R
conj=lambda W,c0: lin((-1,left_Du(left_Dv(W))),(-6,left_Du(W)),(5,left_Dv(W)),(c0,W))     # C (c0 = 30) and C-6 (c0 = 24) after the factor d^2 is taken out
W={k:c for k,c in conj(conj({(0,0):Integer(1)},24),30).items() if c!=0}
ok=True
def report(name,good):
    global ok; ok=ok and good; print(name,"OK" if good else "NOT OK")
report("1  at most two letters of each kind in %d words:"%len(W),all(j<=2 and i<=2 for j,i in W))
class Left(Exception): pass
def weights(m):
    acc={'bulk':Integer(0),'t=0':Integer(0),'t=1':Integer(0)}
    def go(g,h,i,j,c,place):
        if i>0:
            if place!='bulk': raise Left(place)
            b=expand(g*(1-s))
            if b.subs(s,0)!=0 or b.subs(s,1)!=0: raise Left('end point in s')
            go(expand(-diff(b,s)),h,i-1,j,c,place)
            b0=(h*(1-t)).subs(t,0)
            if b0!=0: go(g,None,i-1,j,-c*b0,'t=0')
            go(g,expand(-diff((1-t)*h,t)),i-1,j,c,place)
        elif j>0:
            if place=='t=1': raise Left(place)
            b=expand(g*s)
            if b.subs(s,0)!=0 or b.subs(s,1)!=0: raise Left('end point in s')
            go(expand(-diff(b,s)),h,i,j-1,c,place)
            if place=='bulk':
                b1=(h*t).subs(t,1)
                if b1!=0: go(g,None,i,j-1,c*b1,'t=1')
                go(g,expand(-diff(t*h,t)),i,j-1,c,place)
        else: acc[place]+=c*(g if h is None else g*h)
    for (j,i),c in W.items(): go(expand(m),expand(t*(1-t)),i,j,c,'bulk')
    return [factor(expand(acc[k])/2) for k in ('t=0','t=1','bulk')]
g2=(s*(1-s))**2; first=True
for m in (Integer(1),1+3*s-5*s**2+s**3):
    n1,n2,n3=weights(g2*m); good=True; n=0
    for p,q in ((0,0),(1,0),(1,1),(2,0),(3,1),(2,2),(5,0),(4,3)):
        a=lambda x,y: x**p*y**q+x**q*y**p
        S1=u+s*d; S2=u+t*d
        F=expand(d**2*I(g2*m*t*(1-t)*a(S1,S2),s,t)); L=expand(C(C(F)-6*F)/2)
        E=expand(d**2*(I(n3*a(S1,S2),s,t)+I(n1*a(S1,u),s)+I(n2*a(S1,v),s)))
        good=good and expand(L-E)==0; n+=1
        if first and (p,q)==(3,1): control=expand(L-E-d**2*I(n1*a(S1,u),s)/10)!=0; first=False
    report("2  m = %s, %d symmetric polynomials a:"%(m,n),good)
report("2c control, weight n1 changed by one tenth is rejected:",control)
try: weights(expand(s*(1-s))); found=False
except Left: found=True
report("3c control, a weight in s with simple zeros leaves derivatives of a:",found)
print("RESULT ALL CHECKS PASSED" if ok else "RESULT CHECKS FAILED"); raise SystemExit(0 if ok else 1)
