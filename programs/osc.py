# Exact size test for oscillating functions, standard library.  a(s,s') = e^{i k (s-s')}; everything depends on z = k d only.
# Functions are finite sums of c z^p e^{i n z} with c in Q + iQ, as dicts (p,n) -> (re,im).
# (1/2)(th+1)(th+3)(th+4)(th+6), th = z d/dz, is applied to the double integrals with the weights s(1-s), (s(1-s))^2 m(s).
# If no derivative of a were removed, the result divided by d^2 would have the size z^0 or larger; expected are powers <= -1.
from fractions import Fraction as Fr
def cm(a,b): return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def add(p,q,c=(Fr(1),Fr(0))):
    r=dict(p)
    for k,x in q.items():
        y=cm(x,c); o=r.get(k,(Fr(0),Fr(0))); n=(o[0]+y[0],o[1]+y[1]); r[k]=n
        if n==(0,0): del r[k]
    return r
def mul(p,q):
    r={}
    for (a,k),x in p.items():
        for (b,l),y in q.items(): r=add(r,{(a+b,k+l):cm(x,y)})
    return r
def conj(p): return {(a,-k):(x[0],-x[1]) for (a,k),x in p.items()}
def th(p,c):                    # (th+c) p
    r={}
    for (a,k),x in p.items():
        r=add(r,{(a,k):(x[0]*(a+c),x[1]*(a+c))})
        if k: r=add(r,{(a+1,k):cm(x,(Fr(0),Fr(k)))})
    return r
def I(n):                       # int_0^1 s^n e^{isz} ds
    mi=(Fr(0),Fr(-1))
    if n==0: return {(-1,1):mi,(-1,0):(Fr(0),Fr(1))}
    r={}
    for (a,k),x in I(n-1).items(): r=add(r,{(a-1,k):cm(cm(x,mi),(Fr(-n),Fr(0)))})
    return add(r,{(-1,1):mi})
def J(pol):
    r={}
    for n,c in enumerate(pol): r=add(r,I(n),(Fr(c),Fr(0)))
    return r
def pm(p,q):
    r=[Fr(0)]*(len(p)+len(q)-1)
    for i,x in enumerate(p):
        for j,y in enumerate(q): r[i+j]+=Fr(x)*y
    return r
def op(p):
    for c in (1,3,4,6): p=th(p,c)
    return {k:(x[0]/2,x[1]/2) for k,x in p.items()}
ok=True
def report(name,good):
    global ok; ok=ok and good; print(name,"OK" if good else "NOT OK")
w=[0,1,-1]
flat=op(mul(J(w),conj(J(w)))); half=(Fr(1,2),Fr(0))
report("1  weight s(1-s) in both variables gives (e^{iz}+e^{-iz})/2:",flat=={(0,1):half,(0,-1):half})
for name,m in (("1",[1]),("s(1-s)",w),("s^2",[0,0,1]),("2-3s+s^5",[2,-3,0,0,0,1])):
    I1=J(w); I2=J(pm(pm(w,w),m))
    lin=op({(a+2,k):x for (a,k),x in add(mul(I2,conj(I1)),mul(I1,conj(I2))).items()})
    qua=op({(a+4,k):x for (a,k),x in mul(I2,conj(I2)).items()})
    a=max(a for a,k in lin)-2; b=max(a for a,k in qua)-4
    report("2  m = %s: top powers of z, divided by d^2 and d^4: %d, %d:"%(name,a,b),a<=-1 and b<=-1)
c=op({(a+2,k):x for (a,k),x in mul(J(w),conj(J([1]))).items()}); a=max(a for a,k in c)-2
report("2c control, weights that vanish one order less give the top power %d:"%a,a>=0)
print("RESULT ALL CHECKS PASSED" if ok else "RESULT CHECKS FAILED"); raise SystemExit(0 if ok else 1)
