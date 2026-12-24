# Exact rational arithmetic, polynomials as dicts (exponents of u, v) -> Fraction.  Standard library only.
# Part 1: inverse of the double integral with the weight s(1-s) s'(1-s').  Part 2: an integral operator T.
# Part 3: tensors of polynomial fields with l = 2, 3, 4 are rebuilt from kernels with l = 0, 1.  Each part has a control.
from fractions import Fraction as Fr
from math import comb, factorial as f
def add(p,q,c=1):
    r=dict(p)
    for k,x in q.items():
        r[k]=r.get(k,0)+c*x
        if r[k]==0: del r[k]
    return r
def mul(p,q):
    r={}
    for (a,b),x in p.items():
        for (c,d),y in q.items(): r[a+c,b+d]=r.get((a+c,b+d),0)+x*y
    return {k:x for k,x in r.items() if x!=0}
def sc(p,c): return {k:x*c for k,x in p.items()} if c else {}
def D(p,i):
    r={}
    for k,x in p.items():
        if k[i]>0:
            l=list(k); l[i]-=1; r[tuple(l)]=x*k[i]
    return r
def pw(p,n):
    r={(0,0):Fr(1)}
    for _ in range(n): r=mul(r,p)
    return r
U={(1,0):Fr(1)}; V={(0,1):Fr(1)}; d=add(V,U,-1)
def divd(p):                                    # exact division by v-u
    p=dict(p); r={}
    while p:
        k=max(p,key=lambda k:(k[1],k[0])); x=p[k]
        assert k[1]>0,"not divisible"
        m={(k[0],k[1]-1):x}; r=add(r,m); p=add(p,mul(m,d),-1)
    return r
def divn(p,n):
    for _ in range(n): p=divd(p)
    return p
def B(a,b): return Fr(f(a-1)*f(b-1),f(a+b-1))
def g1(i): return {(i-k,k):comb(i,k)*B(k+2,i-k+2) for k in range(i+1)}       # int s(1-s)(u+sd)^i ds
def M(a):
    r={}
    for (i,j),x in a.items(): r=add(r,mul(g1(i),g1(j)),x)
    return r
def C(p,c0=12):                                 # -d^2 d_u d_v - 4 d (d_u-d_v) + c0
    return add(add(sc(mul(mul(d,d),D(D(p,0),1)),-1),mul(d,add(D(p,0),D(p,1),-1)),-4),p,c0)
def inv(G,c0=12): c=C(G,c0); return sc(add(C(c,c0),c,-6),Fr(1,2))
ok=True
def report(name,good):
    global ok; ok=ok and good; print(name,"OK" if good else "NOT OK")
# 1
n=0; good=True
for deg in range(11):
    for i in range(deg//2+1):
        P=add({(i,deg-i):Fr(1)},{(deg-i,i):Fr(1)}); good=good and M(inv(P))==P and inv(M(P))==P; n+=1
for m in range(0,12,2):
    P=pw(d,m); good=good and M(P)==sc(P,Fr(2,(m+1)*(m+3)*(m+4)*(m+6))); n+=1
report("1  double integral and fourth order operator are inverse to each other, %d polynomials:"%n,good)
P=add({(1,3):Fr(1)},{(3,1):Fr(1)}); report("1c control, constant 11 in the place of 12 is rejected:",M(inv(P,11))!=P)
# 2: L T g = -g for g = d^2 h, L = d_u d_v + 2/d^2
def Tm(i,j,two=2):                              # T(d^2 u^i v^j)
    r={}
    for p in range(i+1):
        for q in range(j+1):
            ker={(0,2):1,(1,1):-2,(2,0):1}
            for (x,y),c in {(1,1):two,(2,0):-two,(1,2):-two,(2,1):two}.items(): ker[x,y]=ker.get((x,y),0)+c
            c=sum(Fr(co,(a+p+1)*(a+p+1+b+q+1)) for (a,b),co in ker.items())
            r=add(r,mul({(i+j-p-q,0):Fr(1)},pw(d,p+q)),comb(i,p)*comb(j,q)*c)
    return mul(r,pw(d,4))
def rest(i,j,two=2):
    t=Tm(i,j,two); return add(add(D(D(t,0),1),divn(t,2),2),mul(mul(d,d),{(i,j):Fr(1)}))
report("2  equation for T, 25 monomials:",all(rest(i,j)=={} for i in range(5) for j in range(5)))
report("2c control, factor 1 in the place of 2 in the kernel is rejected:",rest(1,2,1)!={})
# 3
tt=sc(add(U,V),Fr(1,2)); R=sc(d,Fr(1,2)); Om=Fr(1,2); r2=mul(R,R)
def tr(p):                                      # polynomial in (t,R) -> (u,v)
    r={}
    for (i,j),x in p.items(): r=add(r,mul(pw(tt,i),pw(R,j)),x)
    return r
def tens(fields,l,quarter=Fr(1,4)):             # components uu, vv, uv and the angular pressure
    F={};uu={};vv={}
    for c,p,q in fields:
        F=add(F,mul(p,q),c); uu=add(uu,mul(D(p,0),D(q,0)),c); vv=add(vv,mul(D(p,1),D(q,1)),c)
    Z=sc(divn(F,2),4*l*(l+1)) if l else {}
    box=sc(add(D(D(F,0),1),divd(add(D(F,0),D(F,1),-1))),4)
    return uu,vv,sc(Z,Om/2),add(sc(box,quarter),Z,Fr(1,2))
def cons(E): return add(add(D(mul(r2,E[1]),0),D(mul(r2,E[2]),1)),mul(R,E[3]),Fr(1,2))
def rebuild(E):
    a=inv(divn(mul(r2,sc(mul(r2,E[2]),1/Om)),4))
    fi=lambda i: sc(mul(d,g1(i)),2)
    E1=tens([(x,fi(i),fi(j)) for (i,j),x in a.items()],1)
    h=add(E[3],E1[3],-1); ht={}                 # solve box F = 4h with F = 0 at R = 0, in (t,R)
    for (i,j),x in h.items():
        for p in range(i+1):
            for q in range(j+1): k=(i+j-p-q,p+q); ht[k]=ht.get(k,0)+x*comb(i,p)*comb(j,q)*(-1)**p
    ht={k:x for k,x in ht.items() if x!=0}; assert all(k[1]%2==0 for k in ht)
    F={}; top=max([k[1] for k in ht]+[0])+2*max([k[0] for k in ht]+[0])+6
    for n2 in range(0,top,2):
        s={}
        for (i,j),x in F.items():
            if j==n2 and i>1: s[i-2]=s.get(i-2,0)+x*i*(i-1)
        for (i,j),x in ht.items():
            if j==n2: s[i]=s.get(i,0)-4*x
        for i,x in s.items():
            if x!=0: F[i,n2+2]=Fr(x)/((n2+2)*(n2+3))
    a0=sc(D(D(mul(r2,tr(F)),0),1),Fr(-1,2))
    f0=lambda i: sc(divd(add({(0,i+1):Fr(1,i+1)},{(i+1,0):Fr(1,i+1)},-1)),2)
    E0=tens([(x,f0(i),f0(j)) for (i,j),x in a0.items()],0)
    return [add(E0[c],E1[c]) for c in range(4)]
for l,fld in ((2,{(3,2):Fr(1),(1,4):Fr(3,7)}),(2,{(0,2):Fr(1)}),(3,{(2,3):Fr(1),(0,5):Fr(1,9)}),(4,{(1,4):Fr(1)})):
    ph=tr(fld); wave=add(add(D(D(ph,0),1),divd(add(D(ph,0),D(ph,1),-1))),divn(ph,2),l*(l+1))
    E=tens([(Fr(1),ph,ph)],l); good=wave=={} and cons(E)=={} and rebuild(E)==list(E)
    report("3  l = %d: field equation, conservation, all four components:"%l,good)
one={(0,0):Fr(1)}; bad=(add(E[0],one),add(E[1],one),E[2],E[3]); new=rebuild(bad)
report("3c control, a constant added to uu and vv is not conserved and is not rebuilt:",cons(bad)!={} and new[2]==bad[2] and new[3]==bad[3] and new[0]!=bad[0] and new[1]!=bad[1])
print("RESULT ALL CHECKS PASSED" if ok else "RESULT CHECKS FAILED"); raise SystemExit(0 if ok else 1)
