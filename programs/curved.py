# Exact rational arithmetic, power series at a point of the centre R = 0 as dicts (exponents of u, v) -> Fraction.  Standard library.
# One metric with functions f, b that are not constant, one field with l = 2.  Its tensor is rebuilt from kernels with l = 0, 1:
# the kernels are fitted to the uv-component and to the angular pressure; the components uu and vv are not used in the fit.
# Six controls: one ingredient is changed, and the program has to notice it at the stated place.
# On power series the terms of the curvature raise the degree, so the iterations end by themselves: convergence is not tested here.
from fractions import Fraction as Fr
from math import comb, factorial as f
import sys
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
U={(1,0):Fr(1)}; V={(0,1):Fr(1)}; d=add(V,U,-1); one={(0,0):Fr(1)}
def divd(p):            # exact division by v-u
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
def g1(i): return {(i-k,k):comb(i,k)*B(k+2,i-k+2) for k in range(i+1)}     # int s(1-s)(u+sd)^i
def M(a):
    r={}
    for (i,j),x in a.items(): r=add(r,mul(g1(i),g1(j)),x)
    return r
class Found(Exception): pass
def need(c,where):
    if not c: raise Found(where)
def C(p,c0=12):
    return add(add(sc(mul(mul(d,d),D(D(p,0),1)),-1),mul(d,add(D(p,0),D(p,1),-1)),-4),p,c0)
def run(DM,c0=12,c6=6,l0=Fr(-1,2),dq=0,bad=False,test_cons=True):
    # curved metric with regular centre, power series at a point of the centre: Omega = e^{2f}/2, r = (d/2) e^{f+d^2 b}
    CMP=DM-6
    def tc(p,n=DM): return {k:x for k,x in p.items() if k[0]+k[1]<=n}
    def mul(p,q):
        r={}
        for (a,b),x in p.items():
            for (c,e),y in q.items():
                if a+b+c+e<=DM: r[a+c,b+e]=r.get((a+c,b+e),0)+x*y
        return {k:x for k,x in r.items() if x!=0}
    def pw(p,n):
        r=one
        for _ in range(n): r=mul(r,p)
        return r
    def expo(p):
        r=one; t=one
        for k in range(1,DM+1): t=sc(mul(t,p),Fr(1,k)); r=add(r,t)
        return r
    tt=sc(add(U,V),Fr(1,2)); dd=mul(d,d)
    f_=add(add(sc(tt,Fr(1,3)),sc(dd,Fr(1,5))),sc(mul(tt,tt),Fr(-1,2)))          # even functions
    b_=add(sc(one,Fr(2,7)),add(sc(tt,Fr(1,2)),sc(dd,Fr(-1,3))))
    rho=sc(expo(add(f_,mul(dd,b_))),Fr(1,2)); irho=sc(expo(sc(add(f_,mul(dd,b_)),-1)),2)
    Om=sc(expo(sc(f_,2)),Fr(1,2)); iOm=sc(expo(sc(f_,-2)),2); r=mul(d,rho); ir=irho    # 1/r = irho/d
    cc=expo(sc(mul(dd,b_),-2))                                                  # Omega/(2 rho^2)
    ruv_r=mul(add(divd(add(D(rho,0),D(rho,1),-1)),D(D(rho,0),1)),irho)
    def wave(ph,l):         # phi_uv + (r_u phi_v + r_v phi_u)/r + l(l+1) Omega/(2r^2) phi, times d^2 for l>0
        s=mul(d,add(D(ph,0),D(ph,1),-1))
        if l: s=add(s,mul(cc,ph),l*(l+1))
        a=add(D(D(ph,0),1),add(divn(s,2),mul(add(mul(D(rho,0),D(ph,1)),mul(D(rho,1),D(ph,0))),irho)))
        return a
    def toTR(p):
        q={}
        for (i,j),x in p.items():
            for a in range(i+1):
                for b in range(j+1): k=(i+j-a-b,a+b); q[k]=q.get(k,0)+x*comb(i,a)*comb(j,b)*(-1)**a
        return {k:x for k,x in q.items() if x!=0}
    def fromTR(p):
        q={}; R=sc(d,Fr(1,2))
        for (i,j),x in p.items(): q=add(q,mul(pw(tt,i),pw(R,j)),x)
        return q
    def flatinv(src,l):     # flat: phi_uv+(phi_u-phi_v)/d+l(l+1)phi/d^2 = src, no R^l term
        s=toTR(src); F={}
        for k in range(l if l else 0,DM+1,2):
            z={}
            for (i,j),x in F.items():
                if j==k and i>1: z[i-2]=z.get(i-2,0)+x*i*(i-1)
            for (i,j),x in s.items():
                if j==k: z[i]=z.get(i,0)-4*x
            for i,x in z.items():
                if x!=0 and i+k+2<=DM: F[i,k+2]=Fr(x)/((k+2)*(k+3)-l*(l+1))
        return fromTR(F)
    def solve(src,l,F0):
        F=F0
        for _ in range(DM+2):
            e=add(src,wave(F,l),-1); e=tc(e,DM-2)
            if not e: break
            F=add(F,flatinv(e,l))
        return F
    def low(p,n): return tc(p,n)=={}
    def tens(bil,l):        # bil(P,Q): sum of coefficients; list of (c,phi,chi)
        F={};uu={};vv={}
        for c,p,q in bil:
            F=add(F,mul(p,q),c); uu=add(uu,mul(D(p,0),D(q,0)),c); vv=add(vv,mul(D(p,1),D(q,1)),c)
        Q=mul(divn(F,2),sc(mul(irho,irho),l*(l+1))) if l else {}
        bx=sc(mul(wave(F,0),iOm),2)
        return uu,vv,sc(mul(Om,Q),Fr(1,2)),add(sc(bx,Fr(1,4)),Q,Fr(1,2))
    R=sc(d,Fr(1,2))
    ph=solve({},2,mul(mul(R,R),add(one,tt))); need(low(wave(ph,2),DM-4),'field')
    E=tens([(Fr(1),ph,ph)],2)
    if bad: E=(add(E[0],dd),add(E[1],dd),E[2],E[3])
    # conservation
    r2=mul(r,r); lam=sc(f_,2)
    co=add(add(D(mul(r2,E[1]),0),D(mul(r2,E[2]),1)),add(sc(mul(mul(r,D(r,1)),mul(Om,E[3])),2),mul(D(lam,1),mul(r2,E[2])),-1))
    need(E[2] and E[3],'field')
    if test_cons: need(low(co,CMP),'conservation')
    q=add(sc(divn(add(cc,one,-1),2),2),ruv_r,-1)
    if dq: q=add(q,one,dq)
    def Tm(i,j):
        s={}; ker={(0,2):1,(1,1):-2,(2,0):1}
        for k,c in {(1,1):2,(2,0):-2,(1,2):-2,(2,1):2}.items(): ker[k]=ker.get(k,0)+c
        for p in range(i+1):
            for z in range(j+1):
                c=sum(Fr(co,(a+p+1)*(a+p+1+b+z+1)) for (a,b),co in ker.items())
                s=add(s,mul({(i+j-p-z,0):Fr(1)},pw(d,p+z)),comb(i,p)*comb(j,z)*c)
        return mul(s,pw(d,4))
    TM={}
    def T(g):
        s={}
        for (i,j),x in g.items():
            if i+j+4<=DM:
                if (i,j) not in TM: TM[i,j]=Tm(i,j)
                s=add(s,TM[i,j],x)
        return s
    def psi1(i):            # = d^2 * series
        p0=mul(dd,g1(i)); p=p0
        for _ in range(DM//2+1): p=add(p0,T(divn(mul(q,p),2)))
        return p
    nd=DM-5
    f1=[mul(divd(psi1(i)),irho) for i in range(nd+1)]
    for i in range(3): need(low(wave(f1[i],1),DM-6),'solutions l=1')
    X1=mul(mul(r2,r2),mul(E[2],iOm)); G=tc(divn(X1,4),nd)
    inv4=lambda G: (lambda c: sc(add(C(c,c0),c,-c6),Fr(1,2)))(C(G,c0))
    def diag(a,fl,l):       # sum a_ij psi_i psi_j / d^(2l+2)
        s={}
        for (i,j),x in a.items(): s=add(s,mul(fl[i],fl[j]),x)
        return tc(divn(mul(s,r2),2*l+2),nd)
    a={}
    for it in range(nd+2):
        e=add(G,diag(a,f1,1),-1)
        if not tc(e,nd): break
        a=tc(add(a,inv4(e)),nd)
    need(tc(e,nd)=={},'kernel l=1')
    E1=tens([(x,f1[i],f1[j]) for (i,j),x in a.items()],1)
    need(low(add(E1[2],E[2],-1),nd-0),'component uv')
    h=tc(add(E[3],E1[3],-1),CMP)
    F=solve(sc(mul(Om,h),2),0,{}); X0=mul(r2,F)
    def f0(i):
        p0=add({(0,i+1):Fr(1,i+1)},{(i+1,0):Fr(1,i+1)},-1)
        # psi = p0 + int int_{u<u'<v'<v} V0 psi, V0=-ruv_r
        p=p0
        for _ in range(DM//2+1):
            g=mul(sc(ruv_r,-1),p); s={}
            for (m,n),x in g.items():
                if m+n+2<=DM:      # int_{u<u'<v'<v} u'^m v'^n
                    s=add(s,{(m+1,n+1):Fr(-1,(m+1)*(n+1))},x); s=add(s,{(0,m+n+2):Fr(1,(m+1)*(m+n+2))},x); s=add(s,{(m+n+2,0):Fr(1,(m+1))*(Fr(1,n+1)-Fr(1,m+n+2))},x)
            p=add(p0,s)
        return mul(divd(p),irho)
    z0=[f0(i) for i in range(nd+1)]
    for i in range(3): need(low(wave(z0[i],0),DM-5),'solutions l=0')
    G0=tc(divn(X0,2),nd); a0={}
    for it in range(nd+2):
        e=tc(add(G0,diag(a0,z0,0),-1),nd)
        if not e: break
        a0=add(a0,sc(D(D(tc(mul(dd,e),nd+2),0),1),l0))
    need(e=={},'kernel l=0')
    E0=tens([(x,z0[i],z0[j]) for (i,j),x in a0.items()],0)
    for c,nm in enumerate(("uu","vv","uv","sigma")): need(low(add(add(E0[c],E1[c]),E[c],-1),nd-2),'component '+nm)
    return nd-2,[len(tc(E[c],nd-2)) for c in range(4)]

ok=True
order=int(sys.argv[1]) if len(sys.argv)>1 else 14
try:
    deg,n=run(order); print("series up to order",order,": conservation, wave equations, both kernels; uu, vv, uv, sigma agree up to degree",deg,", terms compared:",n,"OK")
except Found as e: ok=False; print("series up to order",order,": difference found at:",e,"NOT OK")
for name,place,par in (
    ("constant 11 in the place of 12 in the fourth order operator",("kernel l=1",),dict(c0=11)),
    ("shift 5 in the place of 6 in the fourth order operator",("kernel l=1",),dict(c6=5)),
    ("factor -1/3 in the place of -1/2 for l=0",("kernel l=0","component uu","component vv","component sigma"),dict(l0=Fr(-1,3))),
    ("potential for l=1 plus 1",("solutions l=1",),dict(dq=1)),
    ("d^2 added to uu and vv",("conservation",),dict(bad=True)),
    ("d^2 added to uu and vv, conservation not tested",("component uu","component vv"),dict(bad=True,test_cons=False))):
    try: run(10,**par); found="nothing"
    except Found as e: found=str(e)
    good=found in place; ok=ok and good; print("control:",name,"-> noticed at:",found,"OK" if good else "NOT OK")
print("RESULT ALL CHECKS PASSED" if ok else "RESULT CHECKS FAILED"); sys.exit(0 if ok else 1)
