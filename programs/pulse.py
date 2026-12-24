# Floating point, standard library.  Characteristic problem in two variables u, z for r, L = log(Omega), phi with data on u = 0 and z = 0:
#   (r^2)_uz = -Omega,   L_uz = -2 r_uz/r - 8 pi phi_u phi_z,   (r phi)_uz = r_uz phi.
# Data on u = 0: Omega = 1, phi = sqrt(delta) F(z/delta), r_zz = -4 pi r phi_z^2, r = 1, r_z = 1/2 at z = 0;  on z = 0: Omega = 1, phi = 0, r = 1-u.
# strength = 4 pi int F'^2.  The program tests signs of derivatives and compares with the closed formula for delta -> 0.
# An example with one profile, no error bounds.
import math
UMIN,UMAX,ZMAX=-9.0,0.2,0.25
def bump(x): y=4*(x-0.5); return math.exp(-1/(1-y*y)) if abs(y)<1 else 0.0
norm=4*math.pi*sum(bump((k+0.5)/4000)**2 for k in range(4000))/4000
def solve(delta,strength,n1,n2,nu):
    amp=math.sqrt(strength/norm)
    z=[delta*k/n1 for k in range(n1+1)]+[delta+(ZMAX-delta)*k/n2 for k in range(1,n2+1)]
    r0=[1.0]; rz=0.5; ph=[0.0]
    for k in range(len(z)-1):                       # data on u = 0, 8 substeps with the midpoint rule
        h=(z[k+1]-z[k])/8; r=r0[-1]; p=ph[-1]
        for i in range(8):
            f=amp*bump((z[k]+(i+0.5)*h)/delta)/math.sqrt(delta)
            rm=r+rz*h/2; a=-4*math.pi*rm*f*f; r+=h*rz+a*h*h/2; rz+=a*h; p+=h*f
        r0.append(r); ph.append(p)
    out={0:(0.0,r0,[0.0]*len(z),ph)}
    for sign,end in ((1,UMAX),(-1,-UMIN)):
        n=max(4,int(round(nu*end/(UMAX-UMIN)))); h=sign*end/n
        R,L,P=r0,[0.0]*len(z),ph
        for i in range(1,n+1):
            u=i*h; R1=[1-u]; L1=[0.0]; P1=[0.0]
            for k in range(len(z)-1):
                hk=h*(z[k+1]-z[k]); r00,r01,r10=R[k],R[k+1],R1[k]; l00,l01,l10=L[k],L[k+1],L1[k]; p00,p01,p10=P[k],P[k+1],P1[k]
                l11=l10+l01-l00; p11=p10+p01-p00
                for _ in range(3):
                    om=(math.exp(l00)+math.exp(l01)+math.exp(l10)+math.exp(l11))/4
                    s=r10*r10+r01*r01-r00*r00-om*hk
                    if s<=0: raise ArithmeticError("r^2 <= 0")
                    r11=math.sqrt(s); ruz=(r11-r10-r01+r00); rm=(r00+r01+r10+r11)/4
                    p11=(r10*p10+r01*p01-r00*p00+ruz*(p00+p01+p10+p11)/4)/r11
                    l11=l10+l01-l00-2*ruz/rm-8*math.pi*(p10+p11-p00-p01)*(p01+p11-p00-p10)/4
                R1.append(r11); L1.append(l11); P1.append(p11)
            R,L,P=R1,L1,P1; out[sign*i]=(u,R,L,P)
    return z,[out[k] for k in sorted(out)]
H=lambda r:(1-r/2)*math.exp(r/2)
def test(delta,strength,n1=60,n2=40,nu=460):
    z,row=solve(delta,strength,n1,n2,nu); res={}
    res['r_u<0']=all(row[i+1][1][k]<row[i][1][k] for i in range(len(row)-1) for k in range(len(z)))
    res['min r']=min(min(x[1]) for x in row)
    far=[x for x in row if x[0]<=-8+1e-9]
    res['r_z>0 far']=all(x[1][k+1]>x[1][k] for x in far for k in range(len(z)-1))
    def ratio(i,k):                                 # 2m/r = 1 + 2 r_u r_z / Omega, centred differences
        u0,A,_,_=row[i-1]; u1,B,_,_=row[i+1]; ru=(B[k]-A[k])/(u1-u0); q=row[i][1]
        kk=k+1 if k+1<len(z) else k; return 1+2*ru*(q[kk]-q[k-1])/(z[kk]-z[k-1])/math.exp(row[i][2][k])
    fi=[i for i in range(1,len(row)-1) if row[i][0]<=-8+1e-9]
    res['max 2m/r far']=max(ratio(i,k) for i in fi for k in range(1,len(z)))
    i=min(range(len(row)),key=lambda i:abs(row[i][0]+8)); res['m behind']=ratio(i,len(z)-1)*row[i][1][-1]/2
    k=min(range(len(z)),key=lambda k:abs(z[k]-0.125)); j=min(range(len(row)),key=lambda i:abs(row[i][0]))
    q=row[j][1]; res['r']=q[k]; rz=(q[k+1]-q[k-1])/(z[k+1]-z[k-1]); ru=(row[j+1][1][k]-row[j-1][1][k])/(row[j+1][0]-row[j-1][0])
    res['e+']=4*rz/q[k]; res['e-']=2*ru/q[k]
    res['dev']=max(abs(H(x[1][k])-H(1-x[0])*H(1-z[k]/2)/H(1))/(1+abs(H(x[1][k]))) for x in row for k in range(len(z)) if z[k]>=delta)
    return res
ok=True
def report(name,good):
    global ok; ok=ok and good; print(name,"OK" if good else "NOT OK")
A=test(0.02,1.0); B=test(0.005,1.0)
for n,x in (("delta = 0.02 ",A),("delta = 0.005",B)):
    print(n,"min r %.3f; u <= -8: max 2m/r %.4f, m behind the pulse %.4f; u = 0, z = 1/8: r %.4f, e+ %.3f, e- %.3f; deviation %.4f"%(x['min r'],x['max 2m/r far'],x['m behind'],x['r'],x['e+'],x['e-'],x['dev']))
    report("1  signs of r_u everywhere and of r_z for u <= -8, r > 0:",x['r_u<0'] and x['r_z>0 far'] and x['min r']>0)
    report("2  2m/r <= 1/2 for u <= -8, and both numbers e+, e- <= -3/2 at u = 0, z = 1/8:",x['max 2m/r far']<=0.5 and x['e+']<=-1.5 and x['e-']<=-1.5)
report("3  deviation from the closed formula becomes smaller, and m behind the pulse is close to 1:",B['dev']<A['dev']/1.5 and abs(B['m behind']-1)<0.05)
K=test(0.02,0.4); report("2c control, strength 0.4: e+ = %.3f is positive:"%K['e+'],K['e+']>0)
print("RESULT ALL CHECKS PASSED" if ok else "RESULT CHECKS FAILED"); raise SystemExit(0 if ok else 1)
