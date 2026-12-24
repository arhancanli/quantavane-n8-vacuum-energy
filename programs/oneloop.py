"""EXACT: the identity for the character of the 256 states behind V1 < 0 on the whole family, the supertraces of the family, and the comparison of the point y = 0 with the
five-dimensional vacuum M4 of Dall'Agata, Inverso, Partipilo (arXiv:2101.04149, Table 18), reduced on a circle.   FLOATING POINT: values of V1.
The masses are those of the table in the paper (polyfam.fields), which exact2.py and exact3.py prove."""
import sys,time,math,random; t0=time.time()
from collections import Counter
from polyfam import *
ok=[]
def rep(name,good): ok.append(bool(good)); print('ok ' if good else 'FAILED',name)
F=fields(); dof={'3/2':-4,'1':3,'1/2':-2,'0':1}
numbers={sp:sum(x[-1] for x in l) for sp,l in F.items()}; rep('number of fields 8, 28, 48, 45: '+str(numbers),numbers=={'3/2':8,'1':28,'1/2':48,'0':45})
massless=3; W=Counter({(0,0,0,0):2+2*massless-3*massless})          # graviton 2; a massless vector has 2 states, not 3
for sp,l in F.items():
    for k,J,a,b,n in l: W[k,J,a,b]+=dof[sp]*n
W={k:v for k,v in W.items() if v}                    # in the character a Goldstone boson and its vector are counted together, so this is the supertrace also where more vectors are massless
def mul(*fs):
    r={(0,0,0,0):1}
    for f in fs:
        s=Counter()
        for a,x in r.items():
            for b,y in f.items(): s[tuple(i+j for i,j in zip(a,b))]+=x*y
        r={k:v for k,v in s.items() if v}
    return r
def lin(*t):
    s=Counter()
    for c,f in t:
        for k,v in f.items(): s[k]+=c*v
    return {k:v for k,v in s.items() if v}
I={(0,0,0,0):1}; x={(0,1,0,0):1,(0,-1,0,0):1}; Y={(0,0,1,0):1,(0,0,-1,0):1}; Z={(0,0,0,1):1,(0,0,0,-1):1}; q=lambda n:{(n,0,0,0):1}
D=lin((1,x),(-1,Y)); br=lin((1,I),(1,mul(Z,Z)),(-2,mul(q(3),x,Z)),(1,mul(q(8),x,x)),(-1,q(8))); rep('W = (x-Y)^2 [1 + Z^2 - 2 q^3 x Z + q^8 (x^2-1)]',mul(D,D,br)==W)
R=lin((1,Z),(-1,mul(q(3),x))); geo=lin(*[(1,q(n)) for n in (0,2,4,6)]); rep('bracket = (Z - q^3 x)^2 + (1-q^2)(1+q^2+q^4+q^6-q^6 x^2)',lin((1,mul(R,R)),(1,mul(lin((1,I),(-1,q(2))),lin((1,geo),(-1,mul(q(6),x,x))))))==br)
def supertrace(k):
    T={}
    for (kp,J,a,b),v in W.items():
        l=padd(X((J,a,b)),P(_1=kp)); pw=one
        for _ in range(k): pw=pmul(pw,l)
        T=padd(T,pw,v)
    return T
for mode in ('family','y0'):
    set_mode(mode); rep('Str M^0 = Str M^2 = Str M^4 = Str M^6 = 0, '+('all y, rho, chi' if mode=='family' else 'y = 0 with rho, c, B'),all(supertrace(k)=={} for k in range(4)))
    if mode=='family': s8={k:v[0,0].real for k,v in supertrace(4).items()}; rep('Str M^8 = 3456 (y^4 - 2 y^2 + 5) at rho = 0',{k:v for k,v in s8.items() if k[3]==0}=={K(y=4):3456,K(y=2):-6912,K():17280})
set_mode('family')
# y = 0, rho = 0: M^2 = kappa + 4 q1^2
c=Counter()
for (kp,J,a,b),v in W.items(): c[kp+a*a]+=v
c={k:v for k,v in c.items() if v}; pol=lambda *l:{(n,0,0,0):v for n,v in l}
rep('y = rho = 0: H = 2 (1-q)^2 (3+2q+q^2) (5-8q^3+3q^8)',{(k,0,0,0):v for k,v in c.items()}==mul(pol((0,2)),pol((0,1),(1,-1)),pol((0,1),(1,-1)),pol((0,3),(1,2),(2,1)),pol((0,5),(3,-8),(8,3))))
at0={sp:Counter() for sp in F}
for sp,l in F.items():
    for k,J,a,b,n in l: at0[sp][k+a*a]+=n
# five dimensions, Table 18 in units m^2; 13 of the 20 massless scalars are Goldstone bosons of the 13 massive vectors, the 8 massless spin 1/2 fields are goldstini.
# circle: metric -> metric + vector + scalar, vector (massless or massive) -> vector + scalar, massless tensor -> vector + scalar, massive tensor -> vector, gravitino -> gravitino + spin 1/2
g5,v5,t5,f5,s5={1:4,3:4},{0:4,4:10,8:3},{0:2,4:8},{1:8,3:12,7:8,9:12},{0:7,4:10,8:6,12:6}
four={'3/2':Counter(g5),'1':Counter(v5)+Counter(t5)+Counter({0:1}),'1/2':Counter(f5)+Counter(g5),'0':Counter(s5)+Counter(v5)+Counter({0:3})}
rep('y = rho = 0: masses of the circle reduction of the five-dimensional vacuum M4',four['3/2']==at0['3/2'] and four['1']==at0['1']+Counter() and four['1/2']==at0['1/2'] and four['0']==at0['0']+Counter({0:4}))
def V1(y,rho,chi):
    s=0; C,S,cc,sn=math.cosh(rho),math.sinh(rho),math.cos(chi),math.sin(chi)
    for (kp,J,a,b),v in W.items():
        z=kp+(C*a-S*cc*J+y*S*sn*b)**2+(y*b)**2
        if z>1e-12: s+=v*z*z*math.log(z)
    return s
print('64 pi^2 V1 (floating point, unit: lightest gravitino mass at rho = 0), columns chi = 0, pi/4, pi/2')
for y in (0,1,2):
    for r in (0,1): print('  y = %g, rho = %g:'%(y,r),' '.join('%.1f'%V1(y,r,h) for h in (0,math.pi/4,math.pi/2)))
random.seed(1); m=max(V1(random.uniform(0,3),random.uniform(0,2.5),random.uniform(0,7)) for _ in range(2000)); print('  largest value at 2000 random points: %.1f'%m); ok.append(m<0)
print('%.1f s'%(time.time()-t0)); print('RESULT ALL CHECKS PASSED' if all(ok) else 'RESULT FAILED'); sys.exit(0 if all(ok) else 1)
