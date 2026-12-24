"""EXACT. Tori of rank three (Sections 9 to 13 of the paper). Usage: python3 rank_three.py [relations] [equations] [families]   (default: all parts)
relations: the linear relations between the charges of the gravitini that allow more components of the shifts than a torus of rank four, and the types of tori: 4 of rank three, 17 of rank two.
equations: every equation that Sections 10 to 12 take from the constraints is a linear combination of the components of (BC), (X), (S), (A.1). Test modulo the prime P: the shifts A and their
  conjugates are independent random numbers modulo P, the constraints and the equation are evaluated at more points than there are independent constraints, and the equation must lie in the span.
families: the shifts of Section 13 satisfy the constraints, V = 0, dV = 0, and M^2 = |q_S|^2, as identities of Laurent polynomials in all parameters; the coordinates of Section 11.4 for the family of Section 7.
Every part has controls that must fail."""
import sys,time,itertools as it; t0=time.time()
import numpy as np
from fractions import Fraction
ok=[]
def rep(name,good): ok.append(bool(good)); print('ok  ' if good else 'FAILED ',name)
parts=sys.argv[1:] or ['relations','equations','families']
sgn=lambda p:(-1)**sum(p[i]>p[j] for i in range(len(p)) for j in range(i+1,len(p)))
# ---------------------------------------------------------------- relations
def rref(rows):
    M=[[Fraction(x) for x in r] for r in rows]; r=0
    for c in range(4):
        q=next((i for i in range(r,len(M)) if M[i][c]!=0),None)
        if q is None: continue
        M[r],M[q]=M[q],M[r]; M[r]=[x/M[r][c] for x in M[r]]
        for i in range(len(M)):
            if i!=r and M[i][c]!=0: M[i]=[a-M[i][c]*b for a,b in zip(M[i],M[r])]
        r+=1
    return tuple(tuple(x) for x in M[:r])
def relations():
    e=lambda i:np.array([(1-2*(i%2))*(k==i//2) for k in range(4)]); V={}; nc=0           # index i = 0..7 is 1+,1-,2+,2-,...
    comp=[(i,j) for i in range(8) for j in range(i,8)]+[(i,)+t for i in range(8) for t in it.combinations(range(8),3)]
    for c in comp:
        v=e(c[0])+e(c[1]) if len(c)==2 else e(c[1])+e(c[2])+e(c[3])-e(c[0])
        if v.any(): g=np.gcd.reduce(v); w=max(tuple(int(x) for x in v//g),tuple(int(x) for x in -v//g)); V[w]=V.get(w,0)+1
    kind=lambda v:tuple(sorted(map(abs,v),reverse=True)); return sorted(V),{k:sum(kind(v)==k for v in V) for k in sorted({kind(v) for v in V})}
def types(V,k):
    G=[(p,s) for p in it.permutations(range(4)) for s in it.product((1,-1),repeat=4) if s[0]==1]; seen=set(); n=0
    for S in it.combinations(V,k):
        R=rref(S)
        if len(R)<k or R in seen: continue
        n+=1; seen|={rref([[r[p[j]]*s[j] for j in range(4)] for r in R]) for p,s in G}
    return n
if 'relations' in parts:
    V,K=relations(); print('relations by kind (absolute values of the coefficients):',K)
    rep('72 relations: 4 with one charge, 12 w_m = +-w_n, 8 vanishing sums, 48 of the form 2w_m = +-w_n+-w_q',K=={(1,0,0,0):4,(1,1,0,0):12,(1,1,1,1):8,(2,1,1,0):48})
    n1,n2=types(V,1),types(V,2); print('types of tori: rank three',n1,' rank two',n2); rep('4 types of rank three, 17 types of rank two',(n1,n2)==(4,17))
    W=[v for v in V if 0 in v]; rep('control: without the vanishing sums the numbers are different',(types(W,1),types(W,2))!=(4,17))
# ---------------------------------------------------------------- equations
P=1048573
class F:                                             # a number modulo P together with its complex conjugate
    __slots__=('v','w')
    def __init__(s,v,w): s.v,s.w=v,w
    def __add__(s,o): return F((s.v+o.v)%P,(s.w+o.w)%P) if isinstance(o,F) else s+const(o)
    __radd__=__add__
    def __neg__(s): return F(-s.v%P,-s.w%P)
    def __sub__(s,o): return s+(-o)
    def __rsub__(s,o): return (-s)+o
    def __mul__(s,o):
        if isinstance(o,F): return F(s.v*o.v%P,s.w*o.w%P)
        o=Fraction(o); k=o.numerator*pow(o.denominator,-1,P)%P; return F(s.v*k%P,s.w*k%P)
    __rmul__=__mul__
    @property
    def c(s): return F(s.w,s.v)
def const(k): k=Fraction(k); k=k.numerator*pow(k.denominator,-1,P)%P; return F(np.full(NP,k,dtype=np.int64),np.full(NP,k,dtype=np.int64))
Re=lambda x:(x+x.c)*Fraction(1,2); Im=lambda x:(x-x.c)*Fraction(1,2); ab=lambda x:x*x.c         # Im is i times the imaginary part
def Sum(l): l=list(l); r=l[0]; [r:=r+x for x in l[1:]]; return r
rng=np.random.default_rng(20261224); rnd=lambda:F(rng.integers(1,P,NP),rng.integers(1,P,NP))
def real(): x=rng.integers(1,P,NP); return F(x,x)
mm=lambda a,b:np.rint(np.matmul(a.astype(float),b.astype(float))).astype(np.int64)%P                    # all sums stay below 2^53
def tensors(comp1,comp2):
    """comp1 {(i,j): F} for A^{ij}, comp2 {(i,j,k,l): F} for A_i^{jkl}, j<k<l"""
    S,Sb=[np.zeros((NP,8,8),np.int64) for _ in range(2)]; A,Ab=[np.zeros((NP,8,8,8,8),np.int64) for _ in range(2)]
    for (i,j),x in comp1.items():
        for a,b in {(i,j),(j,i)}: S[:,a,b]=x.v; Sb[:,a,b]=x.w
    for (i,*t),x in comp2.items():
        for q in it.permutations(range(3)): A[(slice(None),i)+tuple(t[k] for k in q)]=sgn(q)*x.v%P; Ab[(slice(None),i)+tuple(t[k] for k in q)]=sgn(q)*x.w%P
    return S,Sb,A,Ab
def constraints(S,Sb,A,Ab,eta,wt):
    """columns: all neutral components of B-9h, C-h-tau, (X), (S), (A.1)"""
    n=S.shape[0]; out=[]; tr=lambda x:np.trace(x,axis1=1,axis2=2)%P; I8=np.eye(8,dtype=np.int64); zero=lambda *l:not np.any(l[0])
    h=2*mm(Sb,S.transpose(0,2,1))%P; tau=tr(h)[:,None,None]*I8%P; a512=A.reshape(n,8,512); b512=Ab.reshape(n,8,512); B=mm(a512,b512.transpose(0,2,1))                    # h_i^l, B_i^l
    M1=Ab.transpose(0,2,1,3,4).reshape(n,8,512); M2=A.transpose(0,2,1,3,4).reshape(n,8,512); C=mm(M1,M2.transpose(0,2,1)); aa=tr(B)
    nb=[(i,l) for i in range(8) for l in range(8) if not (wt[i]-wt[l]).any()]; out+=[(B-9*h)[:,i,l]%P for i,l in nb]+[(C-h-tau)[:,i,l]%P for i,l in nb]
    E=mm(A.reshape(n,64,64),Ab.reshape(n,64,64).transpose(0,2,1)).reshape(n,8,8,8,8)                                                                                # E[i,k,l,j] = A_i^{kab} Abar^l_{jab}
    e4=lambda i,j,k,l:E[:,i,k,l,j]; Wt=lambda i,j,k,l:-(e4(i,j,k,l)-e4(j,i,k,l)-e4(i,j,l,k)+e4(j,i,l,k)); inv=lambda k:pow(k,-1,P); T3=list(it.combinations(range(8),3)); w3={t:wt[list(t)].sum(0) for t in T3}
    for p_ in T3:
        for q_ in T3:
            if (w3[p_]-w3[q_]).any(): continue
            x=(Ab[:,:,p_[0],p_[1],p_[2]]*A[:,:,q_[0],q_[1],q_[2]]).sum(1)%P
            for c in range(3):
                for d in range(3):
                    s=(-1)**(c+d); pc=[p_[k] for k in range(3) if k!=c]; qd=[q_[k] for k in range(3) if k!=d]; x=x-s*((A[:,p_[c],qd[0],qd[1],:]*Ab[:,q_[d],pc[0],pc[1],:]).sum(1)%P)
                    if p_[c]==q_[d]: x=x+s*inv(4)*(Wt(pc[0],pc[1],qd[0],qd[1])%P)
                    if pc==qd: x=x-s*inv(2)*C[:,p_[c],q_[d]]
            if p_==q_: x=x+inv(6)*aa
            out.append(x%P)
    for t in T3:
        g=[x for x in range(8) if x not in t]
        for j in range(8):
            if (wt[j]+w3[t]).any(): continue
            x=np.zeros(n,np.int64)
            for u in it.combinations(g,2): v=[y for y in g if y not in u]; x=(x+12*sgn(t+u+tuple(v))*((A[:,j,:,u[0],u[1]]*A[:,:,v[0],v[1],v[2]]).sum(1)%P))%P
            out.append((eta*x+24*((Sb[:,j,:]*Ab[:,:,t[0],t[1],t[2]]).sum(1)%P))%P)
    X1=mm(Ab.reshape(n,512,8),S.transpose(0,2,1)).reshape(n,8,8,8,8); X2=mm(A.reshape(n,512,8),Sb.transpose(0,2,1)).reshape(n,8,8,8,8); G=mm(Sb,S.transpose(0,2,1))   # X1[k,l,n,m] = Abar^k_{lni} A^{mi}, X2[n,m,k,l] = A_n^{mki} A_{li}
    for k,m,l,q in it.product(range(8),repeat=4):
        if k<m and (wt[k]+wt[m]-wt[l]-wt[q]).any()==False and l!=q:
            x=E[:,q,m,k,l]-E[:,l,k,m,q]-2*(X1[:,k,l,q,m]+X1[:,m,l,q,k])-2*(X2[:,q,m,k,l]+X2[:,l,m,k,q]); x=x-2*(l==m)*G[:,q,k]+2*(q==k)*G[:,l,m]; out.append(x%P)
    return out
def span(cols):
    M=np.array(cols); M=M[M.any(1)]; k=M.shape[0]; R=rng.integers(0,P,(NP,k)) if k>NP else None; M=M if R is None else mm(R,M); piv=[]; r=0
    for c in range(NP):
        nz=np.nonzero(M[r:,c])[0]
        if not len(nz): continue
        q=r+nz[0]; M[[r,q]]=M[[q,r]]; M[r]=M[r]*pow(int(M[r,c]),-1,P)%P; f=M[:,c].copy(); f[r]=0; i=np.nonzero(f)[0]; M[i]=(M[i]-f[i,None]*M[r])%P; piv.append(c); r+=1
        if r==len(M): break
    return M[:r],piv
def inside(B,x): M,piv=B; v=x-mm(x[piv][None],M)[0]; return not (v%P).any()
def test(title,comp1,comp2,wt,eqs,bad,eta):
    T=tensors(comp1,comp2); tr_=max(int(np.abs(np.einsum('piikl->pkl',x)%P).max()) for x in T[2:]); cols=constraints(*T,eta.v,wt)+constraints(T[1],T[0],T[3],T[2],eta.w,-wt); B=span(cols)
    rep('%s: trace condition; %d independent constraints, %d points'%(title,len(B[1]),NP),tr_==0 and len(B[1])<NP-20)
    for name,l in eqs.items(): l=[x for x in l]; rep('   (%s) %d equations in the span'%(name,len(l)),all(inside(B,x.v) for x in l))
    rep('   control: %d wrong equations are not in the span'%len(bad),not any(inside(B,x.v) for x in bad)); return B
EPS=((0,1),(-1,0)); R2=(0,1)
mat=lambda f:[[f(a,b) for b in R2] for a in R2]; mul=lambda X,Y:mat(lambda a,b:X[a][0]*Y[0][b]+X[a][1]*Y[1][b]); add=lambda X,Y,k=1:mat(lambda a,b:X[a][b]+k*Y[a][b]); sc=lambda x,Y:mat(lambda a,b:x*Y[a][b])
cc=lambda X:mat(lambda a,b:X[a][b].c); dg=lambda X:mat(lambda a,b:X[b][a].c); hat=lambda X:[[X[1][1],-X[1][0]],[-X[0][1],X[0][0]]]; tra=lambda X:X[0][0]+X[1][1]; det=lambda X:X[0][0]*X[1][1]-X[0][1]*X[1][0]
br=lambda X,Y:Sum(X[a][b]*hat(Y)[a][b] for a in R2 for b in R2); nrm=lambda X:tra(mul(dg(X),X)); one=lambda x:[[x,x*0],[x*0,x]]; flat=lambda X:[X[a][b] for a in R2 for b in R2]
ix=lambda m,s:2*m+(s<0); S2=(1,-1)
def put(d,i,t,x): k=tuple(sorted(t)); d[(i,)+k]=x*sgn(t)
def others(m,n): return [x for x in range(4) if x not in (m,n)]
if 'equations' in parts:
    # ----- type S: w1+w2+w3+w4 = 0
    NP=470; wS=np.array([s*np.array(q) for q in ((1,0,0),(0,1,0),(0,0,1),(-1,-1,-1)) for s in S2])
    def typeS(special):
        al={(m,s,n):rnd() for m in range(4) for s in S2 for n in range(4) if n!=m}; mu=[real() if special else rnd() for _ in range(4)]; D={(m,s):rnd() for m in range(4) for s in S2}
        if special:
            for m in range(4):
                D[m,-1]=D[m,1]
                for n in range(4):
                    if n!=m: al[m,-1,n]=-al[m,1,n]
        else:
            for n in range(4): m0=(n+1)%4; al[m0,1,n]=-Sum(al[m,s,n] for m in range(4) for s in S2 if m!=n and (m,s)!=(m0,1))
        c1={(2*m,2*m+1):mu[m] for m in range(4)}; c2={}
        for (m,s,n),x in al.items(): put(c2,ix(m,s),(ix(m,s),2*n,2*n+1),x)
        for (m,s),x in D.items(): put(c2,ix(m,s),tuple(ix(q,-s) for q in range(4) if q!=m),x*(-1)**(m+1))
        return al,mu,D,c1,c2
    a,mu,D,c1,c2=typeS(False); eta=F(rng.integers(1,P,NP),None); eta.w=np.array([pow(int(x),-1,P) for x in eta.v],dtype=np.int64); prs=[(m,n) for m in range(4) for n in range(4) if m!=n]
    sg={(m,n):a[m,1,n]+a[m,-1,n] for m,n in prs}; p={(m,n):a[m,1,n]-a[m,-1,n] for m,n in prs}; pi={(m,n):p[m,n]*Fraction(1,2)+mu[n] for m,n in prs}; Y=lambda n,k:D[n,-1]*D[k,-1].c-D[n,1]*D[k,1].c
    X_=lambda m,n:D[m,1]*D[n,-1]-D[m,-1]*D[n,1]; W_=lambda m,n:D[m,1]*D[n,-1]+D[m,-1]*D[n,1]; eq={}
    eq['R1']=[Sum(ab(p[m,n])+ab(sg[m,n]) for n in range(4) if n!=m)*Fraction(1,2)+ab(D[m,1])+ab(D[m,-1])-6*ab(mu[m]) for m in range(4)]+[Re(Sum(p[m,n]*sg[m,n].c for n in range(4) if n!=m))-ab(D[m,-1])+ab(D[m,1]) for m in range(4)]
    eq['R2']=[sg[n,k]*p[m,n].c+p[m,k]*sg[k,n].c-Y(n,k) for n,k in prs for m in others(n,k)]
    eq['R3']=[sg[m,n]*sg[m,k].c-sg[q,n]*sg[q,k].c for n,k in prs for m,q in [others(n,k)]]
    eq['R4']=[ab(sg[m,n])+ab(sg[n,m])-ab(sg[r,l])-ab(sg[l,r]) for m,n in prs for r,l in [others(m,n)]]
    e1=lambda m,n,r,l:X_(m,n)*eta-eta*(p[m,r]*sg[n,l]+p[m,l]*sg[n,r])-2*mu[m].c*sg[m,n].c
    eq['R5']=[e1(m,n,*others(m,n)) for m,n in prs]
    eq['R6']=[eta*(sg[m,r]*sg[m,l]+p[m,r]*p[m,l]+sg[m,r]*sg[r,l]+sg[m,l]*sg[l,r]+W_(m,n))+2*mu[m].c*p[m,n].c for m,n in prs for r,l in [others(m,n)]]
    eq['R7']=[sg[n,m]*pi[m,n].c-sg[m,n].c*pi[n,m] for m,n in prs]
    t8=lambda m,n,s,t:ab(a[m,s,n]+t*mu[n])-ab(a[n,t,m]+s*mu[m])+(ab(D[m,s])-ab(D[n,-s]) if t==-s else const(0)); eq['R8']=[t8(m,n,s,t) for m,n in prs for s in S2 for t in S2]
    eq['R9']=[Im(Sum(a[m,1,n]*a[m,-1,n].c for n in range(4) if n!=m)) for m in range(4)]+[Im(Sum(a[m,s,r]*a[n,t,r].c for r in others(m,n)))+s*Im(mu[m].c*a[n,t,m])-t*Im(mu[n].c*a[m,s,n]) for m,n in prs for s in S2 for t in S2]
    bad=[sg[0,1]*p[2,0].c+p[2,1]*sg[1,0].c+Y(0,1),t8(0,1,1,-1)-ab(D[0,1])+ab(D[1,-1]),X_(0,1)*eta+eta*(p[0,2]*sg[1,3]+p[0,3]*sg[1,2])-2*mu[0].c*sg[0,1].c]; test('type S, general point',c1,c2,wS,eq,bad,eta)
    a,mu,D,c1,c2=typeS(True); z={(m,n):a[m,1,n] for m,n in prs}; d=[ab(D[m,1]) for m in range(4)]; D=[D[m,1] for m in range(4)]; y={k:ab(v) for k,v in z.items()}; x=lambda m,n:mu[m]*mu[m]+mu[n]*mu[n]-y[m,n]-y[n,m]; u=[Sum(z[j,m] for j in range(4) if j!=m) for m in range(4)]; q4=Fraction(1,4); eq={}
    eq['T1']=[eta*(z[m,r]*z[m,l]+D[m]*D[n]*Fraction(1,2))+mu[m]*z[m,n].c for m,n in prs for r,l in [others(m,n)]]
    eq['T2']=[eta*(D[m]*u[m]+Sum(z[m,n]*D[n] for n in range(4) if n!=m))+2*mu[m]*D[m].c for m in range(4)]
    eq['T3']=[y[m,n]-mu[m]*mu[m]+x(m,n)*Fraction(1,2)-(d[n]-d[m])*q4 for m,n in prs]; eq['T4']=[Sum(y[m,n] for n in range(4) if n!=m)+d[m]-3*mu[m]*mu[m] for m in range(4)]
    eq['T5']=[Re(z[m,l]*z[n,l].c-z[m,r]*z[n,r].c)-(d[l]-d[r])*q4 for m,n in prs for l,r in [others(m,n)]]; eq['T6']=[Re(mu[n]*z[m,n]-mu[m]*z[n,m])-(d[m]-d[n])*q4 for m,n in prs]
    eq['T7']=[D[m]*(z[m,n]+u[n]).c-D[n]*(z[n,m]+u[m]).c-D[r].c*(z[m,q]-z[n,q])-D[q].c*(z[m,r]-z[n,r]) for m,n in prs for q,r in [others(m,n)]]
    eq['T8']=[z[m,q]*D[r].c-z[n,r]*D[q].c+D[m]*z[r,n].c-D[n]*z[q,m].c+mu[r]*D[q].c-mu[q]*D[r].c+mu[m]*D[n]-mu[n]*D[m] for q,r in prs for m,n in (others(q,r),others(q,r)[::-1])]
    bad=[y[0,1]-mu[0]*mu[0]+x(0,1)*Fraction(1,2)+(d[1]-d[0])*q4,eta*(z[0,2]*z[0,3]-D[0]*D[1]*Fraction(1,2))+mu[0]*z[0,1].c]; test('type S, sigma = 0, D+ = D-',c1,c2,wS,eq,bad,eta)
    # ----- type Z: w4 = 0
    wZ=np.array([s*np.array(q) for q in ((1,0,0),(0,1,0),(0,0,1),(0,0,0)) for s in S2]); N3=(0,1,2)
    def typeZ(special):
        al={(m,s,n):rnd() for m in N3 for s in S2 for n in range(4) if n!=m}; mu=[real() for _ in N3]; N=[mat(lambda i,j:rnd()) for _ in N3]                                       # N[n][v][v'] = conj A_v^{v' n+n-}
        if special:
            for (m,s,n) in al:
                if s<0: al[m,s,n]=-al[m,1,n]
            for n in N3: N[n][1][1]=-N[n][0][0]
        else:
            for n in range(4): m0=(n+1)%3; al[m0,1,n]=-Sum([al[m,s,n] for m in N3 for s in S2 if m!=n and (m,s)!=(m0,1)]+([tra(N[n]).c] if n<3 else []))
        A4=[[rnd(),rnd()],[None,rnd()]]; c1={(2*m,2*m+1):mu[m] for m in N3}; c1.update({(6,6):A4[0][0],(6,7):A4[0][1],(7,7):A4[1][1]}); c2={}
        for (m,s,n),x in al.items(): put(c2,ix(m,s),(ix(m,s),2*n,2*n+1),x)
        for n in N3:
            for i in R2:
                for j in R2: put(c2,6+i,(6+j,2*n,2*n+1),N[n][i][j].c)
        A4[1][0]=A4[0][1]; return al,mu,N,A4,c1,c2
    a,mu,N,A4,c1,c2=typeZ(False); pr=[(m,n) for m in N3 for n in range(4) if m!=n]; sg={(m,n):a[m,1,n]+a[m,-1,n] for m,n in pr}; sg.update({(3,n):tra(N[n]).c for n in N3}); p={(m,n):a[m,1,n]-a[m,-1,n] for m,n in pr}; eq={}
    eq['Z1']=[Sum(ab(p[m,n])+ab(sg[m,n]) for n in range(4) if n!=m)-12*mu[m]*mu[m] for m in N3]
    eq['Z2']=[sg[n,k]*p[m,n].c+p[m,k]*sg[k,n].c for n,k in prs for m in others(n,k) if m<3]+[sg[n,k]*sg[k,n].c+sg[n,k]*sg[m,n].c+sg[m,k]*sg[k,n].c for n,k in prs for m in others(n,k)]
    eq['Z3']=[ab(sg[m,n])+ab(sg[n,m])-ab(sg[r,l])-ab(sg[l,r]) for m,n in prs for r,l in [others(m,n)]]; eq['Z4']=[eta*(p[m,r]*sg[n,l]+p[m,l]*sg[n,r])+2*mu[m]*sg[m,n].c for m,n in pr for r,l in [others(m,n)]]
    pi=lambda m,n:p[m,n]*Fraction(1,2)+mu[n]; eq['Z5']=[sg[n,m]*pi(m,n).c-sg[m,n].c*pi(n,m) for m,n in pr if n<3]+[ab(a[m,s,n]+s*mu[n])-ab(a[n,s,m]+s*mu[m]) for m,n in pr if n<3 for s in S2]
    test('type Z, general point',c1,c2,wZ,eq,[sg[0,1]*p[2,0].c-p[2,1]*sg[1,0].c,ab(a[0,1,1]+mu[1])-ab(a[1,1,0]-mu[0])],eta)
    a,mu,N,A4,c1,c2=typeZ(True); z={(m,n):a[m,1,n] for m,n in pr}; x=lambda m,n:mu[m]*mu[m]+mu[n]*mu[n]-ab(z[m,n])-ab(z[n,m]); hV=sc(const(2),mul(A4,dg(A4))); P_=[add(add(one(mu[m]*mu[m]-ab(z[m,3])),hV,Fraction(1,2)),mul(N[m],dg(N[m])),-1) for m in N3]; eq={}
    eq['Z6']=[e for m,q in ((0,1),(0,2),(1,2)) for e in flat(add(add(P_[m],P_[q]),one(x(m,q))))]+[x(0,1)+x(0,2)+x(1,2)]; eq['Z7']=[tra(P_[m])-4*(mu[m]*mu[m]-ab(z[m,3])) for m in N3]
    eq['Z8']=[e for n in N3 for k in N3 if n!=k for e in flat(add(mul(dg(N[n]),N[k]),mul(N[k],dg(N[n])),-1))]; test('type Z, sigma = 0',c1,c2,wZ,eq,[tra(P_[0])-2*(mu[0]*mu[0]-ab(z[0,3]))]+flat(add(mul(N[0],N[1]),mul(N[1],N[0]),-1))[1:2],eta)
    # ----- type E: w3 = w4
    NP=690; wE=np.array([s*np.array(q) for q in ((1,0,0),(0,1,0),(0,0,1),(0,0,1)) for s in S2]); eta=F(rng.integers(1,P,NP),None); eta.w=np.array([pow(int(x),-1,P) for x in eta.v],dtype=np.int64); Va,Ua=(4,6),(5,7)
    def typeE(level):                              # 0 general, 1 sigma = 0 and Lambda_2 = -Lambda_1, 2 sigma = Lambda = 0
        sig=[rnd()*(level==0) for _ in R2]; z=[rnd() for _ in R2]; Z=[mat(lambda i,j:rnd()) for _ in R2]; L=[mat(lambda i,j:rnd()*(level<2)) for _ in R2]; mu=[real() for _ in R2]; D=mat(lambda i,j:rnd()); K,Kp=[mat(lambda i,j:rnd()) for _ in R2]
        if level==1: L[1]=sc(const(-1),L[0])
        N,M=[[mat(lambda i,j:rnd()) for _ in R2] for _ in R2]
        for n in R2: M[n][1][1]=tra(N[n])+sig[1-n].c-M[n][0][0]                                              # tr N_n - tr M_n = -conj sigma_mn
        J=[Sum(EPS[c][a_]*K[a_][r] for a_ in R2 if a_!=c) for c in R2 for r in R2]                           # placeholder, the trace condition for the pairs (a,r) is solved for K'
        c1={(0,1):mu[0],(2,3):mu[1]}; c1.update({(min(Va[i],Ua[j]),max(Va[i],Ua[j])):D[i][j] for i in R2 for j in R2}); c2={}
        for m in R2:
            for s in S2:
                i=ix(m,s); put(c2,i,(i,2*(1-m),3-2*m),sig[m]*Fraction(1,2)+s*z[m])
                for b in R2:
                    for r in R2: put(c2,i,(i,Va[b],Ua[r]),L[m][b][r]*Fraction(1,2)+s*Z[m][b][r])
            for b in R2:
                for b2 in R2: put(c2,Va[b],(Va[b2],2*m,2*m+1),N[m][b][b2].c); put(c2,Ua[b],(Ua[b2],2*m,2*m+1),-M[m][b2][b].c)
        for b in R2:
            for r in R2: put(c2,Va[b],(4,6,Ua[r]),K[b][r])
        # traces over i of A_i^{i a r}: Lambda_1+Lambda_2 + A_c^{c a r} + A_u^{u a r} = 0
        for b in R2:
            for r in R2:
                cV=1-b; t=L[0][b][r]+L[1][b][r]+K[cV][r]*sgn((Va[cV],Va[b])); uU=1-r                         # A_{c}^{c a r} = K[c][r] sgn(c,a)
                x=-t; put(c2,Ua[uU],(Ua[uU],Va[b],Ua[r]),x)
        return dict(sig=sig,z=z,Z=Z,L=L,mu=mu,D=D,K=K,N=N,M=M),c1,c2
    def adn(q,n,Y): return add(mul(q['N'][n],Y),mul(Y,q['M'][n]),-1)
    q,c1,c2=typeE(0); sig,z,Z,L,mu,D,N,M=[q[k] for k in ('sig','z','Z','L','mu','D','N','M')]; Lp=add(L[0],L[1]); eq={}; al={(m,s):sig[m]*Fraction(1,2)+s*z[m] for m in R2 for s in S2}
    eq['E1']=[e for m in R2 for n in [1-m] for e in flat(add(adn(q,n,Lp),sc(sig[m].c,L[n])))+flat(add(adn(q,n,Z[m]),sc(z[m].c,L[n])))]
    eq['E2']=[e for m in R2 for e in flat(add(adn(q,m,Z[m]),sc(mu[m],L[m]),-1))+flat(add(adn(q,m,D),add(mul(N[m],L[m]),mul(L[m],M[m])),-Fraction(1,2)))]
    def e3(m,s): l=add(sc(const(Fraction(1,2)),L[m]),sc(const(s),Z[m])); a_=add(l,D); b_=add(N[m],one(s*mu[m])); c_=add(l,D,-1); d_=add(M[m],one(-s*mu[m])); return flat(add(mul(a_,dg(a_)),mul(b_,dg(b_)),-1))+flat(add(mul(dg(c_),c_),mul(dg(d_),d_),-1))
    eq['E3']=[e for m in R2 for s in S2 for e in e3(m,s)]; eq['E4']=[ab(z[m])+ab(sig[m])*Fraction(1,4)+nrm(Z[m])+nrm(L[m])*Fraction(1,4)-3*mu[m]*mu[m] for m in R2]+[Re(z[m]*sig[m].c+tra(mul(dg(L[m]),Z[m]))) for m in R2]
    eq['E5']=[eta*br(Z[m],L[1-m])+mu[m]*sig[m].c for m in R2]+[eta*(4*det(Z[m])-det(L[m])-br(L[m],L[1-m]))+4*mu[m]*z[m].c for m in R2]
    Aop=lambda n,Y:cc(adn(q,n,cc(Y))); eq['E6']=[e for m in R2 for e in flat(add(sc(eta,add(sc(z[m],hat(Lp)),Aop(1-m,hat(Z[m])),-1)),sc(mu[m],cc(L[m])),-1))+flat(add(sc(eta,add(add(sc(sig[m],hat(L[1-m])),sc(4*z[m],hat(Z[m]))),Aop(1-m,hat(L[m])),-1)),sc(4*mu[m],cc(Z[m]))))]
    eq['E7']=[sig[1]*(z[0]+mu[1]).c-sig[0].c*(z[1]+mu[0])]+[ab(al[0,s]+t*mu[1])-ab(al[1,t]+s*mu[0]) for s in S2 for t in S2]+[nrm(Lp)-ab(sig[0])-ab(sig[1])]
    test('type E, general point',c1,c2,wE,eq,flat(add(adn(q,1,Lp),sc(sig[0].c,L[1]),-1))[:1]+[eta*(4*det(Z[0])+det(L[0])-br(L[0],L[1]))+4*mu[0]*z[0].c],eta)
    q,c1,c2=typeE(1); N,M,L=q['N'],q['M'],q['L']; com=lambda X,Y:add(mul(X,Y),mul(Y,X),-1); g_=add(add(com(dg(N[0]),N[0]),com(dg(N[1]),N[1])),add(one(nrm(L[0])),mul(L[0],dg(L[0])),-2),-1)
    eq={'E8':flat(com(dg(N[0]),N[1]))+flat(com(dg(M[0]),M[1]))+flat(g_)}; test('type E, sigma = 0, Lambda_2 = -Lambda_1',c1,c2,wE,eq,flat(add(g_,one(nrm(L[0]))))[:1],eta)
    q,c1,c2=typeE(2); z,Z,mu,D,N,M,K=[q[k] for k in ('z','Z','mu','D','N','M','K')]; epsT=[[const(EPS[j][i]) for j in R2] for i in R2]; Qm=[cc(mul(mul(K,dg(Z[m])),epsT)) for m in R2]; H=lambda X:sc(const(Fraction(1,2)),add(X,dg(X))); AH=lambda X:sc(const(Fraction(1,2)),add(X,dg(X),-1))
    eq={'E9':[e for n in R2 for e in flat(com(dg(N[n]),N[n]))+flat(com(dg(M[n]),M[n]))],'E10':[e for m in R2 for e in flat(add(H(Qm[m]),H(sc(z[m],N[1-m])),-1))+flat(add(add(AH(Qm[m]),AH(sc(z[m],N[1-m]))),add(AH(mul(Z[m],dg(D))),sc(mu[m],AH(N[m]))),-1))]}
    test('type E, sigma = Lambda = 0',c1,c2,wE,eq,flat(add(H(Qm[0]),H(sc(z[0],N[1]))))[:1],eta)
# ---------------------------------------------------------------- families
if 'families' in parts:
    import polyfam as pf
    from e7lib import build,theta,linear_defect,variation,vec,METRIC,I3,full,P2,sgn as sg2
    def lay(A,B,f=1):
        o=dict(A)
        for k,v in B.items(): o[k]=o[k]+f*v if k in o else f*v
        return {k:v for k,v in o.items() if np.any(v)}
    def times(A,B,op=np.multiply):
        o={}
        for k,a in A.items():
            for l,b in B.items(): q=tuple(i+j for i,j in zip(k,l)); w=op(a,b); o[q]=o[q]+w if q in o else w
        return {k:v for k,v in o.items() if np.any(v)}
    bar=lambda k:k[:3]+tuple(-i for i in k[3:]); conj=lambda A:{bar(k):v.conj() for k,v in A.items()}; tp=lambda A:{k:v.T for k,v in A.items()}; neg=lambda A:{k:-v for k,v in A.items()}
    mono=lambda c,**e:{tuple(e.get(n,0) for n in ('m1','m2','m3','t','x','a')):np.array(complex(c))}                  # t = e^{i f1}, x = e^{i(f1+f2)/4}, a = e^{i alpha}, alpha = angle between n1 and n2
    def tot(*l):
        o={}
        for q in l: o=lay(o,q)
        return o
    c1=tot(mono(.5,t=1),mono(.5,t=-1)); s1=tot(mono(-.5j,t=1),mono(.5j,t=-1)); c2=tot(mono(.5,x=4,t=-1),mono(.5,x=-4,t=1)); s2=tot(mono(-.5j,x=4,t=-1),mono(.5j,x=-4,t=1)); ca=tot(mono(.5,a=1),mono(.5,a=-1)); sa=tot(mono(-.5j,a=1),mono(.5j,a=-1)); I_=mono(1j); MU=[mono(1,m1=1),mono(1,m2=1),mono(1,m3=1),mono(1,m3=1)]
    def shifts(power):                                 # common phase x^power of all shifts
        A1,A2={},{}; V,U=(4,6),(5,7); X=mono(1,x=power)
        def acc(D,sh,i,q):
            for k,v in times(q,X).items(): D.setdefault(k,np.zeros(sh,complex))[i]+=v
        def pt(i,t,q): acc(A2,(8,56),(i,I3[tuple(sorted(t))]),{k:sg2(t)*v for k,v in q.items()})
        for m in range(4): acc(A1,(8,8),(2*m,2*m+1),MU[m]); acc(A1,(8,8),(2*m+1,2*m),MU[m])
        om=[[[tot(c1,times(I_,s1)),{}],[{},tot(c1,neg(times(I_,s1)))]],[[tot(c2,times(I_,times(s2,ca))),times(I_,times(s2,sa))],[times(I_,times(s2,sa)),tot(c2,neg(times(I_,times(s2,ca))))]]]
        for m in (0,1):
            for s in (1,-1):
                i=2*m+(s<0); pt(i,(i,2*(1-m),3-2*m),{k:-s*v for k,v in times(MU[m],mono(1,x=-4)).items()})
                for a in (0,1):
                    for r in (0,1): pt(i,(i,V[a],U[r]),{k:s*v for k,v in times(MU[m],om[m][a][r]).items()})
        nub=[mono(1,m3=1,t=-1),mono(1,m3=1,x=-4,t=1)]
        for n in (0,1):
            for a in (0,1): pt(V[a],(V[a],2*n,2*n+1),nub[n]); pt(U[a],(U[a],2*n,2*n+1),neg(nub[n]))
        for i,t,f in ((4,(4,6,7),-1),(5,(5,6,7),1),(6,(6,4,5),-1),(7,(7,4,5),1)): pt(i,t,{k:f*v for k,v in mono(1,m3=1).items()})
        return A1,A2
    def theory(A1,A2):
        ks=sorted(set(A1)|set(A2)); g1=lambda k:A1.get(k,np.zeros((8,8),complex)); g2=lambda k:A2.get(k,np.zeros((8,56),complex)); T={k:build(g1(k),g2(k)) for k in ks}; hi,lo,d={},{},{}
        for k,(L,up,low) in T.items():
            hi=lay(hi,{k:np.concatenate([L.reshape(28,64),0*up],1)}); hi=lay(hi,{bar(k):np.concatenate([0*L.reshape(28,64),up],1)}); lo=lay(lo,{bar(k):np.concatenate([-np.swapaxes(L.conj(),1,2).reshape(28,64),0*low],1)}); lo=lay(lo,{k:np.concatenate([0*L.reshape(28,64),low.conj()],1)})
        C=times(tp(lo),hi,np.matmul); f={k:vec(g1(k),g2(k)) for k in ks}; fine=True
        for k,t in T.items(): w=vec(*variation(t)); r=np.round(w*336)/336; fine=fine and abs(w-r).max()<1e-10; d=lay(d,{bar(k):r})
        g=times({k:v*METRIC for k,v in conj(d).items()},tp(f),np.matmul); g=lay(g,conj(g)); small=lambda A:all(abs(v).max()<1e-11 for v in A.values())
        return max(linear_defect(t) for t in T.values())==0,len(C)>0 and small(lay(C,tp(C),-1)),small(times({k:v*METRIC for k,v in conj(f).items()},tp(f),np.matmul)),fine and small(g)
    r=theory(*shifts(1)); [rep('family of Section 13, all q1, q2, q3 and both signs: '+n,x) for n,x in zip(('linear constraint','quadratic constraint','V = 0','dV = 0, 70 components'),r)]
    r=theory(*shifts(-1)); rep('control: with the opposite common phase the quadratic constraint and dV = 0 fail',r[0] and not r[1] and not r[3])
    st={n:list(it.combinations(range(8),n)) for n in range(5)}
    def lift(T,n,k):
        B=np.zeros((len(st[k]),len(st[n-k]),len(st[n])))
        for j,s in enumerate(st[n]):
            for q in it.combinations(s,k): rest=tuple(x for x in s if x not in q); B[st[k].index(q),st[n-k].index(rest),j]=sg2(q+rest)
        a,b,c=B.shape; return np.einsum('pbi,pbj->ij',B,(T@B.reshape(a,b*c)).reshape(a,b,c),optimize=True)
    A1,A2=shifts(1); Ft={k:full(v) for k,v in A2.items()}; h={k:2*v for k,v in times(conj(A1),tp(A1),np.matmul).items()}; E=times(Ft,conj(Ft),lambda a,b:np.einsum('ikab,ljab->ijkl',a,b,optimize=True)); p,q=np.array(P2).T
    Wm={k:-(e-e.transpose(1,0,2,3)-e.transpose(0,1,3,2)+e.transpose(1,0,3,2))[p,q][:,p,q] for k,e in E.items()}; Q=[[times(MU[0],c1),times(MU[0],s1),{}],[times(MU[1],c2),times(MU[1],times(s2,ca)),times(MU[1],times(s2,sa))],[neg(MU[2]),{},{}]]
    ch=np.array([(1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1),(0,0,1),(0,0,-1)])
    for n in range(1,5):
        M={k:(n+1)/2*lift(v,n,1) for k,v in h.items()}; M=lay(M,{k:-.5*lift(w,n,2) for k,w in Wm.items()}) if n>1 else M; c=[tuple(int(x) for x in ch[list(s)].sum(0)) for s in st[n]]
        for s in set(c):
            o={}
            for j in range(3): l=tot(*[{k:s[i]*v for k,v in Q[i][j].items()} for i in range(3)]); o=lay(o,times(l,l))
            M=lay(M,{k:-2*v*np.diag([float(x==s) for x in c]) for k,v in o.items()})
        rep('   M^2 = |q_S|^2 on all %d states with %d indices'%(len(st[n]),n),all(abs(v).max()<1e-11 for v in M.values()))
    PP,pm,pa=pf.P,pf.pmul,pf.padd; pf.set_mode('family'); i=1j; eqp=lambda A,B:pa(A,B,-1)=={}
    mu1,mu2,mu2b=PP(S=1,Cc=-1,s=-i),PP(S=1,Cc=1,s=-i),PP(S=1,Cc=1,s=i); w=PP(_1=1,Ss=i); wb=PP(_1=1,Ss=-i)
    rep('Section 11.4: mu_1 mu_2 = -(1+iT)^2, |mu_1| = C-X, |mu_2| = C+X',eqp(pm(mu1,mu2),pa({},pm(w,w),-1)) and eqp(pm(mu1,PP(S=1,Cc=-1,s=i)),pm(PP(C=1,Sc=-1),PP(C=1,Sc=-1))) and eqp(pm(mu2,mu2b),pm(PP(C=1,Sc=1),PP(C=1,Sc=1))))
    lhs=pm(pm(wb,PP(C=1,Sc=1)),PP(s=i,yc=i,Cc=1,yCs=-1)); rhs=lambda f:pm(pa(PP(C=1,SScs=-i),pm(PP(y=f*i),PP(_1=1,SSss=1))),mu2b); rep('Section 11.4: (1-iT)M_2 A_{31} = (C-iXT+iy(1+T^2)) conj mu_2, as polynomials; control with -y differs',eqp(lhs,rhs(1)) and not eqp(lhs,rhs(-1)))
print('%.1f s'%(time.time()-t0)); print('RESULT ALL CHECKS PASSED' if all(ok) else 'RESULT FAILED'); sys.exit(0 if all(ok) else 1)
