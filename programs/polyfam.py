"""The family of vacua as explicit fermion shifts, its table of masses, and an exact calculus with polynomials.
Variables m, y, C, S, c, s with m^2 = 3+y^2, C^2 = 1+S^2, c^2 = 1-s^2  (C = cosh rho, S = sinh rho, c = cos chi, s = sin chi).
Mode 'y0' (the larger moduli space at y = 0): the place of y is taken by the modulus B, with m^2 = 3 and s^2 = 1-c^2+B^2.
A polynomial with matrix coefficients is a dictionary {(em,ey,eC,eS,ec,es): array}. In the normal form em, eC and ec (in mode 'y0': em, eC and es) are 0 or 1.
The normal form is unique as a function on the family, so a polynomial without terms means zero for all values of the parameters.
Indices: pair n = 1..4, n+ = 2(n-1), n- = 2(n-1)+1."""
import numpy as np, functools
from collections import Counter
from e7lib import I3,sgn
VAR='myCScs'; MODE=['family']
def set_mode(mode): MODE[0]=mode; nf.cache_clear()
def K(**e): return tuple(e.get(v,0) for v in VAR)
RULES={'family':((0,((None,3),(1,1))),(2,((None,1),(3,1))),(4,((None,1),(5,-1)))),'y0':((0,((None,3),)),(2,((None,1),(3,1))),(5,((None,1),(4,-1),(1,1))))}
@functools.lru_cache(None)
def nf(k):                                                       # normal form of a monomial: tuple of (key, integer)
    out={k:1}
    for pos,rule in RULES[MODE[0]]:
        while any(q[pos]>1 for q in out):
            new={}
            for q,x in out.items():
                if q[pos]<2: new[q]=new.get(q,0)+x; continue
                for v,co in rule:
                    d=list(q); d[pos]-=2
                    if v is not None: d[v]+=2
                    d=tuple(d); new[d]=new.get(d,0)+x*co
            out=new
    return tuple((q,x) for q,x in out.items() if x)
def clean(A): return {k:v for k,v in A.items() if np.any(v)}
def pmul(A,B,op=np.matmul):
    out={}
    for k,a in A.items():
        for l,b in B.items():
            t=op(a,b)
            for q,x in nf(tuple(i+j for i,j in zip(k,l))): out[q]=out[q]+x*t if q in out else x*t
    return clean(out)
def padd(A,B,f=1):
    out=dict(A)
    for k,b in B.items(): out[k]=out[k]+f*b if k in out else f*b
    return clean(out)
def pmap(A,f): return clean({k:f(v) for k,v in A.items()})
num=lambda x:np.array([[x]],complex)
one={K():num(1)}
def P(**t):                                                      # P(_1=3, m=1, Cc=-1): small polynomials
    out={}
    for name,x in t.items(): out=padd(out,{(K() if name=='_1' else tuple(name.count(v) for v in VAR)):num(x)})
    return out
def shifts():
    """A^{n+ n-} = mu_n;  A_{n+}^{n+ k+ k-} = a_nk = -A_{n-}^{n- k+ k-};  four more components. Returns A1 (8,8) and A2 (8,56)."""
    i=1j
    mu={1:P(S=1,Cc=-1,s=-i),2:P(S=1,Cc=1,s=-i),3:P(m=i,Sc=1,ySs=-1),4:P(m=i,Sc=-1,ySs=-1)}
    a={(1,2):P(S=1,Cc=-1,s=i),(2,1):P(S=1,Cc=1,s=i),(3,4):P(m=-i,Sc=1,ySs=-1),(4,3):P(m=-i,Sc=-1,ySs=-1),
       (1,3):P(C=1,Sc=-1),(1,4):P(C=-1,Sc=1),(2,3):P(C=-1,Sc=-1),(2,4):P(C=1,Sc=1),
       (3,1):P(s=i,yc=i,Cc=1,yCs=-1),(3,2):P(s=i,yc=i,Cc=-1,yCs=1),(4,1):P(s=i,yc=-i,Cc=1,yCs=1),(4,2):P(s=i,yc=-i,Cc=-1,yCs=-1)}
    A1,A2={},{}; p=lambda n:2*(n-1); q=lambda n:2*(n-1)+1
    def add(D,shape,idx,pol,f):
        for k,v in pol.items(): D.setdefault(k,np.zeros(shape,complex))[idx]+=f*v[0,0]
    def up(l,t,pol,f): add(A2,(8,56),(l,I3[tuple(sorted(t))]),pol,f*sgn(t))
    def sym(i_,j_,pol,f): add(A1,(8,8),(i_,j_),pol,f); add(A1,(8,8),(j_,i_),pol,f)
    for n,v in mu.items(): sym(p(n),q(n),v,1)
    for (n,k),v in a.items(): up(p(n),(p(n),p(k),q(k)),v,1); up(q(n),(q(n),p(k),q(k)),v,-1)
    for l,t,f in ((p(3),(p(1),p(2),q(4)),2),(q(3),(q(1),q(2),p(4)),-2),(p(4),(p(1),p(2),q(3)),-2),(q(4),(q(1),q(2),p(3)),2)): up(l,t,one,f)
    if MODE[0]=='y0':                                            # no terms with y; B times a constant matrix
        A1={k:v for k,v in A1.items() if k[1]==0}; A2={k:v for k,v in A2.items() if k[1]==0}; B=P(y=1)
        sym(p(3),q(4),B,-1); sym(q(3),p(4),B,-1)
        for n in (1,2): up(p(n),(p(n),p(3),q(4)),B,1); up(p(n),(p(n),q(3),p(4)),B,-1); up(q(n),(q(n),p(3),q(4)),B,-1); up(q(n),(q(n),q(3),p(4)),B,1)
        for n,k in ((3,4),(4,3)): up(p(n),(p(n),q(n),p(k)),B,-1); up(q(n),(q(n),p(n),q(k)),B,-1)
    A1,A2=clean(A1),clean(A2); ks=sorted(set(A1)|set(A2)); return {k:A1.get(k,np.zeros((8,8),complex)) for k in ks},{k:A2.get(k,np.zeros((8,56),complex)) for k in ks}
W8=np.array([(1,1,0),(-1,-1,0),(1,-1,0),(-1,1,0),(1,0,1),(-1,0,-1),(1,0,-1),(-1,0,1)])      # 2 (J,q1,q2) of the eight indices
def X(ch):                                                       # the part X of M^2 = kappa + X; ch = 2 (J,q1,q2)
    J,q1,q2=ch
    if MODE[0]=='y0': L=P(C=q1,Sc=-J); B=P(y=J); return padd(pmul(L,L),pmul(B,B))
    L=P(C=q1,Sc=-J,ySs=q2); Y=P(y=q2); return padd(pmul(L,L),pmul(Y,Y))
def fields():
    """physical fields: spin -> list of (kappa, 2J, 2q1, 2q2, number); both signs of the charges are listed"""
    F={'3/2':[],'1':[],'1/2':[],'0':[]}
    def add(sp,k,J,q1,q2,n):
        for v in {(J,q1,q2),(-J,-q1,-q2)}: F[sp].append((k,)+v+(n,))
    add('1',0,0,0,0,3); add('1',8,0,0,0,1); add('1',0,0,2,0,1); add('1',0,0,0,2,1); add('1',0,2,0,0,1); add('1',8,2,0,0,1)
    add('0',0,0,0,0,4); add('0',8,0,0,0,3); add('0',0,0,0,2,1); add('0',8,0,2,0,1); add('0',8,2,0,0,2); add('0',8,4,0,0,1)
    for e in (1,-1):
        add('3/2',0,1,e,0,1); add('3/2',3,1,0,e,1); add('1',3,0,1,e,2)
        add('1/2',0,1,e,0,1); add('1/2',8,1,e,0,2); add('1/2',3,1,0,e,3); add('1/2',8,3,e,0,1); add('1/2',3,3,0,e,1)
        add('0',3,0,1,e,2); add('0',0,0,2,2*e,1); add('0',8,2,2*e,0,1); add('0',0,2,0,2*e,1)
        for d in (1,-1): add('1',3,2,e,d,1); add('1/2',3,1,2*e,d,1); add('1/2',0,1,e,2*d,1); add('0',3,2,e,d,1)
    return F
def sector(ch):                                                  # label of a charge sector: charges up to a common sign; in mode 'y0' the charge q2 is broken
    v=tuple(int(x) for x in ch); v=v[:2]+(0,) if MODE[0]=='y0' else v; return max(v,tuple(-x for x in v))
def key(p): return tuple(sorted((k,complex(v[0,0])) for k,v in p.items()))
def spectrum(sp,f=1):                                            # sector -> Counter of f (kappa+X) for the physical fields of one spin; polynomials as hashable keys
    out={}
    for k,J,a,b,n in fields()[sp]: out.setdefault(sector((J,a,b)),Counter())[key(pmap(padd(X((J,a,b)),P(_1=k)),lambda v:f*v))]+=n
    return out
def eaten(sp_mass):
    """the 25 Goldstone bosons, one for each vector except the three neutral ones that are massless everywhere: with the mass of the vector (sp_mass true) or with mass zero"""
    v=spectrum('1'); q0=sector((0,0,0)); v[q0]=v[q0]-Counter({():3}); return v if sp_mass else {q:Counter({():sum(c.values())}) for q,c in v.items()}
def merge(*tables):
    out={}
    for t in tables:
        for q,c in t.items(): out.setdefault(q,Counter()).update(c)
    return out
def check_spectrum(M,charges,expected,fac):
    """M: polynomial with hermitian matrices, charges: 2(J,q1,q2) of its lines, expected: sector -> Counter {eigenvalue: multiplicity}, fac: factor of M.
    In every charge sector the product of (M - eigenvalue) over the different eigenvalues and all traces of M^e - sum(multiplicity eigenvalue^e) must vanish identically."""
    ch=[sector(q) for q in charges]; secs=sorted(set(ch)); lab=np.array([secs.index(q) for q in ch]); off=lab[:,None]!=lab[None,:]
    good=padd(M,pmap(M,lambda v:v.conj().T),-1)=={} and all(not v[off].any() for v in M.values()) and set(secs)==set(expected)
    for q in secs:
        ix=[i for i,x in enumerate(ch) if x==q]; n=len(ix); B=clean({k:v[np.ix_(ix,ix)] for k,v in M.items()}); I=np.eye(n,dtype=complex)
        ev=[({k:num(fac*v) for k,v in p},mult) for p,mult in expected[q].items() if mult]; ok=sum(mult for _,mult in ev)==n; prod={K():I}; pw={K():I}; pl=[one]*len(ev)
        for p,_ in ev: prod=pmul(prod,padd(B,{k:v[0,0]*I for k,v in p.items()},-1))
        ok=ok and prod=={}
        for e in range(len(ev)):
            t={}
            for (p,mult),x in zip(ev,pl): t=padd(t,x,mult)
            ok=ok and padd(pmap(pw,lambda v:np.trace(v).reshape(1,1)),t,-1)=={}; pw=pmul(pw,B); pl=[pmul(x,p) for x,(p,_) in zip(pl,ev)]
        good=good and ok
        if not ok: print('   sector 2(J,q1,q2) =',q,'does not agree')
    return good,len(secs)
