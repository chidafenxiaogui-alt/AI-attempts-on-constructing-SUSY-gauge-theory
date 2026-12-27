# Remaining explicit R low reads: x1 certificate and x3 force-coordinate reader
Signed OpenAI Dot GPT-6 Dot literal integral lane, Dec27. Companion x2 certified angular coefficient and exact BZ formula notes. No full E07 or overlap cubic result. All units as in those notes; v1=v2=0 for root profile. Write x1_open,x2_open for literal positive open term before the minus in R; r_* denotes the entire bracket in R including half trace and minus open, before g²/2.

## Certified x1
Exact same symbolic Clifford derivatives and even-sine projection as x2, followed by symmetric permutation average and relation w²=13−6S1+2S2, yield
 x1_open integrand = −[6 S1 w²+120 S1 w+60 S1−60 S3 w−30 S3+48 S4 w+24 S4+w⁴+24w³−w²−312w−156]/[12 w³(w+1)²],
where S_i elementary symmetric polynomials in c_j=cos r_j. Exact symbolic identity replay PASS.
On strip |Im r|≤.1 use |c|<1.006, |w|<7.03, Rew>.76 proved in x2 certificate. Bound |S1|≤4*1.006, |S3|≤4*1.006³, |S4|≤1.006⁴ and triangle inequality; resulting rational bound on |integrand| is <1240, use 2048. Positive exp Taylor 60 terms gives e^19.2>200000000, so N192 trapezoid remainder ≤2048[(1+2/199999999)^4−1]=131072000000000003276800000000/1599999968000000239999999200000001 =.0000819200016384. Exact dyadic node sum N192 lower −14809034096575764995477/6120186961799060196950016, upper −236944545545210197082351/97922991388784963151200256, ≈−.00241970289290354. Thus −.002501622895 < x1_open < −.002337782891. The R trace term does not contribute to x1, so r_* x1=−x1_open.

## Exact x3 read including trace, and independent literal check
Use B_2(y)=½ y_1², constant spin. This is a valid curl jet (gauge equivalent to radial quadratic), F12=y1. The original clover is exact on this polynomial and central derivative exact at root. In basis (7), O1→−γ2, O2→γ2, O3→γ2, so r_test=−x1_R+x2_R+x3_R. To obtain r_test, evaluate the open term BZ at soft gauge μ=2, momentum k along 1, spin p=0, and apply −½∂²_k; denote o_test. For the global trace derivative color tr(ad T_a ad T_b)=−C_A δ_ab, both second Fréchet orders survive:
−C_A ∫ tr_spin [F2ord(p,p−k,p;V_μ(p,p−k),L_ν(p−k,p))+F2ord(p,p+k,p;L_ν(p,p+k),V_μ(p+k,p)) + δμν F1(p,p;2cos(kν/2) Γ(iγν sin pν−cos pν))] dp,
with ν=2 for the chosen test (other directions vanish by scalar Hessian symmetry). Incoming Ad frame derivative times trace of one color generator is exactly zero. Apply −½∂²_k to obtain t_test. Then r_test=½t_test−o_test, x3_R=r_test−x1_open+x2_open. This is an exact analytic BZ integral with all signs and no ambiguous inverse; numerical finite-difference quadrature below is only illustrative for x3. The trace BZ formula was independently validated against literal finite matrix H on 2^4 all-axis AP with k=(π,0,0,0), δ=1e−3. Transverse index μ=ν=1 (zero-based) analytic .15754798472669226 vs finite .15754799659317698 (difference1.18665e−8); longitudinal μ=ν=0 analytic≈0 and finite0, mixed (1,0)=0 and (0,1) finite2.3e−9. Literal full trace test retains both local link directions and perturbed frame coefficients.

Numerical quadratic test at N16 δ=.005: o=.00916232102855493, t=−.07109666679700963, r_test=−.04471065442705974. N20 δ=.01: o=.00916256917875824, t=−.07110529273166133, r_test=−.04471521554458890, x3_R≈−.026399340986166. Thus all five starting numerical low reads r_* in the exact E2 R bracket are approximately (v1,v2,x1,x2,x3)=(0,0,+.002419702893,−.015896171666,−.02639934); x1,x2 have stated certified intervals, x3 exact formula but numerical estimate only. The breaking row β limit −2 r_* in the literal five coordinates is approximately (0,0,−.004839405786,+.031792343331,+.05279868), conditional on actual grade2 transport. Force quotient trace correction remains conditional as in x2 note. Do not report x3 estimate as a rigorous quadrature enclosure.

## Runnable exact symbolic and interval checks
```python
import sympy as S
I=S.I;b,w=S.symbols("b w",real=True);ss=S.symbols("s0:4",real=True);cs=S.symbols("c0:4",real=True)
def sign(a,b):return (-1)**sum((a>>i&1)*(b>>j&1) for i in range(4) for j in range(i))
SIG=[[sign(a,b) for b in range(16)] for a in range(16)]
def plus(*xs):
 out={}
 for a in xs:
  for m,c in a.items():out[m]=out.get(m,0)+c
 return out
def mul(a,b):
 out={}
 for i,x in a.items():
  for j,y in b.items():out[i^j]=out.get(i^j,0)+SIG[i][j]*x*y
 return out
def scale(a,c):return {m:x*c for m,x in a.items()}
def prod(*xs):
 o={0:S.Integer(1)}
 for x in xs:o=mul(o,x)
 return o
G={15:S.Integer(1)};gam=[{1<<i:S.Integer(1)} for i in range(4)];H=mul(G,{0:b,**{1<<i:I*ss[i] for i in range(4)}});Sp=scale(G,-1)
ar=1/(2*w*(w+1));aq=ar;ap=1/(w+1)**2
A=ar-aq-ap;B=-ar+aq-ap;C=-ar-aq+ap; D=ar+aq+ap; den=4*w**5*(w+1)**3
def proj(z,mask):
 za=mul({mask:SIG[mask][mask]},z);return za.get(0,0)-za.get(15,0)
def calc(mu,rho,tau):
 E=mul(G,{1<<mu:cs[mu],0:-I*ss[mu]}); wqk=-ss[rho]*(b+cs[rho])/w
 Hk=scale(mul(G,{0:ss[rho],1<<rho:I*cs[rho]}),-1)
 Sp_p=scale(mul(G,gam[tau]),I)
 ar_k=-ar*wqk/(2*w);aq_k=-aq*wqk*(1/(2*w)+1/(w+1));ap_k=-ap*wqk/(w+1)
 Ak=ar_k-aq_k-ap_k; Bk=-ar_k+aq_k-ap_k; Ck=-ar_k-aq_k+ap_k;Dk=ar_k+aq_k+ap_k
 out=0;mask=2 if tau==0 else 7
 for nu in range(4):
  F=mul(G,{1<<nu:1+cs[nu],0:-I*ss[nu]});Fp=scale(G,-I) if nu==tau else {};Fk=mul(G,{1<<nu:ss[nu],0:I*cs[nu]}) if nu==rho else {}
  FF=plus(mul(Fp,Sp),mul(F,Sp_p));FFk=mul(Fk,Sp_p)
  terms=[
   (Ak/w,[H,E,Fp]),(Bk/w,[E,H,Fp]),
   (B/w,[E,Hk,Fp]),(-B*wqk/w**2,[E,H,Fp]),
   (Ck,[E,FF]),(C,[E,FFk]),
   (Dk/w**2,[H,E,H,FF]),(D/w**2,[H,E,Hk,FF]),
   (-D*wqk/w**3,[H,E,H,FF]),(D/w**2,[H,E,H,FFk])]
  for coeff,args in terms:
   c=S.cancel(coeff*den/4)
   assert S.denom(c)==1 or not S.denom(c).has(w)
   zz=proj(prod(gam[nu],G,*args),mask)
   out+=S.expand(c*zz)
 pp=S.Poly(out,*ss);res=0
 for ex,co in pp.terms():
  if not any(i%2 for i in ex):res+=co*S.prod((1-c*c)**(i//2) for c,i in zip(cs,ex))
 return S.expand(res)
import itertools
num=S.expand(-(calc(1,0,2)-calc(0,1,2)))
red=S.cancel(S.rem(num,b*b+4-sum(c*c for c in cs)-w*w,b)/(-2*w*w*(w+1)))
avg=S.expand(sum(red.xreplace(dict(zip(cs,p))) for p in itertools.permutations(cs))/24)
expr,rem,gens=S.symmetrize(avg,list(cs),formal=True);assert rem==0
e1,e2,e3,e4=[v for v,p in gens]
expr=S.expand(expr.subs(b,3-e1).subs(e2,(w*w-13+6*e1)/2))
target=(6*e1*w*w+120*e1*w+60*e1-60*e3*w-30*e3+48*e4*w+24*e4+w**4+24*w**3-w**2-312*w-156)/6
assert S.expand(expr-target)==0
print("Exact x1 symmetric numerator identity PASS.")
```

```python
from fractions import Fraction as F
from math import isqrt
import itertools, math,time
D=1<<60
# Exact Machin π interval by alternating arctan tails
def atan_int(q,n):
 s=sum((F(1,(-1 if j%2 else 1)*(2*j+1)*q**(2*j+1)) for j in range(n)),F(0))
 nxt=F(1,(-1 if n%2 else 1)*(2*n+1)*q**(2*n+1))
 return min(s,s+nxt),max(s,s+nxt)
p5=atan_int(5,50);p239=atan_int(239,20);pi=(16*p5[0]-4*p239[1],16*p5[1]-4*p239[0])
def cos_int_point(x,n=32):
 t=F(1);s=t
 for j in range(1,n+1):
  t=-t*x*x/F((2*j-1)*(2*j));s+=t
 nxt=-t*x*x/F((2*n+1)*(2*n+2))
 return min(s,s+nxt),max(s,s+nxt)
def floorF(x):return x.numerator*D//x.denominator
def ceilF(x):return -((-x.numerator*D)//x.denominator)
def add(a,b):return a[0]+b[0],a[1]+b[1]
def neg(a):return -a[1],-a[0]
def sub(a,b):return add(a,neg(b))
def mul(a,b):
 m=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]];return min(m)//D,-(-max(m)//D)
def num(a,n):return (n*a[0],n*a[1]) if n>=0 else (n*a[1],n*a[0])
def div(a,b):
 assert b[0]>0
 # evaluate four directed rational endpoint quotients
 vals=[(x*D,y) for x in a for y in b]
 return min(p//q for p,q in vals),max(-(-p//q) for p,q in vals)
def sqrt(a):
 assert a[0]>=0
 lo=isqrt(a[0]*D);hi=isqrt(a[1]*D)
 return lo,hi if hi*hi==a[1]*D else hi+1
one=(D,D);zero=(0,0)
def nodes(n):
 # n is full periodic even grid
 c=[];x=[]
 for j in range(n//2):
  lo=F(2*j+1,n)*pi[0];hi=F(2*j+1,n)*pi[1]
  co=(floorF(cos_int_point(hi)[0]),ceilF(cos_int_point(lo)[1]))
  c.append(co);x.append(div(sub(one,co),(2*D,2*D)))
 return c,x
def sumint(vals):
 s=zero
 for v in vals:s=add(s,v)
 return s

def calc_x1(N):
 c,x=nodes(N);n=N//2
 cp={(i,j):mul(c[i],c[j]) for i in range(n) for j in range(i,n)}
 xp={(i,j):mul(x[i],x[j]) for i in range(n) for j in range(i,n)}
 tri={(i,j,k):mul(cp[i,j],c[k]) for i in range(n) for j in range(i,n) for k in range(j,n)}
 lo=hi=0;count=0;t=time.time()
 for i,j,k,l in itertools.combinations_with_replacement(range(n),4):
  S1=sumint([c[i],c[j],c[k],c[l]])
  S3=sumint([tri[i,j,k],tri[i,j,l],tri[i,k,l],tri[j,k,l]])
  S4=mul(cp[i,j],cp[k,l])
  P=sumint([xp[i,j],xp[i,k],xp[i,l],xp[j,k],xp[j,l],xp[k,l]])
  w2=add(one,num(P,8));w=sqrt(w2);wp=add(w,one);w3=mul(mul(w,w),w);w4=mul(w2,w2)
  term1=mul(S1,sumint([num(w2,6),num(w,120),num(one,60)]))
  term3=mul(S3,sumint([num(w,-60),num(one,-30)]))
  term4=mul(S4,sumint([num(w,48),num(one,24)]))
  nume=neg(sumint([term1,term3,term4,w4,num(w3,24),neg(w2),num(w,-312),num(one,-156)]))
  v=div(nume,num(mul(w3,mul(wp,wp)),12))
  if i==l:m=1
  elif i==k or j==l:m=4
  elif i==j and k==l:m=6
  elif i==j or j==k or k==l:m=12
  else:m=24
  lo+=m*v[0];hi+=m*v[1];count+=m
 assert count==n**4
 den=D*n**4
 print("N",N,"lo",F(lo,den),"hi",F(hi,den),"dec",lo/den,hi/den,"time",time.time()-t,flush=True)
calc_x1(192)

```

## Literal full trace finite-difference check (numpy, separate script)
```python
import numpy as np, itertools, os
N=2; V=N**4; sites=list(itertools.product(range(N),repeat=4)); ind={x:i for i,x in enumerate(sites)}
I2=np.eye(2); Z2=np.zeros((2,2),complex); sx=np.array([[0,1],[1,0]],complex); sy=np.array([[0,-1j],[1j,0]],complex); sz=np.diag([1,-1]); gamma=[np.block([[Z2,-1j*s],[1j*s,Z2]]) for s in [sx,sy,sz]]+[np.block([[Z2,I2],[I2,Z2]])]
Gam=gamma[0]@gamma[1]@gamma[2]@gamma[3]; I4=np.eye(4, dtype=complex)
def eps(a,b,c):
 if len({a,b,c})<3:return 0
 return 1 if (a-b)*(b-c)*(c-a)>0 else -1
T=[np.array([[eps(a,c,b) for c in range(3)] for b in range(3)],float) for a in range(3)]
def expT(a,t):
 return np.eye(3)+np.sin(t)*T[a]+(1-np.cos(t))*(T[a]@T[a])
def Hmat(U):
 H=np.zeros((12*V,12*V),complex)
 for x in sites:
  ix=ind[x]; sx=slice(12*ix,12*(ix+1));H[sx,sx]+=np.kron(3*Gam,np.eye(3))
  for mu in range(4):
   y=list(x);y[mu]=(y[mu]+1)%N;y=tuple(y);iy=ind[y];sy=slice(12*iy,12*(iy+1));sgn=-1 if x[mu]==N-1 else 1
   A=U[ix,mu]
   H[sx,sy]+=sgn*np.kron(Gam@(gamma[mu]-I4)/2,A)
   H[sy,sx]+=sgn*np.kron(-Gam@(I4+gamma[mu])/2,A.T)
 return H
def Dmat(U):
 H=Hmat(U);ev,vec=np.linalg.eigh(H);assert min(abs(ev))>.2
 return (np.eye(12*V)+np.kron(np.eye(V),np.kron(Gam,np.eye(3)))@((vec*np.sign(ev))@vec.conj().T))/2
p=np.array([np.pi/2,-np.pi/2,np.pi/2,-np.pi/2]); k=np.array([np.pi,0,0,0]); b=0
plane=np.zeros((12*V,4),complex)
for x in sites:
 for j in range(4):plane[12*ind[x]+3*j+b,j]=np.exp(1j*p@x)
def finite(mu,delta):
 # choose B real, normalized plane factor phase c for this mu
 phase=np.exp(.5j*k[mu]);B=np.array([np.exp(1j*k@x).real for x in sites])
 def first(a,nu,alpha):
  U=np.tile(np.eye(3),(V,4,1,1));
  for x in sites:U[ind[x],mu]=expT(b,alpha*B[ind[x]])
  # fixed o=0
  o=(0,0,0,0);z=list(o);z[nu]=N-1;z=tuple(z)
  total=np.zeros((12*V,4),complex)
  # direct outgoing and incoming left derivatives; Ad link inverse coefficient row a
  for x,weights in [(o,np.eye(3)[a]),(z,U[ind[z],nu].T[a])]:
   for d in range(3):
    if abs(weights[d])<1e-15:continue
    Up=U.copy();Um=U.copy(); ix=ind[x]
    Up[ix,nu]=expT(d,delta)@U[ix,nu];Um[ix,nu]=expT(d,-delta)@U[ix,nu]
    total+=weights[d]*(Dmat(Up)-Dmat(Um))@plane/(2*delta)
  return total
 out=np.zeros((4,4),complex)
 for nu in range(4):
  for a in range(3):
   d=(first(a,nu,delta)-first(a,nu,-delta))/(2*delta)
   out+=gamma[nu]@d[np.arange(4)*3+a,:]
 return out
def spec(v):
 b=-1+sum(1-np.cos(v));s=np.sin(v);om=np.sqrt(b*b+s@s)
 H=Gam@(b*I4+1j*sum(gamma[i]*s[i] for i in range(4)));return om,H/om
def Vtx(mu,r,p):
 c=(r[mu]+p[mu])/2;return Gam@(gamma[mu]*np.cos(c)-1j*I4*np.sin(c))
def F1(r,p,E):
 wr,Sr=spec(r);wp,Sp=spec(p);return Gam@(E-Sr@E@Sp)/(2*(wr+wp))
def F2(r,q,p,E,F):
 wr,Sr=spec(r);wq,Sq=spec(q);wp,Sp=spec(p);
 ar=1/((wr+wq)*(wr+wp));aq=1/((wq+wr)*(wq+wp));ap=1/((wp+wr)*(wp+wq))
 EF=E@F;return Gam@((ar-aq-ap)*Sr@EF+(-ar+aq-ap)*E@Sq@F+(-ar-aq+ap)*EF@Sp+(ar+aq+ap)*Sr@E@Sq@F@Sp)/4
def analytic(mu):
 out=np.zeros((4,4),complex)
 for r0 in itertools.product(*([[-np.pi/2,np.pi/2]]*4)):
  r=np.array(r0);q=r-k
  for nu in range(4):
   L=2*np.cos((p[nu]-q[nu])/2)*Vtx(nu,q,p)
   R=F2(r,q,p,Vtx(mu,r,q),L)
   if mu==nu:
    d=(r[nu]+p[nu])/2;j=(p[nu]-r[nu]+k[nu])/2
    C=-np.cos(j)*np.exp(-1j*d)*Gam@(I4+gamma[nu])
    E=np.exp(-1j*j)*Vtx(nu,r,p)
    R+=F1(r,p,C+E)
   out+=gamma[nu]@R
 return 2*out/V / np.exp(.5j*k[mu])
def finite_trace(mu,nu,delta):
 B=np.array([np.exp(1j*k@x).real for x in sites])
 def first(alpha):
  U=np.tile(np.eye(3),(V,4,1,1))
  for x in sites:U[ind[x],mu]=expT(b,alpha*B[ind[x]])
  o=(0,0,0,0);z=list(o);z[nu]=N-1;z=tuple(z);total=0j
  for x,weights in [(o,np.eye(3)[b]),(z,U[ind[z],nu].T[b])]:
   for d in range(3):
    if abs(weights[d])<1e-15:continue
    Up=U.copy();Um=U.copy();ix=ind[x]
    Up[ix,nu]=expT(d,delta)@U[ix,nu];Um[ix,nu]=expT(d,-delta)@U[ix,nu]
    total+=weights[d]*np.trace(Dmat(Up)-Dmat(Um))/(2*delta)
  return total
 return (first(delta)-first(-delta))/(2*delta)
def analytic_trace(mu,nu):
 out=0j
 for p0 in itertools.product(*([[-np.pi/2,np.pi/2]]*4)):
  p=np.array(p0);q=p-k;r=p+k
  T=F2(p,q,p,Vtx(mu,p,q),2*np.cos((p[nu]-q[nu])/2)*Vtx(nu,q,p))
  T+=F2(p,r,p,2*np.cos((r[nu]-p[nu])/2)*Vtx(nu,p,r),Vtx(mu,r,p))
  if mu==nu:
   T+=F1(p,p,2*np.cos(k[nu]/2)*Gam@(1j*gamma[nu]*np.sin(p[nu])-I4*np.cos(p[nu])))
  out+=np.trace(T)
 return -2*out/V / np.exp(.5j*k[mu])
for mu,nu in [(0,0),(1,1),(1,0),(0,1)]:
 A=analytic_trace(mu,nu);B=finite_trace(mu,nu,1e-3);print(mu,nu,A,B,abs(A-B),flush=True)

```

## Angular x3 numerical quadrature (numpy)
```python
import numpy as np,itertools,time
I2=np.eye(2); Z2=np.zeros((2,2),complex); sx=np.array([[0,1],[1,0]],complex); sy=np.array([[0,-1j],[1j,0]],complex); sz=np.diag([1,-1]); gamma=[np.block([[Z2,-1j*s],[1j*s,Z2]]) for s in [sx,sy,sz]]+[np.block([[Z2,I2],[I2,Z2]])]
Gam=gamma[0]@gamma[1]@gamma[2]@gamma[3]; I4=np.eye(4, dtype=complex); Pm=(I4-Gam)/2
def scal(x):return np.asarray(x)[...,None,None]
def spec(v):
 v=np.asarray(v);b=-1+np.sum(1-np.cos(v),axis=-1);s=np.sin(v);om=np.sqrt(b*b+np.sum(s*s,axis=-1));H=Gam@(scal(b)*I4+1j*sum(scal(s[...,i])*gamma[i] for i in range(4)));return om,H/scal(om)
def Vtx(mu,r,p):
 c=(r[...,mu]+p[...,mu])/2;return Gam@(scal(np.cos(c))*gamma[mu]-1j*scal(np.sin(c))*I4)
def F1(rS,pS,E):
 wr,Sr=rS;wp,Sp=pS;return Gam@(E-Sr@E@Sp)/scal(2*(wr+wp))
def F2(rS,qS,pS,E,F):
 wr,Sr=rS;wq,Sq=qS;wp,Sp=pS;
 ar=1/((wr+wq)*(wr+wp));aq=1/((wq+wr)*(wq+wp));ap=1/((wp+wr)*(wp+wq))
 EF=E@F;return Gam@(scal(ar-aq-ap)*Sr@EF+scal(-ar+aq-ap)*E@Sq@F+scal(-ar-aq+ap)*EF@Sp+scal(ar+aq+ap)*Sr@E@Sq@F@Sp)/4
def integral(N,d):
 xx=-np.pi+(np.arange(N)+.5)*2*np.pi/N;rr=np.array(list(itertools.product(xx,repeat=4)));out=[]
 for tau,T in [(0,gamma[1]),(2,gamma[0]@gamma[1]@gamma[2])]:
  weighted=0j
  for mu,rho,sF in [(1,0,1),(0,1,-1)]:
   for sk in [-1,1]:
    for sp in [-1,1]:
     k=np.zeros(4);p=np.zeros(4);k[rho]=sk*d;p[tau]=sp*d;ps=spec(p)
     for start in range(0,len(rr),2048):
      r=rr[start:start+2048];q=r-k;rs=spec(r);qs=spec(q);val=np.zeros_like(rs[1])
      for nu in range(4):
       L=2*scal(np.cos((p[nu]-q[:,nu])/2))*Vtx(nu,q,p)
       R=F2(rs,qs,ps,Vtx(mu,r,q),L)
       if mu==nu:
        dd=(r[:,nu]+p[nu])/2;j=(p[nu]-r[:,nu]+k[nu])/2
        C=scal(-np.cos(j)*np.exp(-1j*dd))*(Gam@(I4+gamma[nu]))
        E=scal(np.exp(-1j*j))*Vtx(nu,r,p)
        R=R+F1(rs,ps,C+E)
       val=val+gamma[nu]@R
      weighted += sF*sk*sp*np.trace(T.conj().T@val@Pm,axis1=-2,axis2=-1).sum()/2
  out.append(-weighted/(4*d*d*N**4)) # −CA/2=-1 for radial and spin derivatives
 return out
def quad(N,d):
 xx=-np.pi+(np.arange(N)+.5)*2*np.pi/N;rr=np.array(list(itertools.product(xx,repeat=4)));out=0j;tr=0j
 p0=np.zeros(4);ps=spec(p0);mu=1;nu0=1
 for sk,wt in [(-1,1),(0,-2),(1,1)]:
  k=np.array([sk*d,0.,0.,0.])
  for start in range(0,len(rr),2048):
   r=rr[start:start+2048];q=r-k;t=r+k;rs=spec(r);qs=spec(q);ts=spec(t)
   val=np.zeros_like(rs[1])
   for nu in range(4):
    L=2*scal(np.cos((p0[nu]-q[:,nu])/2))*Vtx(nu,q,p0)
    RR=F2(rs,qs,ps,Vtx(mu,r,q),L)
    if mu==nu:
     dd=(r[:,nu]+p0[nu])/2;j=(p0[nu]-r[:,nu]+k[nu])/2
     CC=scal(-np.cos(j)*np.exp(-1j*dd))*(Gam@(I4+gamma[nu]));EE=scal(np.exp(-1j*j))*Vtx(nu,r,p0)
     RR+=F1(rs,ps,CC+EE)
    val+=gamma[nu]@RR
   out+=wt*np.trace(gamma[1]@val@Pm,axis1=-2,axis2=-1).sum()/2
   # trace term only nu=mu=1 for k along direction0
   Lq=2*scal(np.cos((r[:,nu0]-q[:,nu0])/2))*Vtx(nu0,q,r)
   Lt=2*scal(np.cos((t[:,nu0]-r[:,nu0])/2))*Vtx(nu0,r,t)
   T=F2(rs,qs,rs,Vtx(mu,r,q),Lq)+F2(rs,ts,rs,Lt,Vtx(mu,t,r))
   CC=2*scal(np.cos(k[nu0]/2)+np.zeros(len(r)))*(Gam@(scal(1j*np.sin(r[:,nu0]))*gamma[nu0]-scal(np.cos(r[:,nu0]))*I4))
   T+=F1(rs,rs,CC)
   tr+=wt*np.trace(T,axis1=-2,axis2=-1).sum()
 # color +2 open, -2 trace; quadratic profile -1/2 dk².
 op=-out/(d*d*N**4);tt=tr/(d*d*N**4);rtest=.5*tt-op
 return op,tt,rtest
for N,d in [(8,.01),(12,.01),(16,.01),(20,.01),(16,.005)]:
 t=time.time();r=quad(N,d);print(N,d,r,"x3R",r[2]+.0024195+.0158961716655193,"seconds",round(time.time()-t,2),flush=True)

```

Independent replay of exact x1 symmetric numerator identity, full finite trace-mixed derivative checker and n192 interval sum passed. n192 exact endpoints −14809034096575764995477/6120186961799060196950016 and −236944545545210197082351/97922991388784963151200256 match. Trace finite transverse residual 1.19e−8, pure longitudinal zero to the stated numerical tolerance. The contour bound with M=2048 and e^19.2>2e8 is ample; the x1 enclosure remains certified. x3 is exact integral and approximate angular numerical only; its full angular quadrature was not replayed here. No whole-row coefficient or grade change.
