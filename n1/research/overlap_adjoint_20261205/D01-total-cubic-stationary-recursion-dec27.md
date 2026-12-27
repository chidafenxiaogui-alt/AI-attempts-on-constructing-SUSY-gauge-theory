# Exact total classical cubic history and bounded finite-memory comparison
Signed Dot D01 numerical lane, Dec27. November manuscript SHA256 1b010c9… pinned §7.1 p38, §7.3 pp40–41, §8.3 (8.11)–(8.12) pp54–55, §8.4 (8.19),(8.23) pp57,59, §8.5 lift, Theorem9.1 pp76 and §9.5 Eq(9.22), pp86–90. The result below concerns full unmasked classical cubic action on exact fixed same-history linear metrics, not normalized interacting source coefficient or physical score.

## Exact recursion without inherited r3 lift
At scale s let T_s denote the translation-summed homogeneous degree-three Taylor kernel of **total** input Abase+C3r3+C4r4 in actual logarithmic link variables; C4 has no cubic. Theorem9.1 says this matches actual stationary output from previous finer step through degree four on every admitted finite period. Let N_s be the degree-three noise-bond penalty on joint fine A, centered coarse frame C, coarse B. Eq9.22 and quadratic stationary v_B=(A0 B,0) imply exactly

T_{s-1}(B1,B2,B3)=T_s(A0B1,A0B2,A0B3)+N_s((A0B1,0,B1),(A0B2,0,B2),(A0B3,0,B3)).

Use mixed coefficients (polarization 3! times symmetric trilinear form consistently) in both terms. Initial T_N is **literal Wilson cubic**, because top-level constructed r3 ensures exact Wilson Taylor, independent of chosen base split. This recurrence automatically incorporates inherited r3 and all transported base ℓ cubic effects. Do not also add separately reconstructed r3/base at output. On unit site-amplitude coarse plane waves p_i total zero mod 2π, A0 aliases q_i=(p_i+2πl_i)/L with physical midpoint phases. Input contribution per coarse site is L⁴ sum over aliases satisfying Σ q_i=0 mod2π of the fine translation-normalized T_s(q_i;A0_l_i b_i). Noise contribution per coarse site sums four native bond directions, all aliases of each mean or coarse B insertions, frame C=0; no L⁴ on coarse noise bonds. Actual mixed S3 Hessian on root tree uses this total T_s in fine input coordinates plus N_s rooted predictor at same actual mean A_tr and fluctuations. Coarse output frame representation not needed for the scalar recursion: v_B centered C=0 exactly. Quadratic exchange f_B enters quartic only, not T_s.

## Truncation comparison with exact input quadratic K
For finite-memory initialization at some earlier scale within the *same linear history*, cannot set T=Wilson cubic on a different K, because lower-order mismatch makes the difference nonclosed. Instead define comparison gauge-invariant local base using unmodified diagonal metric H of (8.11)–(8.12), not actual modified Htilde. This H is uniformly exponentially local, real elliptic, H(0)=I, and gives exact same K=d*Hd on one-forms. Choose fixed uniform c_d<c_J, take diagonal ℓ_ij=(H_ij−c_d)^½ on its analytic strip, covariantize shortest coordinate paths with full transformed orientation or average. Then B_comp=c_d Σ s(U_p)+½Σ||ℓ_U k||² has exact same K, bounded uniform paths/cubic Taylor. It is a *comparison* base, not claiming donor actual Htilde. H_ij=g_i^{-1}g_j^{-1}/ρ, ρ=Σ_i g_i^{-1}|q_i|², from actual diagonal covariance recursion, analytic harmonic extension exactly §8.3. Donor Theorem9.1 and uniform path arrays bound difference Δ=T_actual−[B_comp]_3. Both actions gauge invariant and identical through quadratic, so cubic difference is closed in all three slots by Ward; §8.5 writes Δ=t(dA,dA,dA) with fixed strip weighted ℓ1 norm bounded by C_J from original common path bounds and comparison base. No speculative path representative of actual r3 needed.

Linearity of total cubic recursion means difference propagates **only** through A0: noise cancels exactly because same K/A0/predictor. Keep the input already-lifted curvature coefficient t; under stationary response, d_f A0=Ψ d_c from (8.21),(8.23), Ψ exponential row bounds C_J L^−2 in coarse-scaled output distance. Substitute all three curvature slots by Ψ. At a fixed coarse root, sum one fine anchor over at most L⁴ cells of residue positions (if anchor is shifted by Ψ kernel, use column bound CJ L² rather than L⁴×row bound, identical). The other two Ψ have row C_J L^−2, so weighted norm ≤C'_J L^−2 times the input t norm. Relative fine paths measured in coarse units divide by L; choose common output rate σ' ≤ min(c_J/4,σ L/2), retain fixed moment factors through exponential reserve. At each further same fixed-L transition choose common σ below all fixed rates before L, giving uniform factor θ=C_J'/L²<1 for donor sufficiently large admitted L. No need repeatedly re-lift; direct curvature tensor transport suffices. This is precisely same suppression as §9.5.2 (9.25) but applies to difference independent of chosen comparison base. Thus after d steps truncating old history by B_comp incurs ||Δ_current|| ≤ C_J θ^d in curvature-kernel norm. At fixed target step mixed f_B or marked cubic action contractions continuous in weighted norm, with actual fixed-L finite constants, so errors ≤C_L θ^d. For actual stationary M→∞ one still needs fixed-offset common linear metric convergence and corresponding finite-history symbol convergence, separately. This does not prove one-loop anomalous c numeric or γ<2; provides controlled finite-memory supplier. At nonadmitted L3 test cannot invoke θ<1 without bound; all numerical queries strictly finite-reference.

## Comparison base cubic query and sign check
Native k(U)=(U−U^{-1})/2 projected onto Lie algebra; for SU2 equals quaternion vector, same logarithm through degree2. For a plaquette, F_a linear is signed midpoint link sum; mixed quadratic color vector K_ab (color1 then color2) is sum over distinct ordered link positions with sign − if a precedes b, + reverse (same-link exponential anticommutator scalar, no vector). Transported diagonal ℓ row first variation from path geometric finite difference D_μℓ(p,k) with prefix shifts, average 24 orders. Native generator iσ gives adjoint commutator −2 cross. Thus mixed row color3 is X_ab=ℓ(p_a+p_b) K_ab−2 D_{μ_a}ℓ(p_b,p_a)F_b +2 D_{μ_b}ℓ(p_a,p_b)F_a (wave amplitudes in both terms). Base cubic = direct c_d Wilson price + face sum X_1 X_23−X_2 X_13+X_3 X_12 where X_a=ℓ(p_a)F_a. Exact derivative at zero for removable directional shifts uses ordinary Fourier derivative.

Independent tests: finite nontrivial polynomial ℓ symbol with arbitrary path offset including two axes; direct actual matrix plaquette, k(U), transported ℓ_U row and norm² compare mixed central derivative (errors scaling h², e.g. .0435155241810487 reference vs .04351501985570623 at h=.003). Actual unmodified H from fixed finite alias width M=9,L3,J6,c_d=.05 fixture: gauge Ward for φ color1, B color2, C color3, p+q+r=0, midpoint dφ amplitudes 2i sin(p/2), exact identity T3(dφ,B,C)=⟨K(q)B,2cos(p/2) C⟩−⟨K(r)C,2cos(p/2) B⟩. Measured .26162954595620586+3.14e−17i vs .26162954595620597, error1.15e−16. This independently checks midpoint Fourier, base gauge covariance, native generator factor2 and total cubic comparison with literal K. c_d=.05 only tested fixture, use uniform c_J for proof.

Runnable direct polynomial ℓ test and actual H fixture:
```python
import numpy as np,itertools as it
from scipy.linalg import expm
# SU2 quaternion antihermitian basis convention i sigma, product scalar triple +epsilon.
T=np.array([[[0,1j],[1j,0]],[[0,1],[-1,0]],[[1j,0],[0,-1j]]],complex)
def plaq(mu,nu):
 e=np.eye(4);return [(mu,e[mu]/2,1),(nu,e[mu]+e[nu]/2,1),(mu,e[nu]+e[mu]/2,-1),(nu,e[nu]/2,-1)]
def priceCubic(links,k,dirs,amps=None):
 if amps is None:amps=[1,1,1]
 out=0j
 for pos in it.combinations(range(len(links)),3):
  for p in it.permutations(range(3)):
   sg=(-1)**sum(p[i]>p[j]for i in range(3)for j in range(i+1,3))
   v=-sg
   for j,a in zip(pos,p):
    d,x,h=links[j]
    if d!=dirs[a]:v=0;break
    v*=h*amps[a]*np.exp(1j*np.asarray(k[a])@x)
   out+=v
 return out
def direct(links,k,dirs,t,phases,amps):
 U=np.eye(2,dtype=complex)
 for d,x,h in links:
  A=np.zeros((2,2),complex)
  for a in range(3):
   if d==dirs[a]:A+=h*t[a]*amps[a]*np.cos(np.asarray(k[a])@x+phases[a])*T[a]
  U=U@expm(A)
 return 1-np.trace(U).real/2

# basis vector coordinate extraction
planes=list(it.combinations(range(4),2));perms=list(it.permutations(range(4)))
def Flinear(links,k,mu):
 return sum(h*np.exp(1j*k@x)for d,x,h in links if d==mu)
def Fmixed(links,k,l,mu,nu):
 r=0j
 for a,(d,x,h) in enumerate(links):
  for b,(e,y,j) in enumerate(links):
   if d!=mu or e!=nu or a==b:continue
   # order a before b: quaternion vector −cross, after +.
   r+=(1 if a>b else -1)*h*j*np.exp(1j*(k@x+l@y))
 return r
def ell(p):return .6+.15*np.cos(p[0])+.11*np.cos(p[1])+.07*np.cos(p[0]+p[1])
def dEll(p,k,mu):
 r=0j
 for perm in perms:
  bef=perm[:perm.index(mu)];a=p.copy();a[list(bef)]+=k[list(bef)];b=a.copy();b[mu]+=k[mu]
  r+=(ell(b)-ell(a))/(2j*np.sin(k[mu]/2))
 return r/24
def cubic(links,k,dirs,amps):
 F=[Flinear(links,k[a],dirs[a])*amps[a]for a in range(3)]
 X=[ell(k[a])*F[a]for a in range(3)]
 def X2(a,b):
  ka,kb=k[a],k[b]
  return ell(ka+kb)*Fmixed(links,ka,kb,dirs[a],dirs[b])*amps[a]*amps[b]-2*dEll(kb,ka,dirs[a])*amps[a]*F[b]+2*dEll(ka,kb,dirs[b])*amps[b]*F[a]
 return X[0]*X2(1,2)-X[1]*X2(0,2)+X[2]*X2(0,1)
e=np.eye(4,dtype=int);offsets=[(np.zeros(4,int),.6),(e[0],.075),(-e[0],.075),(e[1],.055),(-e[1],.055),(e[0]+e[1],.035),(-e[0]-e[1],.035)]
def line(n,perm):
 z=np.zeros(4,float);ls=[]
 for mu in perm:
  h=np.sign(n[mu])
  for _ in range(abs(n[mu])):
   x=z.copy();x[mu]+=h/2;ls.append((mu,x,h));z[mu]+=h
 return ls
def direct(links,k,dirs,t,phases,amps):
 def linkexp(ls,n):
  U=np.eye(2,dtype=complex)
  for d,x,h in ls:
   A=np.zeros((2,2),complex)
   for a in range(3):
    if d==dirs[a]:A+=h*t[a]*amps[a]*np.cos(k[a]@(x+n)+phases[a])*T[a]
   U=U@expm(A)
  return U
 X=np.zeros((2,2),complex)
 for n,c in offsets:
  U=linkexp(links,n);K=(U-U.conj().T)/2
  for perm in perms:
   W=linkexp(line(n,perm),np.zeros(4));X+=c/24*(W@K@W.conj().T)
 return np.trace(X.conj().T@X).real/4
k=np.array([[.23,.31,.41,.53],[.17,-.19,.27,.13],[-.4,-.12,-.68,-.66]])
phases=[.35,.21,-.18];amps=[.7,.4,.8]
for dirs in [(0,1,0),(0,0,1),(1,0,1),(0,1,2)]:
 links=plaq(0,1);ref=0j
 for sign in it.product((1,-1),repeat=3):
  ref+=cubic(links,k*np.array(sign)[:,None],dirs,amps)*np.exp(1j*np.dot(sign,phases))/8
 for h in [1e-2,3e-3]:
  num=sum(np.prod(sign)*direct(links,k,dirs,h*np.array(sign),phases,amps)for sign in it.product((1,-1),repeat=3))/(8*h**3)
  print(dirs,h,ref,num,abs(num-ref),flush=True)

```
```python
import numpy as np,itertools as it
from scipy.linalg import expm
# SU2 quaternion antihermitian basis convention i sigma, product scalar triple +epsilon.
T=np.array([[[0,1j],[1j,0]],[[0,1],[-1,0]],[[1j,0],[0,-1j]]],complex)
def plaq(mu,nu):
 e=np.eye(4);return [(mu,e[mu]/2,1),(nu,e[mu]+e[nu]/2,1),(mu,e[nu]+e[mu]/2,-1),(nu,e[nu]/2,-1)]
def priceCubic(links,k,dirs,amps=None):
 if amps is None:amps=[1,1,1]
 out=0j
 for pos in it.combinations(range(len(links)),3):
  for p in it.permutations(range(3)):
   sg=(-1)**sum(p[i]>p[j]for i in range(3)for j in range(i+1,3))
   v=-sg
   for j,a in zip(pos,p):
    d,x,h=links[j]
    if d!=dirs[a]:v=0;break
    v*=h*amps[a]*np.exp(1j*np.asarray(k[a])@x)
   out+=v
 return out
def direct(links,k,dirs,t,phases,amps):
 U=np.eye(2,dtype=complex)
 for d,x,h in links:
  A=np.zeros((2,2),complex)
  for a in range(3):
   if d==dirs[a]:A+=h*t[a]*amps[a]*np.cos(np.asarray(k[a])@x+phases[a])*T[a]
  U=U@expm(A)
 return 1-np.trace(U).real/2

# basis vector coordinate extraction
planes=list(it.combinations(range(4),2));perms=list(it.permutations(range(4)))
def Flinear(links,k,mu):
 return sum(h*np.exp(1j*k@x)for d,x,h in links if d==mu)
def Fmixed(links,k,l,mu,nu):
 r=0j
 for a,(d,x,h) in enumerate(links):
  for b,(e,y,j) in enumerate(links):
   if d!=mu or e!=nu or a==b:continue
   # order a before b: quaternion vector −cross, after +.
   r+=(1 if a>b else -1)*h*j*np.exp(1j*(k@x+l@y))
 return r
def ell(p):return .6+.15*np.cos(p[0])+.11*np.cos(p[1])+.07*np.cos(p[0]+p[1])
def dEll(p,k,mu):
 r=0j
 for perm in perms:
  bef=perm[:perm.index(mu)];a=p.copy();a[list(bef)]+=k[list(bef)];b=a.copy();b[mu]+=k[mu]
  r+=(ell(b)-ell(a))/(2j*np.sin(k[mu]/2))
 return r/24
def cubic(links,k,dirs,amps):
 F=[Flinear(links,k[a],dirs[a])*amps[a]for a in range(3)]
 X=[ell(k[a])*F[a]for a in range(3)]
 def X2(a,b):
  ka,kb=k[a],k[b]
  return ell(ka+kb)*Fmixed(links,ka,kb,dirs[a],dirs[b])*amps[a]*amps[b]-2*dEll(kb,ka,dirs[a])*amps[a]*F[b]+2*dEll(ka,kb,dirs[b])*amps[b]*F[a]
 return X[0]*X2(1,2)-X[1]*X2(0,2)+X[2]*X2(0,1)
e=np.eye(4,dtype=int);offsets=[(np.zeros(4,int),.6),(e[0],.075),(-e[0],.075),(e[1],.055),(-e[1],.055),(e[0]+e[1],.035),(-e[0]-e[1],.035)]
def line(n,perm):
 z=np.zeros(4,float);ls=[]
 for mu in perm:
  h=np.sign(n[mu])
  for _ in range(abs(n[mu])):
   x=z.copy();x[mu]+=h/2;ls.append((mu,x,h));z[mu]+=h
 return ls
def direct(links,k,dirs,t,phases,amps):
 def linkexp(ls,n):
  U=np.eye(2,dtype=complex)
  for d,x,h in ls:
   A=np.zeros((2,2),complex)
   for a in range(3):
    if d==dirs[a]:A+=h*t[a]*amps[a]*np.cos(k[a]@(x+n)+phases[a])*T[a]
   U=U@expm(A)
  return U
 X=np.zeros((2,2),complex)
 for n,c in offsets:
  U=linkexp(links,n);K=(U-U.conj().T)/2
  for perm in perms:
   W=linkexp(line(n,perm),np.zeros(4));X+=c/24*(W@K@W.conj().T)
 return np.trace(X.conj().T@X).real/4


from math import pi
from functools import lru_cache
L=3;J=6;kappa=1.;M=9
@lru_cache(None)
def aliases(M):return np.array(list(it.product(range(-(M//2),M//2+1),repeat=4)))
def w(x,M=L,pow=1):return (np.sinc(M*x/(2*pi))/np.sinc(x/(2*pi)))**pow
def f1(p,M):
 aa=aliases(M);q=(p+2*pi*aa)/M;B=w(q,M,1);b=np.prod(B,axis=1);f=M*b[:,None]**J*B*(-1.)**aa;return q,b,f
def gcov(p,M):
 q,b,f=f1(p,M);d=np.sum((2*np.sin(q/2))**2,axis=1);out=np.sum(f*f/d[:,None],axis=0)/M**4;w0=1
 while w0<M:
  _,_,ff=f1(p,w0);out+=np.sum(ff*ff,axis=0)/(kappa*w0**4);w0*=L
 return out
def Kdiag(p,M,base=False):
 gi=1/gcov(p,M);q=np.exp(1j*p)-1 if base else 2*np.sin(p/2);return np.diag(gi)-np.outer(gi*q,(gi*q).conj())/np.vdot(q,gi*q)

# generic diagonal metric H and scalar half row for fixed plaquette face.
cd=.05
def Hdiag(p):return Hcache(tuple(np.round((np.asarray(p)+pi)%(2*pi)-pi,14)))
@lru_cache(None)
def Hcache(p):
 p=np.asarray(p)
 if np.linalg.norm(p)<1e-13:return np.ones(6)
 di=1/gcov(p,M);rho=np.dot(di,(2*np.sin(p/2))**2)
 return np.array([di[i]*di[j]/rho for i,j in planes])
face=0
def ell(p):
 h=Hdiag(p)[face];assert h>cd,(p,h)
 return np.sqrt(h-cd)
# use exact path formula for this comparison ℓ, all 24 order average; per-site link coefficient.
def base(k,dirs,amps=None):
 global face
 if amps is None:amps=np.ones(3)
 out=0j
 for face,(mu,nu)in enumerate(planes):
  ls=plaq(mu,nu);out+=cd*priceCubic(ls,k,dirs,amps)+cubic(ls,k,dirs,amps)
 return out
# Ward test all arbitrary vector directions with midpoint coordinate.
k=np.array([.23,.31,.41,.53]);q=np.array([.17,-.19,.27,.13]);r=-k-q
B=np.array([.2,.3,-.4,.5]);C=np.array([-.3,.1,.6,.2]);grad=2j*np.sin(k/2)
Kq=Kdiag(q,M);Kr=Kdiag(r,M)
pred=np.dot(Kq@B,2*np.cos(k/2)*C)-np.dot(Kr@C,2*np.cos(k/2)*B)
Tval=sum(base(np.array([k,q,r]),ds,[grad[ds[0]],B[ds[1]],C[ds[2]]])for ds in it.product(range(4),repeat=3))
print('comparison H base Ward',Tval,pred,'err',abs(Tval-pred),flush=True)
assert abs(Tval-pred)<1e-10

```
## Executable full first-generation native stationary cubic
Fixed L3,J6,κ=1, initial M=1 bare Wilson, n55 local predictor full ordered pair patch, as finite unmasked formal reference. Native link colors iσ coordinates, physical site-amplitude coarse momentum and midpoint link amplitudes. Exact A0 (8.15) in midpoint phases: q̃=2sin, centered b_l filter, real one-step f_mid,l=L b_l B_i(-1)^l_i, D0=diag G0^-1. A0_l=L^-4 diag(G_l f_mid,l)K0 + q̃_l E_l (D0 q̃0)ᵀ/ρ0, E_l=b_l mean(G_l)/Σ b_j² mean(G_j). (If using complex non-real centered filter, b_l* in numerator.) Exact numerical tests M=1,3,9: Q1 A0=I−κ^-1K0 residual1.81e−16,1.32e−15,2.47e−15; fine K_l A0_l=L^-4 f_mid,l K0 residual ≤6.47e−18. This includes donor longitudinal completion absent in earlier transverse-only spin-selected benchmark. Native color factors as above; weak gauge coordinate conversion separately needed when interfacing spin.

For all three coarse plane waves whose sum is zero, exact input Wilson sum over two independent centered aliases l1,l2 (81×81), l3=−l1−l2 mod L, factor L⁴ per coarse site; midpoint phases included in each plaquette link. Centered coarse frame C=0 by Eq9.22. Compute full Q2(A0B_i,A0B_j) all alias pairs, all four fine polarizations and four bond directions simultaneously via vectorized Fourier masks; sum aliases (no L⁴ because predictor centered at coarse root). Noise mismatch D_i=e^{ip_i,ρ/2}κ^-1(K0 B_i)_ρ, as exact Q1A0 response. The cubic noise then −κ[D1·Q23−D2·Q13+D3·Q12]. No truncation of aliases or smoothing; ordinary generic momenta avoid removable zero denominators in vectorized branch. Scalar polynomial zero fallback in D01-native-Q2-Fourier-noise-cubic-query-dec27. All component/bond vectorization independent scalar spots verified 16 selected sums <1e−10; whole 81²×4 Q2 in 2.13s (random amplitudes fixture).

Actual first output Ward: p1=(.23,.31,.41,.53), p2=(.17,−.19,.27,.13), p3=−p1−p2; B1=2i sin(p1/2) (gradient color1), B2=(.2,.3,−.4,.5) color2, B3=(−.3,.1,.6,.2) color3. Input contribution .25589377593276597, noise .011962854412391297, total .2678566303451573 with imaginary roundoff ≤1.6e−16. Exact required Ward output from K0 .2678566303451577, error4.55e−16. Generic B1=(.1,.6,−.2,.4) total i·.01228391361618007, input i·.02956245249129246, noise −i·.017278538875112392; real part≤2.8e−16. Runtime first query3.56s, general2.55s. This is complete **classical cubic first stationary output** including all bare gauge and nonlinear noise terms, no omitted r3 because initial literal Wilson. No claim large-L threshold, all-history infinite-age or source anomalous γ. For next actual mixed classical source at this geometry, use this output T3 as input fine vertex, and new rooted/centered nonlinear noise vertex, preserving whole same history.

Code (single BLAS thread):
```python
import numpy as np,itertools as it
from collections import defaultdict
from math import pi
L=3;J=6;ALL=15;perms=list(it.permutations(range(4)));n=((2*J+6)*L)|1;grid=np.arange(n)-n//2
w=np.array([1.])
for _ in range(J):w=np.convolve(w,np.ones(L)/L)
w0=np.zeros(n);z0=(n-len(w))//2;w0[z0:z0+len(w)]=w
# dictionary key (kx,kz,lx,lz), each mask with wave coordinates.
def add(*args):
 out=defaultdict(complex)
 for D,c in args:
  for key,v in D.items():out[key]+=c*v
 return dict(out)
def mul(A,B):
 out=defaultdict(complex)
 for a,u in A.items():
  for b,v in B.items():
   assert not any(x&y for x,y in zip(a,b))
   out[tuple(x|y for x,y in zip(a,b))]+=u*v
 return dict(out)
def first_path(k,mu,order,which):
 before=sum(1<<x for x in order[:order.index(mu)]);s=1<<mu;c=1/(2j*np.sin(k[...,mu]/2));a=before|s;b=before
 def key(mask):return (ALL^mask,mask,0,0) if which==0 else (0,0,ALL^mask,mask)
 return {key(a):c,key(b):-c}
def second_path(k,l,mu,nu,order):
 u=first_path(k,mu,order,0);v=first_path(l,nu,order,1)
 if mu!=nu:return mul(u,v) if order.index(nu)<order.index(mu) else add((mul(u,v),-1))
 # r=BA−AB, same-axis D formula with prefix. D_{k+l} − e^{ik/2} D_l etc.
 b=sum(1<<x for x in order[:order.index(mu)]);s=1<<mu
 def key(a,c):return (ALL^a,a,ALL^c,c)
 dk={key(b|s,b):1/(2j*np.sin(k[...,mu]/2)),key(b,b):-1/(2j*np.sin(k[...,mu]/2))}
 dl={key(b,b|s):1/(2j*np.sin(l[...,mu]/2)),key(b,b):-1/(2j*np.sin(l[...,mu]/2))}
 dkl={key(b|s,b|s):1/(2j*np.sin((k[...,mu]+l[...,mu])/2)),key(b,b):-1/(2j*np.sin((k[...,mu]+l[...,mu])/2))}
 ab=add((dkl,1/np.expm1(1j*k[...,mu])+.5),(dl,-np.exp(1j*k[...,mu]/2)/np.expm1(1j*k[...,mu])))
 ba=add((dkl,1/np.expm1(1j*l[...,mu])+.5),(dk,-np.exp(1j*l[...,mu]/2)/np.expm1(1j*l[...,mu])))
 return add((ba,1),(ab,-1))
def meanZ(A,k,l,w):
 out=defaultdict(complex)
 for (ax,az,bx,bz),v in A.items():
  wt=1
  for i in range(4):wt=wt*MOM[int(w is w0),i,(az>>i)&1,(bz>>i)&1]
  out[ax,0,bx,0]+=v*wt
 return dict(out)
def meanX(A,k,l,w):
 out=0j
 for (ax,az,bx,bz),v in A.items():
  assert az==bz==0
  wt=1
  for i in range(4):wt=wt*MOM[int(w is w0),i,(ax>>i)&1,(bx>>i)&1]
  out+=v*wt
 return out
def moveXZ(A):return {(0,ax,0,bx):v for(ax,az,bx,bz),v in A.items()}
def q2v(k,l,mu,nu,rho,rooted=False):
 global MOM
 freq=k[..., :,None,None]*np.arange(2)[None,:,None]+l[..., :,None,None]*np.arange(2)[None,None,:]
 freq=(freq+pi)%(2*pi)-pi
 uni=np.sinc(n*freq/(2*pi))/np.sinc(freq/(2*pi)); wei=(np.sinc(L*freq/(2*pi))/np.sinc(freq/(2*pi)))**J
 MOM=np.moveaxis(np.stack([uni,wei],axis=-4),(-4,-3,-2,-1),(0,1,2,3))
 def fm(k,mu,which):
  A=add(*[(first_path(k,mu,o,which),1/24)for o in perms]);return add((meanZ(A,k0,l0,np.ones(n)/n),-1)),A
 global k0,l0;k0,l0=k,l
 a,u=fm(k,mu,0);b,v=fm(l,nu,1)
 r=add(*[(second_path(k,l,mu,nu,o),1/24)for o in perms])
 br=add((meanZ(add((r,1),(mul(u,moveXZ(b)),1),(mul(v,moveXZ(a)),-1)),k,l,np.ones(n)/n),-1))
 za=-meanX(a,k,l,w0);zb=-meanX(b,k,l,w0);zab=-meanX(br,k,l,w0)
 Z={(0,0,0,0):1}
 ac=add((a,1),(Z,za));bc=add((b,1),(Z,zb));brc=add((br,1),(Z,zab),(b,-za),(a,zb))
 pa=np.exp(1j*k[...,rho]*L);pb=np.exp(1j*l[...,rho]*L)
 def D(k):return np.expm1(1j*k*L)/(2j*np.sin(k/2))
 x={(ALL,0,0,0):D(k[...,rho])}if mu==rho else {}
 y={(0,0,ALL,0):D(l[...,rho])}if nu==rho else {}
 if mu==nu==rho:
  ka=k[...,rho];la=l[...,rho];d=D(ka+la)
  rc={(ALL,0,ALL,0):(d-np.exp(1j*la/2)*D(ka))/np.expm1(1j*la)-(d-np.exp(1j*ka/2)*D(la))/np.expm1(1j*ka)}
 else:rc={}
 AQ=add((ac,1-pa),(x,1));BQ=add((bc,1-pb),(y,1))
 Q2=add((brc,1-pa*pb),(rc,1),(mul(ac,y),-1),(mul(bc,x),1),(mul(add((ac,1),(x,1)),bc),pb),(mul(add((bc,1),(y,1)),ac),-pa))
 qa=meanX(AQ,k,l,w0);qb=meanX(BQ,k,l,w0);q2=meanX(Q2,k,l,w0)
 if rooted:
  ar=sum(ac.values());br1=sum(bc.values());br2=sum(brc.values())
  # (-h) Q (h' translated), including vector cross products
  q2+=(-1+pa*pb)*br2 + ar*qb-br1*qa -(-ar+qa)*(pb*br1)+(-br1+qb)*(pa*ar)
 return q2,qa,qb


def q2pair_all(k,l,a,b,rooted=False):
 global MOM
 freq=k[..., :,None,None]*np.arange(2)[None,:,None]+l[..., :,None,None]*np.arange(2)[None,None,:]
 freq=(freq+pi)%(2*pi)-pi
 uni=np.sinc(n*freq/(2*pi))/np.sinc(freq/(2*pi));wei=(np.sinc(L*freq/(2*pi))/np.sinc(freq/(2*pi)))**J
 MOM=np.moveaxis(np.stack([uni,wei],axis=-4),(-4,-3,-2,-1),(0,1,2,3))
 u=add(*[(first_path(k,mu,o,0),a[...,mu]/24)for o in perms for mu in range(4)])
 v=add(*[(first_path(l,nu,o,1),b[...,nu]/24)for o in perms for nu in range(4)])
 aa=add((meanZ(u,k,l,np.ones(n)/n),-1));bb=add((meanZ(v,k,l,np.ones(n)/n),-1))
 rr=add(*[(second_path(k,l,mu,nu,o),a[...,mu]*b[...,nu]/24)for o in perms for mu in range(4)for nu in range(4)])
 br=add((meanZ(add((rr,1),(mul(u,moveXZ(bb)),1),(mul(v,moveXZ(aa)),-1)),k,l,np.ones(n)/n),-1))
 za=-meanX(aa,k,l,w0);zb=-meanX(bb,k,l,w0);zab=-meanX(br,k,l,w0)
 Z={(0,0,0,0):1}
 ac=add((aa,1),(Z,za));bc=add((bb,1),(Z,zb));brc=add((br,1),(Z,zab),(bb,-za),(aa,zb))
 out=[]
 for rho in range(4):
  pa=np.exp(1j*k[...,rho]*L);pb=np.exp(1j*l[...,rho]*L)
  def D(t):return np.expm1(1j*t*L)/(2j*np.sin(t/2))
  x={(ALL,0,0,0):D(k[...,rho])*a[...,rho]};y={(0,0,ALL,0):D(l[...,rho])*b[...,rho]}
  ka=k[...,rho];la=l[...,rho];d=D(ka+la)
  rc={(ALL,0,ALL,0):a[...,rho]*b[...,rho]*((d-np.exp(1j*la/2)*D(ka))/np.expm1(1j*la)-(d-np.exp(1j*ka/2)*D(la))/np.expm1(1j*ka))}
  AQ=add((ac,1-pa),(x,1));BQ=add((bc,1-pb),(y,1))
  Q2=add((brc,1-pa*pb),(rc,1),(mul(ac,y),-1),(mul(bc,x),1),(mul(add((ac,1),(x,1)),bc),pb),(mul(add((bc,1),(y,1)),ac),-pa))
  qa=meanX(AQ,k,l,w0);qb=meanX(BQ,k,l,w0);q2=meanX(Q2,k,l,w0)
  if rooted:
   ar=sum(ac.values());br1=sum(bc.values());br2=sum(brc.values())
   q2+=(-1+pa*pb)*br2 + ar*qb-br1*qa -(-ar+qa)*(pb*br1)+(-br1+qb)*(pa*ar)
  out.append(q2)
 return np.stack(out,axis=-1)

from math import pi
from functools import lru_cache
L=3;J=6;kappa=1.;M=9
@lru_cache(None)
def aliases(M):return np.array(list(it.product(range(-(M//2),M//2+1),repeat=4)))
def w(x,M=L,pow=1):return (np.sinc(M*x/(2*pi))/np.sinc(x/(2*pi)))**pow
def f1(p,M):
 aa=aliases(M);q=(p+2*pi*aa)/M;B=w(q,M,1);b=np.prod(B,axis=1);f=M*b[:,None]**J*B*(-1.)**aa;return q,b,f
def gcov(p,M):
 q,b,f=f1(p,M);d=np.sum((2*np.sin(q/2))**2,axis=1);out=np.sum(f*f/d[:,None],axis=0)/M**4;w0=1
 while w0<M:
  _,_,ff=f1(p,w0);out+=np.sum(ff*ff,axis=0)/(kappa*w0**4);w0*=L
 return out
def Kdiag(p,M,base=False):
 gi=1/gcov(p,M);q=np.exp(1j*p)-1 if base else 2*np.sin(p/2);return np.diag(gi)-np.outer(gi*q,(gi*q).conj())/np.vdot(q,gi*q)


def A0all(p,M):
 q,b,f=f1(p,L);G=np.array([gcov(x,M)for x in q]);G0=gcov(p,M*L);d=1/G0;pc=2*np.sin(p/2);rho=np.dot(d,pc**2);K=Kdiag(p,M*L)
 bj=b**J;Gs=G.mean(axis=1);El=bj*Gs/np.sum(bj*bj*Gs)
 A=L**-4*(G*f)[:,:,None]*K[None,:,:]+(2*np.sin(q/2)*El[:,None])[:,:,None]*(d*pc)[None,None,:]/rho
 return q,A,f

# Gauge data definitions overwrite J,L consistently, prescribed local patch retained n/w0.
def plaq(mu,nu):
 e=np.eye(4);return [(mu,e[mu]/2,1),(nu,e[mu]+e[nu]/2,1),(mu,e[nu]+e[mu]/2,-1),(nu,e[nu]/2,-1)]
def priceCubicVec(links,K,A):
 out=0j
 for pos in it.combinations(range(len(links)),3):
  for pp in it.permutations(range(3)):
   sign=(-1)**sum(pp[i]>pp[j]for i in range(3)for j in range(i+1,3))
   v=-sign
   for j,a in zip(pos,pp):
    d,x,h=links[j]
    v=v*h*A[a][...,d]*np.exp(1j*np.einsum('...i,i->...',K[a],x))
   out=out+v
 return out
al=np.array(list(it.product(range(-L//2+1,L//2+1),repeat=4)))
assert len(al)==L**4
idx={tuple(a):i for i,a in enumerate(al)}
m3=np.array([[idx[tuple((-a-b+L//2)%L-L//2)]for b in al]for a in al])
def Tout(p,b,M=1):
 K=[];A=[];D=[]
 for i in range(3):
  qi,aa,f=A0all(p[i],M);K.append(qi);A.append(aa@b[i]);D.append(np.exp(1j*p[i]/2)*(Kdiag(p[i],M*L)@b[i])/kappa)
 # exact fine alias total zero modulo 2pi.
 assert np.max(abs(np.exp(1j*(K[0][:,None,:]+K[1][None,:,:]+K[2][m3]))-1))<1e-12
 Kx=[K[0][:,None,:],K[1][None,:,:],K[2][m3]]
 Ax=[A[0][:,None,:],A[1][None,:,:],A[2][m3]]
 inp=L**4*sum(np.sum(priceCubicVec(plaq(i,j),Kx,Ax))for i,j in it.combinations(range(4),2))
 Q={}
 for i,j in ((0,1),(0,2),(1,2)):
  Q[i,j]=np.sum(q2pair_all(K[i][:,None,:],K[j][None,:,:],A[i][:,None,:],A[j][None,:,:],False),axis=(0,1))
 noi=-kappa*(D[0]@Q[1,2]-D[1]@Q[0,2]+D[2]@Q[0,1])
 return inp+noi,inp,noi
import time
p=np.array([[.23,.31,.41,.53],[.17,-.19,.27,.13],[-.4,-.12,-.68,-.66]])
b=np.array([2j*np.sin(p[0]/2),[.2,.3,-.4,.5],[-.3,.1,.6,.2]])
t=time.perf_counter();res=Tout(p,b)
pred=np.dot(Kdiag(p[1],L)@b[1],2*np.cos(p[0]/2)*b[2])-np.dot(Kdiag(p[2],L)@b[2],2*np.cos(p[0]/2)*b[1])
print('first stationary actual T3 Ward',res,'pred',pred,'error',abs(res[0]-pred),'time',time.perf_counter()-t,flush=True)
assert abs(res[0]-pred)<1e-9
b[0]=[.1,.6,-.2,.4];t=time.perf_counter();res=Tout(p,b)
print('first stationary actual T3 general',res,'time',time.perf_counter()-t,flush=True)

```
Separate A0 matrix tests:
```python
import numpy as np,itertools as it
from math import pi
from functools import lru_cache
L=3;J=6;kappa=1.;M=9
@lru_cache(None)
def aliases(M):return np.array(list(it.product(range(-(M//2),M//2+1),repeat=4)))
def w(x,M=L,pow=1):return (np.sinc(M*x/(2*pi))/np.sinc(x/(2*pi)))**pow
def f1(p,M):
 aa=aliases(M);q=(p+2*pi*aa)/M;B=w(q,M,1);b=np.prod(B,axis=1);f=M*b[:,None]**J*B*(-1.)**aa;return q,b,f
def gcov(p,M):
 q,b,f=f1(p,M);d=np.sum((2*np.sin(q/2))**2,axis=1);out=np.sum(f*f/d[:,None],axis=0)/M**4;w0=1
 while w0<M:
  _,_,ff=f1(p,w0);out+=np.sum(ff*ff,axis=0)/(kappa*w0**4);w0*=L
 return out
def Kdiag(p,M,base=False):
 gi=1/gcov(p,M);q=np.exp(1j*p)-1 if base else 2*np.sin(p/2);return np.diag(gi)-np.outer(gi*q,(gi*q).conj())/np.vdot(q,gi*q)


def A0all(p,M):
 q,b,f=f1(p,L);G=np.array([gcov(x,M)for x in q]);G0=gcov(p,M*L);d=1/G0;pc=2*np.sin(p/2);rho=np.dot(d,pc**2);K=Kdiag(p,M*L)
 bj=b**J;Gs=G.mean(axis=1);El=bj*Gs/np.sum(bj*bj*Gs)
 A=L**-4*(G*f)[:,:,None]*K[None,:,:]+(2*np.sin(q/2)*El[:,None])[:,:,None]*(d*pc)[None,None,:]/rho
 return q,A,f
for M in [1,3,9]:
 p=np.array([.51,.39,.33,.21]);q,A,f=A0all(p,M);K=Kdiag(p,M*L)
 d1=np.linalg.norm(np.einsum('li,lij->ij',f,A)-(np.eye(4)-K/kappa))
 d2=max(np.linalg.norm(Kdiag(x,M)@A[i]-L**-4*f[i,:,None]*K)for i,x in enumerate(q))
 print(M,'exact A0 midpoint identities',d1,d2,flush=True);assert max(d1,d2)<1e-12

```

## Independent replay

All four embedded Python blocks were extracted and run on a separate lane, without changes to their code (only the Markdown fence repaired). The comparison-base H Ward identity agrees to 1.16e−16; complete first stationary T3 Ward identity has error 4.55e−16, reproducing .255893775932766 input + .0119628544123913 noise = .2678566303451573 total. The generic complex polarization reproduces +i .01228391361618007 within floating roundoff. Actual A0 midpoint matrix identities at M=1,3,9 have errors respectively at most 1.81e−16,1.33e−15,2.48e−15; second identity errors ≤6.47e−18. Bare comparison finite differences approach their cubic value quadratically as step shrinks. These are numerical checks of exact finite unmasked stationary algebra on specified geometry, not a proof of interacting conditioned P3, multiage source normalization or D01 completion.
