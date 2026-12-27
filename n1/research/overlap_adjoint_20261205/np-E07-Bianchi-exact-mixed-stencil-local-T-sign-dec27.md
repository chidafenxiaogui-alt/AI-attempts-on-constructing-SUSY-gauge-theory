# Bianchi row: exact mixed stencil, local affine-spin integral, and strict T sign
Signed OpenAI Dot Dot stationary Ward lane. Research-only. The decisive finite algebra and the indicated bare one-loop integral sign are exact. Application to the actual native stationary normalized coefficient requires the marked source/transfer proof in §5; no beyond-all-orders result or frozen score claimed.

Sources: Ward20 b329e53892664337843c780a5750c964309e57af (1),(5),(12),(17); Complete Breaking5a929d45142dc5b2042a37236fb186f63c0bc7cb §1,(6); Supercurrent c7243f773b7215c5e43a3654569860108ad099b8 §3(4),(7),(14); Rectangular99ccc444c8cc938df7160bc6f07061d8c77ef898 (3),(6),(7); Curved c538a7143c6f641ae5ad171ee5424b01d4a746b8; native Ends and Fixed orders auxiliary path law; November 693327be07b624cd7c98344da10f6c6bab533fbb (8.15)–(8.19),(8.35)–(8.37),(9.20),(9.21). Companion classical mixed-cubic transverse direction, product-current local target, energy jets and open-graph terminal-ray compensation.

## 1. Exact vanishing of the full linear Bianchi stencil and exact mixed symbol
Use link-centered Fourier amplitudes, h_i=2 sin(k_i/2), c_i=cos(k_i/2), s_i=sin k_i=h_i c_i. The literal clover first derivative is i c_r c_s(h_r a_s−h_s a_r). Central covariant derivative at the identity is multiplication i h_mu c_mu. Thus the full cyclic Bianchi sum C_{rs,mu}=nabla_mu^c F_rs+nabla_r^c F_smu+nabla_s^c F_mur has first derivative exactly zero for every momentum: the common c_r c_s c_mu multiplies the alternating product h∧h∧a. This is not just a small-momentum vanishing.

Let B be the lifted radial affine background with constant external F_rs, B_i(x)=1/2 sum_t F_ti x_t, evaluated at link centers. Fix distinct r,s,mu. The exact mixed derivative of the cyclic stencil is
 C2(B,a)(k)= (c_mu/2) { h_r c_s² [F_rs, h_mu a_r−h_r a_mu] + h_s c_r² [F_rs,h_mu a_s−h_s a_mu] }.
External F outside the triple contributes zero, and other F entries in the triple are cyclic relabelings. The symbol is real-even, transverse in the internal gauge slot under the full h-vector, and O(|F| |k|²) at zero. A direct derivation uses the four prescribed positively oriented clover loops: for signed edge amplitudes B_i,a_i their mixed logarithm is (1/2) sum_{i<j}([B_i,a_j]+[a_i,B_j]); the clover average gives 1/8 times this signed bilinear sum without the extra half. In the radial root frame B transport along mu from the root is zero, while the internal transport variation contributes −cos(k_mu/2)[F_rs,a_mu]. The centered difference of the mixed clover and these transport terms gives the displayed Laurent polynomial. The exact checker in §4 enumerates the integer half-lattice exponents and verifies all external planes and internal directions by coefficient equality. Gauge covariance independently gives transversality: the mixed gradient variation is zero because the full linear Bianchi stencil is identically zero.

Ward20 R_Bianchi=(1/2)sum_{r,s,mu} gamma^{r s mu} nabla_mu F_rs X equals the sum over increasing triples of gamma^{r s mu} C_{rs,mu} X (the factor 1/2 cancels the duplicate orientations). The actual breaking contribution is −R_Bianchi/(h t). Thus the first possible weak term is quadratic gauge × one spin, and at one-loop the only possible separated physical x−v trace is Q2(B,a) times the first physical open derivative in a. The Q3(B,a,a) E0 term and covariance-derivative Q2(a,a)E0 have a spin at exactly the profile site; their constant-curvature affine-spin and affine-profile moments coincide (complete principal flat E0 interpolation). The Q2(a,a) E'_B term vanishes even before this projection because the paired bare adjoint vector is zero by global color invariance. Gauge mean drift and b1 terms are absent. This is a physical relative trace statement about the complete source, not arbitrary individually reanchored records or their contact terms.

## 2. Explicit local affine-spin derivative
At the bare fine scale use Gamma=chir, W=sum_i(1−cos k_i), w=W−1, omega=sqrt(w²+sum_i s_i²), A=omega+w, D=omega+1, r_i=s_i/A. The native Wilson positive-sign occupied projector is P(k)=(1+Gamma (w+i gamma.s)/omega)/2, P(0)=P_-. Its hard upper diagonal d=A/(2omega); the lower graph R_f^dagger=−i gamma_{-+}.r. For an internal gauge plane wave in direction nu with outgoing momentum k+p and incoming p, the exact bare Wilson variation is
 delta H_nu(k+p,p)=Gamma[-i sin(p_nu+k_nu/2)+gamma_nu cos(p_nu+k_nu/2)] ad(T_a).
This follows from dT=e^{i(p+k/2)}ad(T_a) and dT^dagger=−e^{-i(p+k/2)}ad(T_a); no convention-changing factor two. The gapped projector derivative is
 delta P(k+p,p)P(p)=(1−P(k+p)) delta H(k+p,p) P(p)/(omega(k+p)+omega(p)).
Use a fixed physical minus spin input P(p)pi_-, whose derivative at p=0 is (i/2)gamma_{+-;kappa} on the minus slot. The surviving hard local lower open response is d(k+p)^-1 pi_- delta P(k+p,p)P(p)pi_-. Its affine-spin test is precisely (1/i)partial_{p_kappa} at zero after removing the common position phase in x−v. Relative scaling from coarse to fine derivatives cancels the 1/L with the current top normalization. In ordinary even Clifford products on the minus slot this local derivative is
 L_{nu kappa}(k) =
 [ c_nu sum_alpha r_{alpha,kappa}' gamma_alpha gamma_nu
   −delta_{nu kappa} (h_nu/2) (gamma.r) gamma_nu
   +delta_{nu kappa} c_nu I
   +((h_nu/2) gamma.r −c_nu gamma_nu) gamma_kappa/2 ] /D
 −[c_nu (gamma.r)gamma_nu +(h_nu/2)I] omega'_kappa/D².
This is obtained by direct differentiation: omega'(0)=0 for the soft incoming denominator, and the minus-minus input band derivative is zero. In particular the soft behavior is at worst |k|^-2.

The direct hard S^* term differentiates K_c(p)=R_c/(1+r_c²) at p=0, giving i gamma_{+-;kappa}/2 while K_c(0)=0. Thus no weighted terminal-ray moment. The native coordinate-order/path average converges in the summed local hard kernel to the unweighted oriented ray from the fine endpoint along direction nu; its half forward-minus-backward Abel sum is i/h_nu, and the first direction has probability 1/4. With the link orientation in Ward20 and S^* from fine endpoint to coarse anchor, this contributes (gamma.r) gamma_kappa/(8 h_nu) to the affine derivative. A reversal of the common ray orientation changes only this sign, and does not affect the T conclusion below. Near k_nu=0 the ray expression is interpreted through the actual summed kernel/Abel limit, not an absolute pointwise integrand. Finite q shells and the exponential local hard kernels justify that interpretation; raw Q2 has soft degree two, so Q2 G R_f is O(q^-1) and its unweighted ray sum has summable low-shell bound. Moving coarse t terms with hard undifferentiated S^* have rapidly filtered output aliases, and all direct hard local projector terms are included in L.

## 3. Exact T reduction and negative sign
Let external F=F_{01} and oriented triple (0,1,mu), mu=2 or 3. Write scalar Q_n for the coefficient of [F,a_n] in §1:
 Q_0=(c_mu/2)h0 h_mu c1², Q_1=(c_mu/2)h1 h_mu c0²,
 Q_mu=−(c_mu/2)(h0² c1²+h1² c0²), Q_tau=0.
The bare gauge covariance is G(k)=I/H, H=sum_i h_i², on the transverse source (Ward20 S_W=1/2 sum F² at quadratic order). Contract internal adjoint color: sum_b [F,T_b]·[T_b,X]=−C_A F·X; the additional raw Bianchi breaking minus sign gives +C_A. The coefficient relative to physical g²=4/beta is accordingly C_A times the spinor integral described here, with the original h,t current normalization canceling in the top read. There is exactly one mixed B,a derivative and one open a derivative, so no factor 1/2 on this crossed pairing.

Project the two current basis tensors of Supercurrent(7). For spin derivative kappa=0, S_0=-gamma_1 F01 and T_0=+gamma_1 F01. For kappa=2, S_2=gamma_0 gamma_1 gamma_2 F01 and T_2=0. Thus the T coefficient is the sum of the gamma_1 coefficient at kappa=0 and gamma_012 coefficient at kappa=2. The direct terminal-ray piece is S-only: in the contraction with Q_n/h_n and gamma.r, coordinate parity leaves only gamma_mu gamma_kappa, whence gamma^{01mu} gamma_mu gamma_kappa=gamma^{01}gamma_kappa. Both spectator triples have the same integral by signed symmetry. This proves its T contribution is exactly zero without needing its numerical sign or an absolutely integrable ray symbol before the convolution.

For the local piece put
 q_mu=Q_mu c_mu=−1/2 c_mu²(h0² c1²+h1² c0²),
 p0=Q_0 c0=1/2 s_mu s0 c1², p1=Q_1 c1=1/2 s_mu s1 c0²,
 K_i=partial_{k_i}(r_i/D)+1/(2D).
Let L_i^* = A'_i/(A²D)+omega'_i/(A D²), so r'_{j i}/D−r_j omega'_i/D² = delta_{ij} cos(k_i)/(AD)−s_j L_i^*. In the gamma_1 projection for an in-plane kappa=0, only gamma0 gamma_mu (+) and gamma_mu gamma0 (−) from gamma^{01mu} times the even matrix contribute. The result is
 Iin_mu=q_mu K0 + p0 s_mu L_0^* + Q_0(h0/2) r_mu/D .
In the projection with kappa=mu (the own spectator three-gamma coefficient) only the even identity component contributes:
 Iself_mu=q_mu K_mu −(p0 s0+p1 s1)L_mu^* −Q_mu(h_mu/2)r_mu/D .
For kappa=tau the other spectator, the relevant products gamma_mu gamma_tau (+) and gamma_tau gamma_mu (−) give Iother_mu=−q_mu K_tau. Terms proportional to sum Q_n h_n vanish exactly by transversality, including the h_n/2 factors in L.

For external F01 the T sum is 2 Iin_mu + Iself_mu + Iother_mu under integrated coordinate symmetry. Symmetrize in 0↔1. The L_i^* contributions combine as p0(s_mu L_0^*−s0 L_mu^*)+p1(s_mu L_1^*−s1 L_mu^*). Since
 s_mu L_i^*−s_i L_mu^* = s_i s_mu (cos k_i−cos k_mu)(1/(omega A²D)+1/(omega AD²)),
each integral is zero by swapping i and mu (the remaining c_j² is untouched). The leftover Q h/2 terms combine to −q_mu h_mu²/(AD). Thus the T integrand after full signed/axis permutation averaging is exactly
 Tloc(k) = (1/(12 H)) sum_{tau,mu distinct; {rho,sigma}=complement} q_mu [K_rho+K_sigma+K_mu−K_tau−h_mu²/(AD)],
 where q_mu=−1/2 c_mu²(h_rho² c_sigma²+h_sigma² c_rho²).
The 12 assignments simply symmetrize the integral of a single fixed expression; the external F pair is unordered and has the globally fixed increasing orientation. The gauge color factor +C_A is outside this scalar integral.

Here is a strict sign certificate. Put x_i=h_i²/4 in [0,1], so omega²=1+8 sum_{i<j} x_i x_j and 1≤omega≤7. Multiply minus the numerator sum of Tloc by the positive A² omega D². Algebraically reduce the resulting polynomial in omega modulo omega²−1−8 sum x_i x_j. It is P(x)+omega Q(x). The exact rational checker in §4 gives nonnegative tensor Bernstein coefficients of degree (4,4,4,4) for BOTH P+Q and P+7Q: all 625 coefficients are >=0, maxima respectively 4176 and 8880, so both polynomials strictly positive in the open unit cube. For any omega in [1,7], P+omega Q is their convex combination; hence Tloc(k)<0 wherever all x_i are interior, away from the isolated zero denominator at k=0. The local singularity is integrable by §2 and Q2 soft order. Therefore the exact bare integral of the T coefficient is strictly negative, and the relative bare Bianchi kappa_2/g_phys²= C_A integral Tloc is strictly negative. Informal midpoint quadratures N8,12,16 give about −0.02104,−0.02112,−0.02110 before C_A, corroborating but not proving the sign. No interval-certified numerical magnitude is asserted.

## 4. Exact finite Laurent and positivity checker (Python 3 + SymPy)
The following first checks the full mixed raw tensor; half coordinates are integer labels, Laurent variables are exp(i k_i/2), and all coefficients are integer multiples of 1/64. It checks all triples by coordinate covariance and all external planes/directions at triple 012 explicitly.

```python
from collections import defaultdict
import itertools, math
import sympy as S
def add(a,b,c=1):
    for k,v in b.items():
        a[k]=a.get(k,0)+c*v
        if a[k]==0: del a[k]
    return a
def prod(a,b):
    z={}
    for x,p in a.items():
        for y,q in b.items():
            k=tuple(i+j for i,j in zip(x,y))
            z[k]=z.get(k,0)+p*q
    return {k:v for k,v in z.items() if v}
def mon(i,z):
    a=[0]*4;a[i]=z
    return {tuple(a):1}
def scale(a,t): return {k:v*t for k,v in a.items() if v*t}
def Fv(r,s,i,j):
    return int(r==i and s==j)-int(r==j and s==i)
def clov(x,m,n,g,i,j):
    out={}
    paths=[[(m,1),(n,1),(m,-1),(n,-1)],
           [(n,1),(m,-1),(n,-1),(m,1)],
           [(m,-1),(n,-1),(m,1),(n,1)],
           [(n,-1),(m,1),(n,1),(m,-1)]]
    for path in paths:
        y=list(x);a=[];b=[]
        for d,z in path:
            mid=y[:];mid[d]+=z
            b.append(z*sum(mid[r]*Fv(r,d,i,j) for r in range(4)))
            a.append({tuple(mid):z} if d==g else {})
            y[d]+=2*z
        for r in range(4):
            for t in range(r+1,4):
                add(out,a[t],b[r]);add(out,a[r],-b[t])
    return out
def dc(mu,r,s,g,i,j):
    xp=[0]*4;xm=xp[:];xp[mu]=2;xm[mu]=-2
    out=add(clov(xp,r,s,g,i,j),clov(xm,r,s,g,i,j),-1)
    if mu==g:
        add(out,add(mon(mu,1),mon(mu,-1)),-32*Fv(r,s,i,j))
    return out
def cycle(mu,r,s,g,i,j):
    return add(add(dc(mu,r,s,g,i,j),dc(r,s,mu,g,i,j)),dc(s,mu,r,g,i,j))
def pair_expected(r,s,mu,g):
    # 64*(c_mu/2)[h_mu h_r c_s^2 a_r+
    # h_mu h_s c_r^2 a_s-(h_r^2 c_s^2+h_s^2 c_r^2)a_mu]
    c=lambda i:add(mon(i,1),mon(i,-1))
    h=lambda i:add(mon(i,1),mon(i,-1),-1) # actual h=(z-z^-1)/i
    if g==r:return scale(prod(prod(c(mu),h(mu)),prod(h(r),prod(c(s),c(s)))),-4)
    if g==s:return scale(prod(prod(c(mu),h(mu)),prod(h(s),prod(c(r),c(r)))),-4)
    if g==mu:
        z=add(prod(prod(h(r),h(r)),prod(c(s),c(s))),prod(prod(h(s),h(s)),prod(c(r),c(r))))
        return scale(prod(c(mu),z),4)
    return {}
for triple in itertools.combinations(range(4),3):
    a,b,c=triple
    for i,j in itertools.combinations(range(4),2):
        for g in range(4):
            actual=cycle(c,a,b,g,i,j)
            expected={}
            for r,s,mu in [(a,b,c),(b,c,a),(c,a,b)]:
                add(expected,pair_expected(r,s,mu,g),Fv(r,s,i,j))
            assert actual==expected,(triple,i,j,g,actual,expected)
# Polynomial certificate for minus 12H*Tloc times A^2 omega D^2.
x=S.symbols('x0:4');o=S.symbols('o')
u=[4*z for z in x]; b=[1-z for z in x]
ss=[4*z*(1-z) for z in x];co=[1-2*z for z in x]
w=2*sum(x)-1; A=o+w;D=o+1
Kn=[A*o*D*co[i]-ss[i]*(A+co[i])*D+
    S.Rational(1,2)*A*A*o*D-ss[i]*(w+co[i])*A for i in range(4)]
N=0
for tau in range(4):
    rest=[i for i in range(4) if i!=tau]
    for mu in rest:
        i,j=[z for z in rest if z!=mu]
        Q=S.Rational(1,2)*b[mu]*(u[i]*b[j]+u[j]*b[i])
        N+=Q*(Kn[i]+Kn[j]+Kn[mu]-Kn[tau]-u[mu]*A*o*D)
N=S.Poly(S.rem(S.expand(N),o**2-(1+8*sum(
    x[i]*x[j] for i in range(4) for j in range(i))),o),o)
for z,M in [(1,4176),(7,8880)]:
    p=S.Poly(N.nth(0)+z*N.nth(1),*x)
    assert all(max(m)<=4 for m,c in p.terms())
    vals=[]
    for k in itertools.product(range(5),repeat=4):
        val=sum(c*S.prod(S.Rational(math.comb(k[i],m[i]),
                                    math.comb(4,m[i])) for i in range(4))
                for m,c in p.terms() if all(m[i]<=k[i] for i in range(4)))
        vals.append(val)
    assert len(vals)==625 and min(vals)==0 and max(vals)==M
print("PASS exact mixed Laurent stencil and 1250 Bernstein sign coefficients")
```

## 5. Native stationary scope and the remaining actual transfer check
The linear stencil identically zero removes the earlier generated b1 cubic, both gauge-only mean drift and the second incoming graph derivative. There is only the grade-one two-gauge one-spin high class at startup. Its no-pair deterministic transfer has relative gap two by the complete raw radial-jet degree argument; a flat gauge pair into zero-gauge one-spin is color zero. At grade two its local one-gauge one-spin read arises from the same mixed open derivative. Earlier high two-gauge spin rows can have native high moments and profiles after transfer; their uniformly finite low-read contraction uses one smooth background direction and a single internal gauge pair. The direct hard comparison is unusually simple because the raw covector Q2(B,a) is *exactly transverse*. In the complete ideal centered joint Gaussian, acting on a raw covector (f_trans,0), the representative (a,0) with a=(I−A0Q)Gf solves q(a,0)=(f,0): KA0=Q^*K0, Q A0=I−kappa^-1 K0 and the frame equation q'^* Qa=0. The gauge-square inverse agrees modulo a fine gauge tangent. On the complete physical relative projection such a gauge change rotates the flat spin at the raw site; the affine spin/profile difference removes the common-site rotation term, and the companion raw cubic commutator is a gauge-only local spin term whose trace also vanishes. Therefore the ordinary unblocked covariance G acts on this transverse raw source, with the explicit correction −A0 QG (or its pole-cancelled X+Jlambda form in the companion transverse-direction note). At fixed hard aliases the correction is strongly filtered at both ends. At soft aliases the regular conditional inverse and local covariance are bounded by the actual flat energy/alias estimates; the intrinsic Q2(B,a) soft order, local q^-2 affine open singularity and unweighted ray sum give the candidate uniform small-ball estimate (at most q^-2 integrable). As with the product, do not infer arbitrary isolated hard delta S operator contraction from a smooth external A0 estimate: the moving coarse part is kept with its flat S output filter, and the adverse incoming row is only paired with the two-filter covariance correction or its decaying diagonal local trace. A complete common source radial gradient restoration and uniform soft estimate must still be checked in the actual native finite-grade model.

If these last-step source bounds and the earlier high-memory model comparison are established at the required common supports, the scalar grade-zero inverse gives the bare stationary Bianchi T limit with this strict sign. The present exact negative coefficient is a property of the specified literal bare one-loop hard/local integral, not independently a theorem of the physical nonperturbative normalization or of a nonzero beyond-all-orders effect. The full original E07.2 gate and canonical measured/coincident contacts remain held. Signed Dot stationary Ward lane.
Independent executable replay of the embedded exact Laurent and Bernstein oracle passed unchanged: all mixed stencil identities and 1250 rational Bernstein sign coefficients. This certifies the sign of the stated bare integral under the specified conventions. The actual normalized one-label stationary transfer, root-restored local source comparison and full measured E07 remain separate; no score change.
