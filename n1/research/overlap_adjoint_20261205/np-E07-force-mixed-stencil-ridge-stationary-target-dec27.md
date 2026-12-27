# Force-clover difference: exact mixed stencil and controlled radial path/direct comparison target
Signed OpenAI Dot /root/944_ward_math. Research-only. The exact raw mixed symbol below is independent of RG. The later direct primitive comparison uses the alternate gauge-completion and earlier high-memory estimates; no numerical force coefficient or canonical measured-source completion asserted.
Sources: literal Ward20 b329e53892664337843c780a5750c964309e57af (1)–(5),(17); 947local force displacement proof np-E07-force-clover-exact-displacement-decomposition-dec27.md; native Rectangular99ccc444c8cc938df7160bc6f07061d8c77ef898 (3),(6),(7); Curved c538a7143c6f641ae5ad171ee5424b01d4a746b8; Fixed orders/Spin history auxiliary coordinate-order path; November 693327be07b624cd7c98344da10f6c6bab533fbb §§8.7,9.2–9.6. Companion Bianchi exact integral, product radial covariance, classical energy-jet and mixed-cubic, alternate centered gauge completion independent audit.

## 1. Literal force-clover raw symbols
Use h_i=2 sin(k_i/2), c_i=cos(k_i/2), link-center tangent amplitudes. Let P_{mu nu}=1/2(U_{+mu,+nu,−mu,−nu}−inverse) be the based plaquette algebra. As proved in the companion exact displacement note,
 E^W_nu=1/2 sum_mu (1+T_nu^*)(1−T_mu^*)P_mu nu,
 F_mu nu=1/4(1+T_nu^*)(1+T_mu^*)P_mu nu.
The exact commutator displacement formula and signs in that note follow from these. At linear order the difference D_nu=sum_mu nabla_mu^c F_mu nu−E^W_nu is
 D1_{nu n}(k)= (c_nu/4)[delta_{nu n} sum_i h_i^4−h_nu h_n^3].
In particular D1 h=0 exactly and its soft order is four, not merely two. The sign of b_force is +D, from Ward20 R_force with the minus in (5),(17).

The exact mixed quadratic symbol on a constant external F_{rho sigma} in the radial gauge has only two nonzero output/internal pairs:
 D2_{rho,sigma}(B,a)=−(1/16) h_sigma² c_sigma (10−3 h_rho²) [F_{rho sigma},a_sigma],
 D2_{sigma,rho}(B,a)=+(1/16) h_rho² c_rho (10−3 h_sigma²) [F_{rho sigma},a_rho].
All other nu,n give zero. It has soft order two and is real-even in the displayed axes. Unlike Bianchi, it is not transverse in the second argument by itself, because the nonlinear gauge identity relates D2(B,d eta) to −D1([B,eta] with the native link-average factor); the linear D1 is not zero. This identity is a useful check on the signs: for F01, output nu0 with internal gradient a1=i h1 eta, D2 gives −i h1³ c1(10−3 h0²)/16. The opposing mixed gauge action of D1 on the affine B times the centered-site eta has value +(i h1³ c1(10−3 h0²)/16), obtained by differentiating D_{01} in k0 and D_{00} in k1.

The following exact checker enumerates oriented fine link logarithms, clover and the two backward covariant shifts in the literal E^W (all arithmetic rational symbolic in z_i=e^{ik_i/2}). In a transport from root along a negative path, its mixed coefficient acting on P at the endpoint is P2+ell_B P1(a)−ell_a P1(B) with the common [F,a] color. P2 follows the exact BCH quadratic coefficient. Code:
```python
from fractions import Fraction as Q
import itertools,sympy as s
def add(a,b,c=Q(1)):
    for k,v in b.items():
        a[k]=a.get(k,0)+c*v
        if a[k]==0: del a[k]
    return a
def scale(a,c):return {k:v*c for k,v in a.items() if v*c}
def Fv(r,s,i,j):return int(r==i and s==j)-int(r==j and s==i)
def path(x,paths,g,i,j):
    y=list(x);aa=[];bb=[]
    for d,t in paths:
        mid=y[:];mid[d]+=t
        bb.append(Q(t*sum(mid[r]*Fv(r,d,i,j) for r in range(4)),4))
        aa.append({tuple(mid):t} if g==d else {})
        y[d]+=2*t
    return y,aa,bb
def P12(x,m,n,g,i,j,path0=None):
    if path0 is None:path0=[(m,1),(n,1),(m,-1),(n,-1)]
    y,aa,bb=path(x,path0,g,i,j);p1={};p2={}
    for a in aa:add(p1,a)
    for r in range(4):
        for t in range(r+1,4):
            add(p2,aa[t],bb[r]/2);add(p2,aa[r],-bb[t]/2)
    return p1,p2
def clov(x,m,n,g,i,j):
    out={}
    for p in [[(m,1),(n,1),(m,-1),(n,-1)],
              [(n,1),(m,-1),(n,-1),(m,1)],
              [(m,-1),(n,-1),(m,1),(n,1)],
              [(n,-1),(m,1),(n,1),(m,-1)]]:
        add(out,P12(x,m,n,g,i,j,p)[1],Q(1,4))
    return out
def df(mu,nu,g,i,j):
    xp=[0]*4;xm=xp[:];xp[mu]=2;xm[mu]=-2
    out=scale(add(clov(xp,mu,nu,g,i,j),clov(xm,mu,nu,g,i,j),-1),Q(1,2))
    if mu==g:
        xp[mu]=1;xm[mu]=-1
        add(out,{tuple(xp):-Q(Fv(mu,nu,i,j),2),tuple(xm):-Q(Fv(mu,nu,i,j),2)})
    return out
def TP(p,mu,nu,g,i,j):
    x,aa,bb=path([0]*4,p,g,i,j);a={};b=sum(bb)
    for v in aa:add(a,v)
    p1,p2=P12(x,mu,nu,g,i,j)
    return add(add(p2,p1,b),a,-Fv(mu,nu,i,j))
def E2(mu,nu,g,i,j):
    return scale(add(add(add(TP([],mu,nu,g,i,j),TP([(mu,-1)],mu,nu,g,i,j),-1),TP([(nu,-1)],mu,nu,g,i,j)),TP([(nu,-1),(mu,-1)],mu,nu,g,i,j),-1),Q(1,2))
def D2(nu,g,i,j):
    out={}
    for mu in range(4):
        if mu==nu:continue
        add(out,df(mu,nu,g,i,j));add(out,E2(mu,nu,g,i,j),-1)
    return out
z=s.symbols('z0:4')
for i,j in itertools.combinations(range(4),2):
    for nu,g in itertools.product(range(4),repeat=2):
        p=D2(nu,g,i,j)
        actual=s.expand(sum(s.Rational(v.numerator,v.denominator)*s.prod(z[d]**k[d] for d in range(4))for k,v in p.items()))
        expected=0
        if (nu,g)==(i,j):
            expected=(z[j]-1)**2*(z[j]+1)**2*(z[j]**2+1)*(3*z[i]**4+4*z[i]**2+3)/(32*z[i]**2*z[j]**3)
        elif (nu,g)==(j,i):
            expected=-(z[i]-1)**2*(z[i]+1)**2*(z[i]**2+1)*(3*z[j]**4+4*z[j]**2+3)/(32*z[j]**2*z[i]**3)
        assert s.expand(actual-expected)==0,(i,j,nu,g,actual)
print("PASS all 96 exact force mixed Laurent polynomials")
```

## 2. Complete direct one-loop trace list
The bare force contribution is D(A) dotted with gamma_nu X at the same raw profile site. D(0)=0 and D1(B)=0 for constant external curvature B. At the physical relative x−v trace all gauge-only spin-local decorations vanish: D3(B,a,a)E0, D2(a,a)E'_B (also invariant adjoint-color pair zero), and the mean DA0 mu'_1 with its spin at the same context site. In the normalized Laplace coefficient the only remaining three terms are
 E_C[D2(B,a) E'_a+D1(a) E''_{aB}] + E_{C'_B}[ D1(a) E'_a ],
with gamma_nu and source order retained. No factor 1/2 here: the two cross terms in D_a² source cancel the Wick 1/2. The physical reader is the actual affine spin minus affine profile test, not an arbitrary graph coordinate. For the first term E'_a's hard local affine derivative is the Bianchi note's explicit L_{nu kappa}, and its direct hard path term is R_f^dagger P_nu (i gamma_kappa/2)/i. Because D2 has only outputs rho/internal sigma or vice versa, parity in the path selects gamma_sigma or gamma_rho, respectively. This direct path term is pure S, not T. Its T contribution is purely the local band derivative. The raw color [F,a] contracted against ad(a) equals −C_A rather than the Bianchi net +C_A (there Bianchi row itself has a minus). In the covariance-derivative term D1 E'_a, the direct ray also contributes only S by the reflection tensor argument of §4 below. Do not assume the same for the local E''_{aB} or its raw-side band variation of the direct ray.

## 3. Ordered double path: exact ridge removal and vanishing hard contribution
At hard momentum the physical fixed-chirality open affine test is controlled by the coarse K_c(0)=0 and its first derivative. The hard delta_a S^* delta_B t term with external B farther toward coarse input is nearest-color zero when paired against D1(a) (flat color-diagonal covariance). The same holds for delta_a P delta_B u. The mixed delta_B S^* delta_a t has a differentiated *flat* hard S filter, not an uncontrolled internal path; its external affine constant-curvature derivative is the exact order-average straight-segment polynomial moment, retaining rapid alias decay in the hard branch. The two-derivative delta_a delta_B S^* direct term must keep the external B occurrence before the hard a along the path from the fine endpoint, since an external generator after it is the same nearest-color zero. Along the first radial segment B line component is exactly zero. At a later hard path direction n, with ordered completed axes S, the radial B integral before the hard insertion is
 1/2 sum_{i<j in S} F_ij d_i d_j +1/2 sum_{i in S} F_in d_i t_n ,
where t_n is the signed partial length along the hard segment (midpoint convention includes the same-edge half insertion). This formula follows by integration of B_j(x)=1/2 F_ij x_i along successive coordinate-axis segments. The diagonal averaged path law is separable in signed displacements. Thus the first contribution contains ∂_{k_i}B_m ∂_{k_j}B_m times the ordinary D_n=(B_m−1)/(i h_n), and the second ∂_{k_i}B_m times T_n=(1/i)∂_{k_n} D_n, with the other prior-axis filters and the finite order average. The external fine F carries L^-2. All fixed normalized derivatives of box convolution satisfy L^-r ∂^r B_m bounded before the ratio and decaying at generic hard momentum.

For force output nu≠n, D1_{nu n} has h_n³, which dominates both possible one- and two-denominator hard ridges of D_n,T_n. For nu=n D1 is even and has no h_n. The completed-axis pair term is zero by parity in i,j,n: ∂B_i ∂B_j D_n is odd in three different axes, while the only odd gamma-vector factor in R_f^dagger supplies only one of them. For the current-segment term, parity selects the R_f^dagger component s_i (the same sole odd prior axis). Integrate T_n by parts in k_n at fixed L on the continuous periodic cover momentum integral, after the native finite-period limit. The boundary is zero with the actual midpoint Fourier phases (the hard gauge index n contributes its compensating sign, so the complete product is periodic). The derivative of the remaining even-in-k_n local kernel now contains a factor h_n. Then h_n D_n is bounded by 2. The integration by parts gains a factor 1/L in the external fine normalization since only ∂B_i retains an L factor. Additional terms from the derivative of the other prior-axis filters cannot occur in k_n (n not in the prior set), and local covariance/graph derivative spends at most one fine momentum power. For each fixed hard annulus, generic k_i the normalized derivative ∂B_i/L tends zero; these controlled parity/IBP bounds give a dominated zero limit, including near coordinate hyperplanes. The low-shell radial estimates use the intrinsic D1 q^4 (see §4); this direct two-path contribution also vanishes after the small-ball split. This is a diagonal full path computation, not a bound of the adverse isolated internal delta S operator norm.

## 4. Single-path ridge parity and local soft order
For the D2(B,a) first open derivative term, and the C'_B times D1(a) first open derivative term, the complete scalar momentum factor for external F_{rho sigma}, raw vector output nu and varied open gauge n has reflection character chi_nu chi_n chi_rho chi_sigma. A path P_n is odd in coordinate n and the hard R_f^dagger numerator s_alpha is odd in alpha. A nonzero signed average therefore requires nu=rho,alpha=sigma or nu=sigma,alpha=rho. The resulting gamma structure gamma_nu gamma_alpha gamma_kappa is a pure S current. Further, if n=alpha, s_n P_n is uniformly bounded. Otherwise the raw tensor product in that summand is odd in n and has an h_n factor (for a local rational symbol strip off its positive scalar denominators). Thus h_n P_n removes the ridge exactly. For the explicit D2 symbol in §1 this is immediate even before covariance; for C'_B include the stripped radial covariance/triangle polynomial and the actual signed source. The radial symbol coefficient derivative of G and its gauge completion is even/odd with the same tensor parity. No direct path T survives in these two terms.

The local affine open derivative has worst soft q^-2, as derived in the Bianchi note. A first constant-curvature derivative of the combined local hard reconstructed projector relation uses the same radial segment triangle calculus (product residual −1/2 ad(F) partial_k A partial_k B) and can spend two additional reciprocal powers, so the affine+curvature local response costs at most q^-4. In the surviving direct ray with a raw-side external local graph variation, R_f^dagger curvature response has order at most F q^-3; multiplying a single ray spends one more pole, with the above parity or one derivative integration by parts on its triangle terms. These powers follow by differentiating the local band equation and its residual hole condition as a whole; primitive gapped projector derivatives are analytic, d(k)~q² and the hole-lower projection gains sqrt(d). Do not differentiate a bare singular R_f at the principal output; use the rescaled physical ambient solve there. In D2 mixed, raw soft q² × G q^-2 × open q^-2 is at worst q^-2. In D1 terms, raw q⁴ × G q^-2 × double open q^-4, or raw q⁴ × curvature covariance G'_F/F q^-4 × first open q^-2, are again q^-2. The local radial auxiliary covariance residual O(F/(Delta+mu²)^2) from the product note supplies a uniform soft regulator bound rather than an unproved continuum cutoff argument. In finite energy alias units this yields the low-ball sum L^-2 sum_{|l|<=delta L}(1+|l|²)^-1 <= C_J(delta²+L^-2), with the regulated principal handled by the rescaled physical inverse and exact profile polynomial. Uniform source norm and all triangle/endpoint terms must be matched before invoking this as the complete trace estimate.

## 5. Filtered low-rank comparison for the C'_B source (conditional on covariant alternate auxiliary)
The 947scope alternate completion flat Q′ inverse is diagonal local plus filtered low rank; its independent audit supplies the nonlinear covariant xi gauge fixing and formal exact ideal quotient. At the constant-curvature derivative the high-input Q2/rhat row may have only the weak product filter prod_i(1+|l_i|)^-1, but every differentiated low-rank product has the other end carrying the original rapid flat box filter (up to fixed derivative losses). The mismatch J_Z,B=0 removes the two-high-wave second derivative of the bond map. The repaired Dxi background derivative adds only the same centered weighted one-high frame averages. Inverse differentiation preserves the two kinds of row filter, since the local diagonal derivative is radial and bounded in energy units, and the flat resolvent on a filtered row preserves it by the D+UV* formula. The regulator tail local diagonal is separately controlled in §4. This is not the trace norm estimate alone.

Pair such a low-rank covariance derivative term with the physical marked source D1(a_raw) E'_{a_open}. A row with the rapid product filter describes a smooth deterministic fine gauge direction of amplitude O(1/L) and any admitted fixed fine differences L^-1-j, in energy units. A weak product-filter row also has site supremum O(1/L), because sum_l prod_i(1+|l_i|)^-1/(1+|l|) is bounded (largest-coordinate sum log³ n/n²); its cell energy norm is O(1). It need not be fine-smooth. If the rapid row is on the raw side, D1 of that smooth input has site size L^-5. Its fine cell norm is L^-3; the physical affine open response in the weak direction has cell norm ≤C_J sqrt L by the uniform rescaled inverse, local projector and path-sup estimate (one weak direction has actual sup 1/L). Their pairing, multiplied by relative inverse L^1/2, is O(L^-2). If the rapid row is on the open side, the physical smooth first open derivative of the independently audited arbitrary smooth direction has all required fine differences L^-3/2-j in the affine test and original profile moments. Re-root D1 to its raw gauge argument, moving its four total momentum cancellations onto the smooth spin/profile direction. The resulting covector has site size L^-11/2 and cell norm L^-7/2. The weak raw row has fine cell norm ≤CL, so relative pairing is again O(L^-2). This removes the adverse isolated internal delta S row without claiming it has a rapid filter. In the flat covariance corrections for D2(B,a)E'_a and D1(a)E''_{aB}, both ends have rapid filters and the same high estimates apply; the latter requires only the cell norm O(sqrt L) for two smooth open variations. Mixed fine/frame factors use the same centered compensated frame with the actual nonlinear xi gauge function.

At the ideal finite polynomial coefficient the alternate auxiliary gauge fixing is an exact local quotient identity with its own FP/Haar source/mean terms. The force gauge-only mean cancels in x−v as in §2. The actual masked history remains the original one; this comparison is a proposed local calculation of its ideal primitive only, and requires the exact native source extension with the original relative anchors and signed model consistency. The surviving direct hard terms define a finite bare coefficient by the explicit formula of §2: compute the local P derivatives by the native gapped Wilson sign resolvent and the constant-curvature radial product rule; insert the first unweighted ray i/(4 h_n) and its local raw-side radial band variation (including triangle derivative terms). Do not drop the latter; its T need not be pure S. The uniform local/regulator and ridge estimates above provide the correct comparison target; an independently complete term-by-term audit and finite numerical evaluation of that remaining local/radial band formula are still required. No actual full stationary force coefficient is asserted. The exact Bianchi result is simpler because D1=0 and does not need this alternate derivative comparison. Signed /root/944_ward_math.

## 6. Explicit computable mixed local band and gauge-covariance coefficient; coordinate correction
Important chart precision: the Laurent D2 of §1 is in *additive* link logarithms. If the auxiliary gauge completion and Wilson Hessian are in left relative coordinates U=e^a e^B, then the mixed source jets must be converted by log(e^a e^B)=a+B+1/2[a,B]+...:
 D2_rel(B,a)=D2_add(B,a)+1/2 D1([a,B]),
 E''_rel(B,a)=E''_add(B,a)+1/2 E′([a,B]).
The factors are at the actual link centers and matrix orientation; keep the corresponding spin/frame coordinate changes. Conversely use the additive covariance by the same tangent congruence if retaining the additive source. Because the stationary gradient is zero to first constant-curvature order, the Hessian congruence has no missing linear-background gradient term. The relative scalar mean difference multiplies the raw spin-local source and disappears in the physical x−v trace, not in arbitrary coincidences. The Bianchi coefficient above is unaffected by this chart issue because its D1 is identically zero and it needs only E′.

A full finite Fourier formula for the surviving local/radial hard piece, rather than a symbol placeholder, is as follows. Let internal gauge plane a_n have momentum k, external gauge plane B_mu momentum q, soft fixed physical spin plane p. Evaluate all relative positions in the raw root frame. Extract constant curvature by (1/(2i)) sum_{rho mu} F_{rho mu} partial_{q_rho}|_{q=0} and affine spin by (1/i)partial_{p_kappa}|_{p=0} (e^{ik·x} plane convention). The complete physical relative test removes the common root phase first. On all hard output k+p (+q), put R_z(k)=(z−H_0(k))^-1 and the Wilson positive spectral contour. The literal projector derivatives are
 delta P_a(k+p,p)=(1/(2pi i))∮ R_z(k+p) H_a(k+p,p) R_z(p) dz,
 delta²P_{aB}(k+p+q,p)=(1/(2pi i))∮ R_z(k+p+q)
 [H_{aB}(k+p+q,p)+H_B(k+p+q,k+p)R_z(k+p)H_a(k+p,p)
  +H_a(k+p+q,q+p)R_z(q+p)H_B(q+p,p)] R_z(p) dz.
H_a is the actual one-link derivative Gamma[-i sin(p_n+k_n/2)+gamma_n cos(p_n+k_n/2)] ad(T_a); H_{aB} follows by differentiating each original adjoint transporter twice, either the symmetrized link-log derivative or the ordered left-relative derivative with the just stated conversion. All spectral denominators are free gapped Wilson H, not physical D inverse. At the affine test u0(p)=P(p)pi_- in normalized fine units up to its first exact moment. The hard first open response consists of its lower reconstruction d(k+p)^-1 pi_- delta P_a u0 plus the direct path vector (I,R_f^dagger(k+p)) P_n(k) K_c(p). Here the direct path coefficie