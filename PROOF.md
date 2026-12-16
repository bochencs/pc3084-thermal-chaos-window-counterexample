# Coherent transfer above the thermal chaos scale

## 1. Problem and results

Set $\hbar=k_B=1$. Consider extensive qubit Hamiltonians with interactions of bounded order, complete interaction graph and a bound on $\|[H,O_i]\|/\|O_i\|$ independent of system size for every one-site operator. For fixed temperature $T>0$, let $\beta=1/T$, $\rho=e^{-\beta H}/\operatorname{Tr}e^{-\beta H}$, $A(t)=e^{itH}Ae^{-itH}$ and

$$C_N(t)=\operatorname{Tr}(\rho^{1/2}[A(t),B]^\dagger\rho^{1/2}[A(t),B]).$$

The operational question in PC-003084 is whether a specified pair of disjoint one-site Hermitian contractions with $C_N(t)=a_N e^{\lambda_L t}(1+o(1))$ uniformly on a diverging early window, $a_N=\Theta(1/N)$ and vanishing endpoint signal must satisfy $\lambda_L\le 2\pi T$. The answer is **no**, even for logarithmic duration. All logarithms are natural. The exponent refers to the squared commutator, not its square root.

**Theorem 1 (elementary family).** For each fixed $T>0$ there is a sequence $H_N^{(T)}=4T(K_N+V_N)$ of order at most three, with $TN\le\|H_N^{(T)}\|\le5TN$ and $\|[H_N^{(T)},O_i]\|\le92T\|O_i\|$. Take $A=X_1,B=Z_2$. For $N\ge5$ let $n$ be maximal with $(n+1)^{2n^2}\le N$, $m=n^2$, and write $\tau=4Tt$. Then

$$C_N(t)=a_N f(\tau)^2,\qquad f(\tau)=(1+\sin(\tau/m))^m-(1-n\sin(\tau/m))^m,$$
$$e^{-6}/N\le a_N\le 1/N,\qquad
0\le 1-\frac{C_N(t)}{a_N e^{8Tt}}\le 4/n+2e^{-n/2}\quad(1\le\tau\le\sqrt n).$$

In particular $C_N(\sqrt n/(4T))\to0$ and $\lambda_L(T)=8T>2\pi T$.

**Theorem 2 (logarithmic duration).** With the same bounds, probes and exponent, a second sequence has uniform relative error tending to zero on $[1/(4T),d/(32T)]$, where $d=\lfloor\log N/6\rfloor$. Its duration is asymptotic to $\log N/(192T)$ and its supremum there is at most $2N^{-23/24}$. The exact transfer function is given in §5. The first nonempty interval occurs at $N_0=\lceil e^{48}\rceil=701673591209763173866$ ($d=8$, a singleton); positive length starts at $\lceil e^{54}\rceil$ ($d=9$). For either family one may take $K=0$ below the specified starting size, $N\ge2$.

The Hamiltonian sequence is indexed by temperature: $\beta H_N^{(T)}=4(K_N+V_N)$, so its Gibbs state is unchanged and only the clock changes. More generally $H=\alpha(K+V)$ gives rate $2\alpha$, lower prefactor $e^{-3\alpha/(2T)}/N$ and violation for $\alpha>\pi T$; equivalently $H=2\alpha(K+V)$ needs $\alpha>\pi T/2$. The ratio is unbounded as the fixed scale increases, not at a common fixed commutator bound.

## 2. From a trigonometric polynomial to spins

Suppose $u(\tau)=f(\tau)/(2\sqrt N)=\sum_{r=-q}^q b_r e^{-ir\tau/q}$ is real, $u(0)=0$, $L=\sum_r|b_r|\le1$, and $2q+3\le N$. On $2q+3$ coordinates take $D=\operatorname{diag}((r/q)_r,0,0)$ and

$$v_1=((\sqrt{|b_r|})_r,\sqrt{1-L},0),\qquad
v_2=((b_r/\sqrt{|b_r|})_r,0,\sqrt{1-L}),$$

with zero quotient at zero. Both squared norms equal $L+1-L$ and $v_1^*v_2=\sum b_r=0$. Thus $v_1^*e^{-i\tau D}v_2=u(\tau)$.

Starting with these two vectors, process every vector in list order. Project $Dv_j$ off the current list and append its normalized residual if nonzero. A zero residual skips only that append. Each step adds at most one vector, so $Dv_j$ belongs to the first at most $j+2$ vectors after the step. Finite dimension forces exhaustion; the span is invariant, hence reducing by Hermiticity. Represent the restriction in this basis and pad by zeros to size $N$. The resulting Hermitian contraction $h$ has bandwidth two by the column property and its adjoint. Restriction preserves all powers on the seeds, hence $(e^{-i\tau h})_{12}=u(\tau)$.

Put $p=|0\rangle\langle1|=(X+iY)/2$, $c_j=Z_1\cdots Z_{j-1}p_j$, $Q=\sum_j c_j^\dagger c_j$, and

$$K=\sum_{j,k}h_{jk}c_j^\dagger c_k,\qquad V=(Q-N/2)^2/N=I/4+\sum_{j<k}Z_j Z_k/(2N).$$

The on-site identities $p^2=0$, $pp^\dagger+p^\dagger p=I$ and anticommutation with $Z$ give the canonical anticommutation relations (CAR): distinct strings exchange with one minus sign. For $j<k$, $c_j^\dagger c_k=p_j^\dagger Z_{j+1}\cdots Z_{k-1}p_k$ since $p^\dagger Z=p^\dagger$. The diagonal is $(I-Z_j)/2$. No hopping cancels any $ZZ$ pair. At a site there are at most $1+2(2+3)=11$ ordered terms from $K$, each of norm at most one, and incident pair strength $(N-1)/(2N)$. The commutator triangle inequality gives the stated $4T\cdot23$ bound. Diagonalizing $h$ rotates the CAR modes and makes $K$ a sum of eigenvalues times occupation projections, so $\|K\|\le N$. Since $\|V\|=N/4$ and the vacuum has energy $N/4$ before rescaling, both norm bounds follow. In fact $\|K\|\le2q+3=o(N)$ here, so a half-filled basis state has energy $o(N)$ and the spectral width is extensive too.

## 3. The two thermal roots

Write $G=K+V$. Each hopping preserves number, hence $[K,V]=[B,V]=0$. The CAR give $[c_j^\dagger c_k,c_l]=-\delta_{jl}c_k$, so the Heisenberg equation under $K$ evolves $c_1$ by row one of $e^{-i\tau h}$. Only $c_2,c_2^\dagger$ have nonzero commutators with $B$, respectively $-2c_2,2c_2^\dagger$. Since $A=c_1+c_1^\dagger$ and $u$ is real,

$$[A(t),B]=2u(\tau)e^{i\tau V}(c_2^\dagger-c_2)e^{-i\tau V}.$$

Both thermal roots commute with $V$ and the number rotation $e^{i\pi Q/2}$, which sends $M=c_2^\dagger+c_2=Z_1X_2$ to $i(c_2^\dagger-c_2)$. Cyclicity therefore gives exactly

$$C_N(t)=4|u(\tau)|^2 R_N,\quad R_N=\operatorname{Tr}(\rho^{1/2}M\rho^{1/2}M),\quad a_N=R_N/N.$$

In a $G$ eigenbasis with energies $E_i$ and probabilities $p_i\propto e^{-4E_i}$, $R_N=\sum_{ij}\sqrt{p_i p_j}|M_{ij}|^2\le1$ by AM–GM and unit row and column squared norms. The weights $p_i|M_{ij}|^2$ sum to one. Jensen for $e^{-2(E_j-E_i)}$ gives

$$R_N\ge e^{-2\operatorname{Tr}\rho(MGM-G)}\ge e^{-6}.$$

Indeed the mean gap equals that trace. A linear annihilator with coefficient vector $w$ has norm at most $\|w\|_2$ by its anticommutator with its adjoint. Thus $\|[K,M]\|\le2$ by the second row norm. The bit flip changes $V$ by at most $(N-1)/N$ since adjacent charge values differ in energy by $|2Q+1-N|/N$ for $0\le Q<N$. Hence $\|MGM-G\|\le3$. For general scaling replace 2 in the Jensen exponent by $\beta\alpha/2$.

## 4. Elementary transfer

Use $q=m$. For $n=1$ the dimension is five; otherwise $N\ge4^m\ge1+3m\ge2m+3$. Write $\|\cdot\|_F$ for the sum of absolute Fourier coefficients, submultiplicative by convolution. The sine has norm one. Thus $f(0)=0$ and $\|f\|_F\le2^m+(1+n)^m\le2\sqrt N$.

On $1\le\tau\le\sqrt n$ put $s=\sin(\tau/m)$. The alternating sine estimate gives $0\le ns\le\tau/n\le1$, $\tau-\tau^3/(6m^2)\le ms\le\tau$ and $ms^2\le1/n$. Thus $m(s-s^2)\ge\tau-2/n$ and $mns\ge n/2$. The tangent inequality implies $(1+s)e^{-s+s^2}\ge(1+s)(1-s+s^2)=1+s^3$ and $1+s\le e^s$, $1-ns\le e^{-ns}$. Powering nonnegative bases gives

$$e^{-2/n}-e^{-n/2}\le z=e^{-\tau}f(\tau)\le1.$$

Independently $z\ge0$ by base ordering, even at $n=1,2$. Hence $1-z^2\le2(1-z)\le4/n+2e^{-n/2}$. Maximality makes $n$ diverge and $\sup C_N\le e^{2\sqrt n}/N\to0$ by the defining size bound. This proves Theorem 1.

## 5. Logarithmic transfer

Use $q=d$, $a=1+1/(2d)$, $x=\sin(\tau/d)$ and the Chebyshev polynomials $T_0=1,T_1(y)=y,T_{k+1}=2yT_k-T_{k-1}$. Define

$$F_d(x)=e^{d\arcsin x}=\sum_{k\ge0}c_k x^k,\qquad P_d(x)=\sum_{k=0}^d c_k x^k,\qquad
f_d(\tau)=P_d(x)-T_d(a-x)/T_d(a).$$

The recurrence and addition formulas give $T_d(\cos v)=\cos(dv)$ and $T_d(\cosh v)=\cosh(dv)$. In particular $T_d(a)\ge1$. Both terms at zero are exactly one, so $\sum b_r=0$ exactly. The bandwidth is at most one.

### Coefficients and norm budget

Integrating the binomial series for $(1-x^2)^{-1/2}$ gives $\arcsin x=\sum_{j\ge0}\binom{2j}{j}x^{2j+1}/(4^j(2j+1))$. Exponentiation preserves nonnegative coefficients; the linear term alone contributes $d^k/k!>0$. Differentiating gives $(1-x^2)F_d''-xF_d'=d^2F_d$, hence $c_0=1,c_1=d$ and $c_{k+2}=(d^2+k^2)c_k/((k+1)(k+2))$. Monotone passage to $x=1$ gives $P_d(1)\le e^{\pi d/2}$.

In fact **both separate Fourier norms are exact**:

$$\|P_d(\sin\theta)\|_F=P_d(1),\qquad
\|T_d(a-\sin\theta)/T_d(a)\|_F=T_d(a+1)/T_d(a).$$

For the first, shift sine to cosine; powers of cosine have nonnegative Fourier coefficients. For the second, shift minus sine to cosine. The $d$ distinct roots $\cos((2j-1)\pi/(2d))$, $1\le j\le d$, all lie below $a$. Factoring with positive leading coefficient gives only positive coefficients in $T_d(a+z)$. In both shifted series the norm therefore equals the value at angle zero. For the difference itself, if $p_k=[x^k](P_d(x)-T_d(a-x)/T_d(a))$, its exact norm is

$$\sum_{r=-d}^d\left|\sum_{k\ge |r|,\ k-r\ {\rm even}}^d p_k 2^{-k}\binom{k}{(k-r)/2}\right|,$$

since the omitted phase is $i^r$ in the negative-frequency convention.

For a simpler certificate let $S_k=\|T_k(a-\sin\theta)\|_F$. Then $S_0=1,S_1\le5/2$, and $S_{k+2}\le5S_{k+1}+S_k$. Induction gives $S_k\le6^k$ since $31\le36$. As $e^{\pi/2}<6$ and $\log6<3$,

$$L\le(e^{\pi d/2}+6^d)/(2\sqrt N)<6^d/\sqrt N<1.$$

Indeed $d\le\log N/(2\log6)$ suffices for the weak budget. Here $N\ge e^{6d}\ge1+6d\ge2d+3$ for $d\ge1$.

**Sharp asymptotic cutoff for this norm test.** For $d=\lfloor c\log N\rfloor$, $c>0$, the largest admissible constant for eventual $L\le1$ is $1/(2\log(2+\sqrt3))$. To see this put $b=\operatorname{arcosh}2=\log(2+\sqrt3)$. Evaluation at $1/\sqrt2$ bounds $P_d(1)\le e^{d(\pi/4+(\log2)/2)}$, with exponent strictly below $b$ (e.g. $\pi/4<0.8,\log2<0.7,b>1.2$). The derivative of arcosh is bounded near 2, and $\operatorname{arcosh}(1+1/(2d))=d^{-1/2}+O(d^{-3/2})$ by $2\operatorname{arsinh}(1/(2\sqrt d))$. Hence the exact second norm is $\exp(bd-\sqrt d+O(1))$. Triangle and reverse triangle give the same asymptotic form for $\|f_d\|_F$. Subtracting $\tfrac12\log N+\log2$ in the logarithm proves the cutoff, including equality. The choice $1/6$ retains a simpler finite-size bound.

### Uniform approximation and endpoint

On $1\le\tau\le d/8$, monotonicity and $\sin(1/d)\ge(1-1/(6d^2))/d$ imply $1/(2d)\le x\le1/8$, so $7/8\le a-x\le1$. Also $\arcsin(\sin(\tau/d))=\tau/d$ exactly. Using $2\operatorname{arsinh}(1/(2\sqrt d))$ and bounding the integrand $(1+v^2)^{-1/2}$ from below by its endpoint value yields $\operatorname{arcosh}a\ge1/\sqrt{d+1/4}\ge1/\sqrt{2d}$. Therefore

$$|T_d(a-x)/T_d(a)|\le 1/T_d(a)\le 2e^{-\sqrt{d/2}}.$$

Positivity gives the exact remainder and a uniform estimate:

$$0\le e^\tau-P_d(x)=\sum_{k>d}c_k x^k\le (2x)^{d+1}\sum_{k>d}c_k 2^{-k}\le 4^{-d-1}e^{\pi d/6}=\tfrac14(e^{\pi/6}/4)^d.$$

The base is about $0.422022949$, strictly below $0.423$ (use $\pi<22/7$ and bound $e^{11/21}$ by its degree-six sum plus $(11/21)^7/(7!(1-11/168))$). With $\delta_d=e^{-1}(0.423^d/4+1/T_d(a))$ we have $|e^{-\tau}f_d-1|\le\delta_d$, hence absolute normalized squared error at most $\delta_d(2+\delta_d)\to0$. Already for $d\ge8$, $\delta_d\le(1/4+2e^{-2})/e<1/4$, so $(1+\delta_d)^2<2$. Consequently

$$\sup C_N\le2e^{d/4}/N\le2N^{-23/24}.$$

This proves Theorem 2. The ceiling values can be checked by summing the exponential series through term 220 and bounding the remainder at $s=48,54$ by $s^{221}/(221!(1-s/222))$.

## 6. Numerical and formal verification

The verifier expands the polynomial and its cosine spectrum over rational numbers before inserting phases. It tests the zero sum by symmetry for odd frequencies and signed addition for even ones. The spin matrices are assembled directly from Pauli words. For $j<k$, writing $S$ for the intervening $Z$ string, the contribution of $h_{jk}=v+iw$ and its conjugate is

$$\tfrac12 v(X_j S X_k+Y_j S Y_k)+\tfrac12 w(Y_j S X_k-X_j S Y_k).$$

Full numerical diagonalization of $G$ gives both Gibbs roots and the time evolution. The trace is evaluated as $\sum_{ij}\sqrt{p_i p_j}|[A(t),B]_{ij}|^2$ and compared with $R f^2/D$ at $\tau=-1.1,0,0.37,1,1.4,2.3,\pi q,4.7,6.1$. Here $D$ denotes the normalization size, not a matrix. The elementary runs use $n=1$ and $D=N=5,6,7,8$; maximum absolute discrepancy $9.992007221626409\times10^{-16}$. The second family uses $(d,N,D)=(1,5,5),(2,8,8),(3,9,65659970)$; maximum $1.9984014443252818\times10^{-15}$. These are finite transfer tests with degrees fixed independently of the logarithmic rule. At $d=3$ the nine-spin test uses $D=\lceil e^{18}\rceil$ for the amplitude but the nine-spin interaction and thermal state. It tests neither a thermal trace on $D$ spins nor a nonempty asymptotic interval. Exact diagonalization here means no Hilbert-space truncation, not exact floating-point arithmetic.

At $n=2,N=6561$ the verifier retains the eleven original spectral coordinates. Each nonzero eigenvalue has nonzero seed overlap (expand $12x-18x^2+36x^3-15x^4$ in cosine powers); its spectral projector is a polynomial in the diagonal matrix. Thus only zero modes can have been removed, and reinstating them in place of padding is unitary equivalence fixing the seeds. For a bit vector $b$ of these occupations and $j$ occupied spectators, set

$$W(b,j)=\exp[-2(b\cdot E+(|b|+j-N/2)^2/N)],\quad g_j=\binom{N-11}{j},$$

where $E$ is the vector of one-particle energies. Each term of $M$ flips one mode, with squared amplitude $|(v_2)_k|^2$; the two directions contribute equally. Hence

$$R=\frac{2\sum_{k,b:b_k=0,j}|(v_2)_k|^2g_j W(b,j)W(b+e_k,j)}{\sum_{b,j}g_jW(b,j)^2}.$$

Common scaling of multiplicities cancels. This gives $R=0.8963677559177952$ and $C_N(1/(4T))=0.0007583777259578398$.

The 110-digit decimal calculations use 1,001 equispaced samples including both endpoints (one at $d=8$), a 40-term sine series and the scalar recurrences. They cancel $R/N$ and measure $|e^{-2\tau}f^2-1|$. The maxima decrease from $0.06028346019570$ to $0.0002441105147383$ for $n=16,256,4096$, and from $0.08560565546846$ to $0.00001611849689918$ for $d=8,16,32,64,128$. The complete table is in README.md. Uniformity follows from §§4–5, not sampling.

Lean 4.35.0 checks twelve ordered-ring results. `lowerBase`, `powerOrder`, `transfer` and `squaredError` give the elementary algebra (insert $z$ and loss $2/n+e^{-n/2}$). `thermalTangent`, `thermalSum`, `thermalJensen` and `thermalUpper` give finite weighted Jensen and scalar AM–GM. `chebyshevBound` uses the scalar recurrence inequality, with the relaxed first bound $5$. `coefficientNonneg` uses the positive two-step multiplier from §5. `seriesOrder` and `geometricTail` compare finite nonnegative polynomial tails: use the list starting at $c_{d+1}$, radius $1/2$, ratio $1/4$, start $d+1$, then pass to the convergent limit mathematically. Exponential laws are explicit hypotheses. The matrix construction, analytic identities, real instantiation and limits are proved here, not mechanized. Each printed axiom list is exactly `propext`, `Classical.choice`, `Quot.sound`.

## 7. Interpretation and related work

The two-root regulator matters. Put $U=A(t)B$, $r=\rho^{1/2}$, $D_t=\operatorname{Tr}(rU^\dagger rU)$ and $F(t)=\operatorname{Tr}(rUrU)$. Expansion and cyclicity give $C=2D_t-2\Re F$. For $z=t+i\sigma$, replace $A(z)$ by $\rho^{\sigma/\beta}A(t)\rho^{-\sigma/\beta}$. In $F(z)$ the alternating powers of $\rho$ are $1/2+\sigma/\beta$ and $-\sigma/\beta$, each twice. On $-\beta/2\le\sigma\le0$ they are nonnegative and sum to one, so trace Hölder bounds $|F(z)|$ by one: each power $p$ has Schatten $1/p$ norm one, with operator norm at zero. The equally spaced four-root correlator is on the centerline; the measured difference uses the boundary. A centerline derivative estimate alone does not bound that difference.

The growth comes from cancellation of bounded-frequency amplitudes. Only $O(q)$ modes participate in the hopping; every padded site's $Z_j$ is conserved, so $[A(t),Z_j]=0$ there. In Theorem 2 even $\sup_{t\in\mathbb R} C_N(t)\le4L^2\le4N^{(\log6)/3-1}\to0$. In Theorem 1 along $N=(n+2)^{2(n+1)^2}-1$, the all-time bound $4(n+1)^{2n^2}/N$ likewise tends to zero. Thus logarithmic duration does not imply saturation. No typical-pair or macroscopic scrambling claim follows. A universal bound needs some further restriction excluding these examples; this does not prove that any particular ergodicity, factorization or spreading condition is individually necessary or sufficient.

1. J. Maldacena, S. H. Shenker and D. Stanford, *A bound on chaos*, JHEP **08** (2016) 106, doi:10.1007/JHEP08(2016)106. Their conditional argument uses a regulated correlator and factorization estimates beyond this pair test.
2. N. Tsuji, T. Shitara and M. Ueda, *Bound on the exponential growth rate of out-of-time-ordered correlators*, Phys. Rev. E **98** (2018) 012216, doi:10.1103/PhysRevE.98.012216. Their growth hypothesis extends across a family of regularizations, not just this trace.
3. T. Xu, T. Scaffidi and X. Cao, *Does Scrambling Equal Chaos?*, Phys. Rev. Lett. **124** (2020) 140602, doi:10.1103/PhysRevLett.124.140602. Their semiclassical mechanism uses unstable fixed points, distinct from the coherent transfer here.
