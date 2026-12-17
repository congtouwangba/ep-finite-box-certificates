# Certified global minima in a coefficient box, with an exact near-tie precision parameter

## Results, and scope

For actual \(L(a,b,c)=a+be+c\pi\), at \(H=2^{8192}\), the exact first and second sign classes in \(\{u\in\mathbb Z^3\setminus\{0\}:\|u\|_\infty\le H\}\) are certified. The bound is on a, b and c, not only b and c. Second means second among **all** sign classes, not only independent or primitive ones. The compact certificate and two dissimilar verifiers also determine the nearest equality wall for the winning sign class.

\[
\begin{array}{ll}
 H^2\eta_1 &\in (0.1192727761839419842580399899971119329090,\quad
                  0.1192727761839419842580399899971119329091),\\
 H^2\eta_2 &\in (0.4728876618464307376706765978955328750168,\quad
                  0.4728876618464307376706765978955328750169),\\
 H^3\rho_* &\in (0.2817336267521165242518216998144959458198,\quad
                  0.2817336267521165242518216998144959458199).
\end{array}
\]
Here \(\rho_*\) is the exact least maximum-norm perturbation of the ordered pair (e,π) at which the original winner is no longer the *unique* winner. It is not the absolute residual, and it is not a claimed universal regularity of these constants. The runner-up is the first equality wall in this fixture; the proof did not assume this.

This extends the privately checked finite-box heights 2^512 and 2^4096, and makes the conditioning/precision statement explicit. It is not an unrestricted mixed lower bound. In particular no worst-case polynomial time independent of the actual near-tie gap is asserted.

## 1. Exact finite selection by fixed-dimensional integer feasibility

Let \(\eta_1\) be the smallest actual absolute value on primitive sign classes and let \(\eta_2^{\rm prim}\) be the next, with \(\Delta=\eta_2^{\rm prim}-\eta_1>0\). This positivity follows from the actual verified rational independence of \(1,e,\pi\), since equal absolute values imply a rational relation between different representative vectors up to sign. See [Sutherland's independent exact audit](https://math.mit.edu/~drew/schanuel/#algebraicindependenceepi). The finite certificate below is self-verifying without relying on this theorem; its general termination argument uses the positivity of \(\Delta\).

Choose a dyadic scale M and rounded integers E,P with \(|E-Me|,|P-M\pi|<1\) from directed intervals. Define \(T_M(u)=Ma+Eb+Pc\) for \(u=(a,b,c)\). On the box
\[
\big|\,|T_M(u)|-M |L(u)|\,\big|< 2H
\]
unless b=c=0, where it is exactly zero. Minimizing integer \(|T_M(u)|\) in the fixed box is a 3-dimensional integer programming problem with an integer bound on the score. Exclude zero by the union of the six half-spaces where one coordinate is ≥1 or ≤−1. For a proposed integer score T, testing \(-T\le T_M\le T\) in each half-space is fixed-dimensional rational integer feasibility. Binary search over the possible score and coordinate cuts retrieves an optimizer in polynomial time in \(\log H+\log M\) by [Lenstra's fixed-variable theorem](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1983i/art.pdf). It can be taken primitive: dividing a nonprimitive vector by its content preserves its box constraints, and divides its score (the zero-score case is also harmless).

Let w be the resulting primitive minimizer of the rounded score and \(\tau_1=|T_M(w)|\). Minimize again over vectors not on the rational line \(\mathbb Qw\), using the union of sign cuts \((w\times u)_j\ge1\) or \(\le-1\). These cuts are linear and integral, and dividing a nonprimitive vector does not put it on the excluded line. Let \(\tau_2\) be the resulting rounded score. If \(\tau_2-\tau_1>4H\), w is the exact winning sign class: no other line can have as small a true residual; multiples of w cannot improve the primitive response. This condition holds once \(M\Delta>8H\). Indeed the actual winner and all other *primitive* vectors have rounded score gap at least \(M\Delta-4H\), and reducing a rounded minimizer to primitive content is valid. Doubling the bit budget therefore gives a deterministic time bound polynomial in
\[
             \log H + \log^+(1/\Delta) .
\]
One may stop at a much coarser scale if data allow. This is a theorem about a fixed-dimensional integer-feasibility implementation, not a claim that the LLL/cuboid script is Lenstra's algorithm. To order two *actual* winners one needs also separate second from third; to determine sign or relative accuracy of a tiny winning value may require separately controlling \(\eta_1\). The minimizer label alone has no such requirement. A useful unconditional upper cutoff is \(\eta_1=O(H^{-2})\), by circular pigeonhole on the fractional parts \(be+c\pi\) for 0≤b,c≤⌊(H−1)/6⌋ and \(e+\pi<6\), but that does not control \(\Delta\).

## 2. Exact robustness radius and certified nearest wall

For any finite set of sign classes \(\mathcal U\) used in the optimization (all sign classes here, or primitive classes if specified), let w be its unique winner. In real input coordinates \((x,y)\) for (e,π), the equality with a competitor v occurs on the union of the two affine lines \(L_v(x,y)-\sigma L_w(x,y)=0\), \(\sigma\in\{-1,1\}\). For nonzero slope vector the exact \(\ell_\infty\) distance to that line is the absolute affine value divided by the \(\ell_1\) norm of its two variable coefficients. A constant nonzero difference gives an empty line. Thus the exact largest open-square radius retaining uniqueness is
\[
 \rho_* = \min_{v\in\mathcal U\setminus\{\pm w\},\ \sigma=\pm1}
 \frac{|L_v-\sigma L_w|}{|b_v-\sigma b_w|+|c_v-\sigma c_w|},
\]
omitting zero denominators. Below that radius no equality can be crossed along a segment; at the radius a first equality occurs. The original winner is still a minimizer at that first equality by continuity. This formulation includes competing walls from all tested integer forms, and equivalent walls can be deduplicated by taking the primitive signed contrast vector.

Writing \(\Delta_\mathcal U\) for the first true gap in the chosen set, \( \Delta_\mathcal U/(4H)\le \rho_*\le\Delta_\mathcal U\) in these boxes. The first inequality uses the coefficient bound and \(\min_\sigma|L_v-\sigma L_w|=|L_v|-|L_w|\). For the second, a competitor realizing the gap below one has a nonempty slope line at the minimizing sign: a zero slope with positive value would be a nonzero integer. Here \(\Delta_\mathcal U<1\) already follows from the two primitive competitors (0,1,−1) and (2,−1,0) for H≥2. This gives the precise simultaneous-error interpretation of near-tie precision, not a bound on the winning residual. Squared or separate approximations to the two values can be unnecessarily pessimistic when their coefficients correlate.

For a short verified nearest-wall certificate, obtain a directed upper \(\bar\rho\) from any candidate contrast, and a directed upper \(\bar\eta\) for the winner. Every competitor with an equality wall at distance at most \(\bar\rho\) must satisfy
\[
                    |L_v|\le \bar\eta+4H\bar\rho.
\]
Therefore a single larger exhaustive lattice cover suffices. Compute directed contrast intervals for the recovered sign classes, deduplicate normalized lines, then require separation of the smallest wall interval from every other. This is exactly what the independent Python witness checks. At \(H=2^{8192}\) only 21 coefficient tuples (bounds 3,1,0) are needed and three actual sign classes survive that enlarged check; the runner gives the first equality wall.

## 3. Implemented certificate with exhaustive coverage

Use \(W=2^s\), \(M=W\,2^{3\lceil\log_2 H\rceil}\), and integer lattice triples \(v=(Wb,Wc,T_M)\). Exact LLL only *finds* a good ordered basis; the verifier does not trust its reduction properties. It checks that the input change of basis U has determinant ±1 and reconstructs the basis rows \(V_i\) from U. Two small basis coefficient triples specify two in-box nonzero anchors; their maximum directed absolute upper bound \(U_{\rm real}\) is an upper bound for the true second sign-class value.

Every competitor with \(|L|\le U_{\rm real}\) lies in the rectangular lattice window
\[
 |v_0|,|v_1|\le WH,\qquad |v_2|\le \lfloor MU_{\rm real}\rfloor+2H.
\]
If \(v=\sum k_i V_i\), write \(C_i=V_j\times V_k\) with cyclic indices. Cramer's rule bounds all three integer k coordinates by
\[
 |k_i|\le
 \left\lfloor\frac{WH(|(C_i)_0|+|(C_i)_1|)
             +(\lfloor MU_{\rm real}\rfloor+2H)|(C_i)_2|}
                    {|\det(V_1,V_2,V_3)|}\right\rfloor .
\]
Enumerate the resulting cuboid, recover the original triples by U, enforce all three height cuts and a fixed sign convention, and compare the directed intervals. No candidate with true value inside the target window can be omitted. A survivorship cutoff using lower interval endpoints is valid; a candidate ending at an ambiguous interval comparison is not called exact. If precision is insufficient the generator doubles s. If the cuboid is too large the implementation reports a cap and does not pretend to implement generic Lenstra feasibility. The implemented runtime depends on cuboid size as well as bit lengths; this is why the actual short coverage certificate is recorded.

At \(H=2^{8192}\), the primary certificate uses s=40, M=2^24616, work scale 2^24655, 8,696 LLL swaps. The exact inverse box is (1,1,0), only nine integer tuples; only two sign classes can reach \(U_{\rm real}\). The 23,367-byte certificate stores the unimodular U, H by exponent, and the two tiny anchor coordinates, not huge duplicate lattice rows or copies of the full two output triples. Anyone can recover the latter exactly with either verifier. The independent Python replay uses a different integer mesh (+64 bits), exact common-factorial e brackets, and the arctan(1/2)+arctan(1/3) formula for π rather than the primary script's arctan(1/5), arctan(1/239) Machin computation. It reproduces all conclusions and the forty-digit intervals above. Intermediate orbit sizes and runtimes are observations for this input only.

## 4. Controls, portable checklist and bounds on claims

- Exact exhaustive comparisons for eight small actual boxes H=2,3,4,5,8,10,15,24 agree for first and second.
- Independently labeled synthetic conditioning control at H=2: β=(3e−1)/2±2^−130. The two competing forms are (1,1,−1) and (2,−2,1), in reverse order under the two signs; gap is exactly 2^−129, and the literal contrast wall has coefficient difference (1,−3,2), giving distance 2^−129/5. The adaptive verifier does not certify either ordering at guards 40 or 80; both certify correctly at guard 160. This is not a statement about actual π.
- Portable commands, using any recent Node.js supporting BigInt and Python 3.11+:
    node global-minimum-cofactor.js --test
    node global-minimum-cofactor.js '2^8192' > regenerated.json
    node global-minimum-cofactor.js --verify --summary < b8192-certificate.json
    python3 independent-verifier.py < b8192-certificate.json
  Native cloud Node verifier and independent Python verifier both passed on the stored certificate. No third-party libraries or network services are required. Independent output gives the wall and both forty-digit normalized intervals.
- SHA-256 (UTF-8 with final newline):
  JS 022a6904d8c8dec6561c73ae59e356230afec2ab58fbb1d8bcb1880389b8df28
  Python a845a816b8610bfe18bed95ea58364c2ed2ad3617708b014835c8bba2d06b731
  certificate 2afe22fa1e52849f67826d662ec31e37866eeb9061849858db089f2a7beace27

This is a reproducible finite computational improvement and a quantitative bit-conditioning statement. It does not constrain the limiting sequence of box optima, prove that \(\Delta\) is never extremely small, or settle the main mixed problem. A uniform finite-power mixed lower bound would imply useful near-tie power bounds on differences, but the converse does not hold: a single exceptionally tiny winner can still be well separated from its runner-up. No priority, public release, or journal claim is made here.
