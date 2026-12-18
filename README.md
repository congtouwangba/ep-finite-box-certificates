# Exact finite-box certificates for a + b e + c π

This package certifies the smallest and second-smallest absolute values among nonzero integer triples with max(|a|, |b|, |c|) ≤ H. Triples differing only by overall sign are counted once; multiples are otherwise retained. All three coefficient bounds are checked.

For H = 2^8192 the two values, after multiplying by H², are enclosed respectively by

- (0.1192727761839419842580399899971119329090, 0.1192727761839419842580399899971119329091)
- (0.4728876618464307376706765978955328750168, 0.4728876618464307376706765978955328750169)

The same certificate independently gives the worst-case radius, in the maximum norm on perturbations of (e, π), at which the winner can first tie another triple. Its product with H³ is in (0.2817336267521165242518216998144959458198, 0.2817336267521165242518216998144959458199).

## Files

- PROOF.md: coverage proof, exact tie radius, and gap-dependent bit-complexity result.
- global-minimum-cofactor.js: generator, exact verifier and small-box self-tests.
- independent-verifier.py: independent verifier using different directed π series and a finer integer mesh.
- b8192-certificate.json: unimodular basis and two anchor coordinates. The large triples and every coverage bound are reconstructed from it.
- expected-self-test-output.json and expected-independent-output.json: replay references.
- SHA256SUMS: file-integrity checks.

## Run

Recent Node.js with BigInt and Python 3.11+ are sufficient. No third-party libraries, solver install or network access is required.

    node global-minimum-cofactor.js --test
    node global-minimum-cofactor.js --verify --summary < b8192-certificate.json
    python3 independent-verifier.py < b8192-certificate.json
    node global-minimum-cofactor.js '2^8192' > regenerated.json
    node global-minimum-cofactor.js --verify --summary < regenerated.json

The first test includes small actual brute-force comparisons and labeled synthetic near-ties. The two verifiers do not need to rerun lattice reduction. The large certificate's minimum check covers nine coordinate tuples; its independent nearest-wall check covers 21. A verifier with an insufficient precision or coverage budget fails rather than claiming an optimum.

## What rounding can change

Run `python3 rounding-regression.py` to see a full-box example using the exact nearest dyadic roundings of the actual constants. The reported minimizer for the rounded inputs matches the rigorously certified real winner at 24,572 fractional bits, switches to the real runner-up at 24,573, then switches to a third vector at 24,574. It returns to the real winner at each tested precision from 24,575 to 24,577 bits.

Rounding both constants is the only approximation in this replay. After that, integer cofactor bounds cover the full coefficient box and the score is computed exactly. This illustrates why a one-off match at lower precision is not a certificate. The previously verified nearest-wall radius guarantees that rounding both constants to the nearest dyadic at 24,577 fractional bits or more preserves the real winner. The regression does not alter the directed verifier or prove an all-height bound.

## Record changes up to 16 times the original height

Run `python3 record-ladder.py | diff -u record-ladder-expected.json -` to check the minimum for *every* integer height from $H=2^{8192}$ through $16H=2^{8196}$. This is a check of the first minimum only, not of the runner-up or the rounding-stability radius at the larger heights.

| Basis coordinates | Approximate height where it first wins | Approximate minimum times the original $H^2$ |
|---|---:|---:|
| `(0,1,0)` | $H$ (start of the test) | 0.119272776184 |
| `(1,3,0)` | $2.62143683869 H$ | 0.115069333295 |
| `(1,4,0)` | $3.19530224115 H$ | 0.004203442889 |

The exact entry height of each new row is the largest absolute coefficient of the triple obtained by multiplying its displayed coordinates by the stored certificate basis. The decimal heights above are not exact cutoffs. The same original $H^2$ is used in all three rows.

The checker reuses the published basis and needs no new lattice reduction. An upper bound from the original incumbent and directed bounds for the two constants enclose every possible improvement in one cofactor box of 33,915 integer tuples. It filters on the original coefficient bounds, groups equal entry heights, and compares disjoint directed intervals for the absolute residuals. It reports 39 candidate sign classes and exactly two record changes. This calculation does not extrapolate beyond $16H$.

## Limits

This verifies a finite box, not a bound for all H. The implementation enumerates a rigorously bounded cofactor box and caps large workloads. The separate polynomial bit-complexity result in PROOF.md uses fixed-dimensional integer feasibility and depends on the actual near-tie gap; it does not assert polynomial time in log H alone. No claim is made about asymptotic separation of e and π or novelty of lattice reduction.
