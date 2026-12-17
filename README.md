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

## Limits

This verifies a finite box, not a bound for all H. The implementation enumerates a rigorously bounded cofactor box and caps large workloads. The separate polynomial bit-complexity result in PROOF.md uses fixed-dimensional integer feasibility and depends on the actual near-tie gap; it does not assert polynomial time in log H alone. No claim is made about asymptotic separation of e and π or novelty of lattice reduction.
