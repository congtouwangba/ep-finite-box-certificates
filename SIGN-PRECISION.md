# Optional full-box sign-precision regression

This additive check uses the original finite-box certificate at **H = 2^8192**, with all three coefficient bounds checked. For each of e and π, use the single dyadic cell

    [floor(2^m x) / 2^m, (floor(2^m x) + 1) / 2^m].

A triple's sign is certified only if its linear-form interval over the product of the cells excludes zero. The result is:

| Fractional bits m | Ambiguous global-sign classes | H²-scaled interval for U[1] (approximate) |
|---:|---:|:---|
| 24,579 | 1 | [−0.015427891071927, 0.136522490163661] |
| 24,580 | 0 | [0.060547299545867, 0.136522490163661] |

Zero-based `U[1]` is the original minimum class. Multiples are retained whenever they fit; only overall sign is identified. This is the **first precision for this particular nested-cell test** on this one finite box. It is not a bit-complexity lower bound for other methods, a claim about arbitrary heights, or an all-height separation theorem.

## Run

Python 3.11+ and the unmodified baseline fixture files are sufficient. No third-party packages or network access is needed. If the additive files are adjacent to the existing files, run:

    python3 sign-precision-regression.py > actual-sign-precision-output.json
    diff -u expected-sign-precision-output.json actual-sign-precision-output.json
    sha256sum -c SHA256SUMS.sign-precision

Otherwise pass `--fixture-dir /path/to/ep-finite-box-certificates`. For SHA-256 validation on macOS, use `shasum -a 256 -c SHA256SUMS.sign-precision`.

The regression is pinned to `b8192-certificate.json`, `independent-verifier.py`, and `expected-independent-output.json` from commit [3c36eefa](https://github.com/congtouwangba/ep-finite-box-certificates/tree/3c36eefaed8587284f28d87639704778f78d70df). It rejects different fixture bytes and requires the original independent verifier to match its tracked output byte-for-byte.

## Why the full box is covered

The directed factorial series and **both** identities for π, 16 atan(1/5) − 4 atan(1/239) and 4(atan(1/2) + atan(1/3)), isolate the same exact coordinate cells; the two exact affine endpoint calculations agree. The script checks that each finer coordinate cell lies inside the coarser one. It uses integers for the endpoint signs. In the expected JSON, each decimal-scaled endpoint is enclosed by an outward integer pair. The endpoint digest hashes the two exact signed decimal numerators, each followed by a newline, over the common denominator 2^m.

The independent verifier puts the H²-scaled runner-up above 0.4728876618464307. At 24,579 bits the maximum H²-scaled movement of any form anywhere in the coordinate cell, from the actual point, is exactly bounded by 2H³ / 2^m = 1/4. Therefore no class other than the minimum can reach zero. The minimum's exact coarser interval strictly straddles zero while its finer interval is strictly positive. All coarser dyadic cells contain the straddling cell; all finer cells lie inside the certifying cell. This also proves minimality for the specified test without rerunning lattice reduction.
