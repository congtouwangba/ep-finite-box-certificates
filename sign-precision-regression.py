#!/usr/bin/env python3
"""Optional sign-precision regression for the pinned H=2^8192 certificate."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys


H_EXP = 8192
COARSE = 24579
FINE = 24580
WORK_BITS = 24645
FIXTURES = {
    "b8192-certificate.json": "2afe22fa1e52849f67826d662ec31e37866eeb9061849858db089f2a7beace27",
    "independent-verifier.py": "a845a816b8610bfe18bed95ea58364c2ed2ad3617708b014835c8bba2d06b731",
    "expected-independent-output.json": "1aad5982f8f110f3e6fc2c3b6c55ef9b161f3b88a3ddce10af6b3097882323ba",
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha256(data):
    return hashlib.sha256(data).hexdigest()


def load_and_verify(directory):
    files = {}
    for name, expected_hash in FIXTURES.items():
        data = (directory / name).read_bytes()
        require(sha256(data) == expected_hash, f"unexpected SHA-256 for {name}")
        files[name] = data
    certificate = files["b8192-certificate.json"]
    replay = subprocess.run(
        [sys.executable, "-I", "-B", str(directory / "independent-verifier.py")],
        input=certificate, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
        check=True, timeout=120,
    )
    require(replay.stdout == files["expected-independent-output.json"],
            "independent full-box verifier did not match its tracked output byte-for-byte")
    result = json.loads(replay.stdout)
    runner_lower = int(result["normalized_times_1e40"][1][0])
    return json.loads(certificate), runner_lower


def e_bounds(scale):
    # At the first omitted index n, scale/n! < 1; the entire scaled tail is < 2.
    n, factorial, total = 0, 1, 0
    while (term := scale // factorial):
        total += term
        n += 1
        factorial *= n
    require(n >= 2, "working precision too low for factorial tail bound")
    return total, total + n + 2


def atan_bounds(scale, q):
    # Directed intervals for individual terms; alternating remainder < 1 unit.
    j, power, lo, hi = 0, q, 0, 0
    while (term := scale // ((2 * j + 1) * power)):
        if j % 2:
            lo -= term + 1
            hi -= term
        else:
            lo += term
            hi += term + 1
        j += 1
        power *= q * q
    return (lo - 1, hi) if j % 2 else (lo, hi + 1)


def pi_bounds(scale):
    five, two_three_nine = atan_bounds(scale, 5), atan_bounds(scale, 239)
    first = (16 * five[0] - 4 * two_three_nine[1],
             16 * five[1] - 4 * two_three_nine[0])
    two, three = atan_bounds(scale, 2), atan_bounds(scale, 3)
    second = (4 * (two[0] + three[0]), 4 * (two[1] + three[1]))
    return first, second


def cell(bounds, bits):
    step = 1 << (WORK_BITS - bits)
    lo, hi = (x // step for x in bounds)
    require(lo == hi, f"working bounds do not isolate a cell at {bits} bits")
    return lo


def endpoints(row, bits, e_cell, pi_cell):
    a, b, c = row
    z = (a << bits) + b * e_cell + c * pi_cell
    return z + min(b, 0) + min(c, 0), z + max(b, 0) + max(c, 0)


def scaled_endpoint(numerator, bits):
    # For the endpoint numerator / 2**bits, bound 10**15 * H**2 times it.
    p = numerator * 10**15
    q = 1 << (bits - 2 * H_EXP)
    return [p // q, -(-p // q)]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fixture-dir", type=Path, default=Path(__file__).resolve().parent,
                        help="directory containing the original pinned fixture files")
    args = parser.parse_args()
    try:
        certificate, runner_lower = load_and_verify(args.fixture_dir.resolve())
        require(certificate["heightPowerOfTwo"] == H_EXP, "unexpected certificate height")
        H = 1 << H_EXP
        row = tuple(map(int, certificate["U"][1]))
        require(len(row) == 3 and row[0] > 0 and row[1] < 0 < row[2]
                and max(map(abs, row)) <= H, "unexpected sign or height of U[1]")
        require(FINE == COARSE + 1, "precision levels must be adjacent")
        scale = 1 << WORK_BITS
        e = e_bounds(scale)
        pi_first, pi_second = pi_bounds(scale)
        cells = []
        pairs = []
        for bits in (COARSE, FINE):
            E, P1, P2 = (cell(iv, bits) for iv in (e, pi_first, pi_second))
            require(P1 == P2, "the two identities disagree on the pi cell")
            end = endpoints(row, bits, E, P1)
            second_corners = [(row[0] << bits) + row[1] * (E + de) + row[2] * (P2 + dp)
                              for de in (0, 1) for dp in (0, 1)]
            require(end == (min(second_corners), max(second_corners)),
                    "the two identities disagree on the exact affine endpoints")
            cells.append((E, P1))
            pairs.append(end)
        require(tuple(x // 2 for x in cells[1]) == cells[0], "coordinate cells are not nested")
        old_lo, old_hi = pairs[0]
        new_lo, new_hi = pairs[1]
        require(2 * old_lo <= new_lo <= new_hi <= 2 * old_hi,
                "linear-form cells are not nested")
        require(old_lo < 0 < old_hi and 0 < new_lo <= new_hi,
                "there is no strict crossing-to-positive transition")

        # 2H * 2**(-COARSE) is the largest possible full-cell change of a form.
        # Scale by H**2 to compare it to the independently certified runner-up.
        margin_exponent = COARSE - 3 * H_EXP - 1
        require(margin_exponent >= 0, "invalid normalization exponent")
        require((runner_lower << margin_exponent) > 10**40,
                "runner-up lower bound does not dominate the full-cell change")

        # U[1]'s whole coarse interval has smaller modulus than the runner-up.
        # This identifies the anchor without relying on a truncated triple prefix.
        abs_upper = max(-old_lo, old_hi)
        require(abs_upper * 10**40 < (runner_lower << (COARSE - 2 * H_EXP)),
                "U[1] has not been identified as the minimum sign class")
        records = []
        for bits, (lo, hi) in zip((COARSE, FINE), pairs):
            records.append({
                "fractional_bits": bits,
                "full_box_ambiguous_sign_classes": int(lo <= 0 <= hi),
                "candidate_endpoint_signs": ["-" if lo < 0 else "+", "+"],
                "candidate_H_squared_endpoints_times_1e15": [
                    scaled_endpoint(lo, bits), scaled_endpoint(hi, bits),
                ],
                "exact_endpoint_numerators_sha256": sha256(f"{lo}\n{hi}\n".encode("ascii")),
            })
        result = {
            "height_power_of_two": H_EXP,
            "independent_verifier_matches_tracked_output": True,
            "machin_cells_and_endpoints_agree": True,
            "nested_cells_verified": True,
            "runner_up_H_squared_lower_times_1e40": str(runner_lower),
            "H_squared_maximum_coarse_cell_change": f"1/{1 << margin_exponent}",
            "candidate": "U[1]",
            "precisions": records,
            "first_fractional_bits_for_this_full_box_dyadic_cell_test": FINE,
        }
        print(json.dumps(result, indent=2))
    except (OSError, ValueError, KeyError, TypeError, IndexError, subprocess.SubprocessError) as exc:
        parser.exit(1, f"sign precision regression failed: {exc}\n")


if __name__ == "__main__":
    main()
