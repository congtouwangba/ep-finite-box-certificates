# Robustness of the winning triple from H through 16H

For H = 2^8192 and every integer B in [H,16H], this replay computes the first equality wall for the true winning sign class in the coefficient box of radius B. It uses the winner transitions certified by record-ladder.py. The radius is the smallest simultaneous perturbation of e and π in the maximum norm at which the winner ties another sign class. All sign classes are included, including multiples.

Even when the winner and its residual have not changed, its normalized radius H³ρ falls from approximately 0.281734 to 0.031215 as other competitors enter. At the second winner transition (B/H approximately 3.195302241151), the normalized radius instead jumps from 0.000857505 to 0.012908955. These are properties of the certified finite interval, not claims about other heights or an unrestricted lower bound.

Replay with Python 3.11 or later:

    python3 record-ladder.py | diff -u record-ladder-expected.json -
    python3 robustness-ladder.py | diff -u robustness-ladder-expected.json -

The JSON encloses B/H and H³ρ after multiplication by 10^12; the endpoints are directed integers, not rounded point estimates. For an exact transition height recover the competing coefficient vector with the published basis U and take its maximum absolute coordinate. At the start of a winning plateau use max(H, the height of the winning vector). The competitor coordinates are sign representatives; the contrast coordinates are made primitive and given a canonical sign in the basis.

## Coverage

For each plateau, take its last height B, and from one opponent available at the first height obtain a directed upper bound R for the wall radius. The same opponent remains available throughout the plateau. Any opponent v that could match or improve that radius has |L(v)| ≤ |L(w)| + (2B+|b_w|+|c_w|)R. This follows from the contrast formula in PROOF.md for either sign. Directed bounds for e and π turn that inequality into an integer-score cutoff. The same inverse cofactor argument used for the stored certificate gives boxes with 351, 231 and 35,853 integer tuples, respectively.

Within a plateau, each eligible contrast can be used from its first opponent entry until the end. Group equal entry heights before comparing directed distance intervals; keeping only the lowest active wall suffices between entries. At roughly 6.3906H the first tying competitor is twice the current winner, and its equality wall is L(w)=0. Excluding multiples would change the result.
