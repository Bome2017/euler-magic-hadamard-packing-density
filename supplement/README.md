# Reproducing the quantitative Hadamard–Euler certificates

The exact finite tests use Python 3.10 or later (standard library, assertions enabled), a POSIX shell, either `sha256sum` or `shasum`, and a C++17 compiler supporting undefined-behavior sanitization. Run from the top level of the repository or extracted supplement. The replay works offline and builds its executables in a temporary directory.

~~~sh
unset PYTHONOPTIMIZE
python3 -B supplement/replay.py all
~~~

The default compiler is `c++`. Set `CXX` to the path or name of another compatible executable if needed. To run only the independent review controls, use `python3 -B supplement/replay.py review`. Use `quantitative` for the full covering and arithmetic checks, or `hashes` for the fast integrity check. The complete command checks the bundled streams against those regenerated from source and the computed tangent against its bundled JSON. [Expected output](REPLAY.txt) · [Pinned input and witness hashes](INPUTS.sha256) · [Independent review](review/REVIEW.md)

## What the files establish

| Proof input | Evidence and scope |
|---|---|
| Nonsingular completion coverage | The C++ enumerator examines 10,668,000 sets, of which 5,045,754 are nonsingular. The original stream contains 3,742 disjoint orbit representatives. The Python checker verifies distinct orbits and their sizes against an independent count using bases of ternary lines. The written doubled-order-four extraction and completion arguments connect every order at least 16 to this finite cover. [Enumerator](simultaneous/cover.cpp) · [Python verifier](simultaneous/verify.py) · [Original blocks](certificates/original-blocks.txt) |
| Strengthened representative for every orbit | A fixed column swap and a permutation of the eight local rows produce one suitable ordering per original block. The two streams have corresponding lines. The C++ refiner tests spanning by propagation, and the separate Python elimination obtains rank 26 modulo 101 on the 28 local edges. All 28 two-vertex deletions per block pass. The tests cover the auxiliary signs and marked tiles in the same ordering. [Refiner](quantitative/refine.cpp) · [Geometry](quantitative/geometry.py) · [Refined blocks](certificates/refined-blocks.txt) |
| Local elliptic arithmetic | The baseline strict C++ checker tests all 3,742 refined blocks and the fixed generalized-double block at the prime 1,000,000,009. The Python implementation checks the chart, rank 15 of the degree-four Jacobian-ideal calculation for the plane cubic, and thirteen distinct projective points. Conjugation, good reduction and rational density use the manuscript's written arguments. [Strict checker](checkers/general_local.cpp) · [Integral frame](checkers/frames.py) · [Python verifier](simultaneous/verify.py) |
| Order twelve | The independently specified order-twelve input has a smooth cubic with thirteen distinct projective points modulo 1,000,000,007. Propagation reaches all 66 edges. A separate calculation gives tangent span 64 modulo 101. The auxiliary matching and tangent are tested directly. [Order-twelve checker and sign matrix](quantitative/small.py) · [Tangent construction](quantitative/construct.py) |
| Order twenty | The order-twenty control realizes the refined block and checks the skew tangent, two diagonal derivatives, minimum gap and radius exactly. The JSON stores the flat sign matrix, both doubled skew generators, and the auxiliary edges. [Input](controls/m_p2_20.txt) · [Tangent JSON](certificates/order20-tangent.json) |
| Generalized doubles | The fixed eight-by-eight block has 16 positive tiles. It passes the deletion, spanning and elliptic checks. The order-24 control evaluates the squared entries of the real path, both marked sums and the strict prescribed gap with exact fractions at the endpoint 1/200. These data are real-path calculations. The density proof transports strict inequalities to rational points. [Construction](quantitative/doubled.py) · [Local block](certificates/generalized-double-block.txt) |
| Adversarial controls | The signed-label enumeration tests all specified targets for every integer M from 2 to 22. The generalized-double controls apply the exact endpoint check at orders 16, 24, 32, 40, 48 and 64. The 18 cases test the implementation. The all-input assertion uses the manuscript's argument. [Labels](review/labels.py) · [Generalized doubles](review/spot.py) |
| Order eight and limiting optimality | Order eight uses the published dyadic result cited in the manuscript. The optimization criterion follows from tangent linear feasibility and local density under the stated hypotheses. [Public Paper IV](https://github.com/Bome2017/euler-magic-dyadic-orders/releases/tag/v1.0.0) |

The source and refined text formats consist of 64 whitespace-separated signs per line in row-major order. Indices start at zero. The two marked permutations in these coordinates are the identity and the adjacent-pair interchange. Simultaneously permuting both axes to send indices `2j, 2j+1` to `j, n−1−j` restores ordinary reversal.

The original stream SHA-256 is `15ed8c1dbb55f5798e6a2c310dd90875e30920c5a361eb556f4c90df111b7ebf`. The refined stream SHA-256 is `1544e6024a6da144e48d81d4efdb202d31cc26086316b723ac0584b5161563c5`.

## Independent review and provenance

The quantitative source is pinned at `b386a6c1f4dd7b9caaa0618cbf706021c996e8db`, directory `hadamard-euler-nonskew/quantitative/`. The seven files in the local `quantitative/` directory preserve the recorded programs and expected transcript. The six inherited files in `simultaneous/`, `checkers/` and `controls/` match the preceding public release. [Hadamard–Euler equivalence v1.0.0](https://github.com/Bome2017/euler-magic-hadamard-equivalence/releases/tag/v1.0.0)

The independent adversarial review is pinned at `f8763bcf8f3504a7e37d435d75179049c0663c6a`, directory `reviews/hadamard-euler-quantitative-2026-12-12/`. The scoped review record reproduces its three mathematical review tables. Both review programs and all three review transcripts are included byte-for-byte. The review's quantitative run agrees with the research transcript, followed by its exit status. [Review record](review/REVIEW.md) · [Quantitative review run](review/replay_quant.log) · [Signed-label run](review/labels.log) · [Generalized-double run](review/spot_doubled.log)

The archived generalized-double transcript gives the orders and outcomes but omits the seeds. The publication replay therefore fixes seeds 12122026 and 12122027, with two and one trials respectively at each half-order. It compares the ordered mathematical verdicts and excludes machine-dependent timings. To run these controls individually from the repository root, use

~~~sh
python3 -B supplement/review/labels.py
python3 -B supplement/review/spot.py 12122026 2 supplement/quantitative
python3 -B supplement/review/spot.py 12122027 1 supplement/quantitative
~~~

To regenerate the tested order-20 tangent in a fresh directory using the bundled block streams, run

~~~sh
work=$(mktemp -d)
python3 -B supplement/quantitative/construct.py supplement/controls/m_p2_20.txt \
  supplement/certificates/original-blocks.txt supplement/certificates/refined-blocks.txt \
  "$work/order20-tangent.json"
cmp "$work/order20-tangent.json" supplement/certificates/order20-tangent.json
~~~

For the array fields `N`, `twice_left` and `twice_right`, the doubled tangent is `twice_left * N + N * transpose(twice_right)`. The file certifies first-order geometric data. The universal conclusions also use the written correction estimates and the local density theorem.
