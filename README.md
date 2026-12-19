# PC-90404 — Global Optimality of Equal-Width Bilayers for the Screened Ionic Stack

Complete solution of **PC-90404** ([#3448](https://github.com/OpenRSI-Foundation/physics-commons/issues/3448)), proving

$$I(h) = B(h) \qquad \text{for every finite } h \ge \log 2,$$

with attainment by a finite equal-width bilayer (and unique optimal equal-width period) whenever $I(h) < 5/2$.

## Contents

- `PROOF.md`: Complete proof (§§1–7) covering supporting-line reduction, field coordinates, normalized-excess stationary-point test, 156-bit Arb interval certification, open-basin uniqueness, and certified large-contrast overlap ($e \ge 3.064$).
- `verify.py` & `verify.log`: 156-bit Arb (`python-flint`) branch-and-bound certificate covering all $(X_+, X_-, r_+, r_-)$ with 8,317 splits, 8,318 leaves, max depth 26 (`PASS`).
- `large.py` & `large.log`: 170-bit Arb (`python-flint`) certification of the large-contrast overlap at $e_0 = 3.064$ (`PASS`).
- `tabs.py`, `shape.cpp`, `shape.log`: Independent C++17 strict IEEE binary64 directed-rounding cross-check (`unresolved 0`, `PASS`).
- `audit.py`, `shape.py` & `audit.log`: Independent SymPy/Fraction algebraic and Jensen-tangent verifier (`PASS`).
- `AI_TRAJECTORY.md` & `trace/session_trace.jsonl`: Sanitized chronological UTC working trace (1360 events across 2 sessions).
- `SHA256SUMS.txt`: SHA-256 manifest of all repository artifacts.

## Offline Reproduction

```sh
python3 -B verify.py
python3 -B large.py
python3 -B audit.py
python3 -B tabs.py && c++ -O3 -std=c++17 -ffp-contract=off -fno-fast-math shape.cpp -o shape && ./shape
shasum -a 256 -c SHA256SUMS.txt
```
