Proof of the Erdős–Nicolas conjecture on reciprocal divisor gaps
Haobo Ma and Wenlin Zhang, 2026. CC BY 4.0.

Build from this directory with Tectonic 0.17.0
    tectonic --untrusted note.tex
The bibliography is included in note.tex.

For the finite comparisons in Sections 3 to 5 use Python 3.9 or later
with the standard library and assertions enabled
    python3 verify.py

The program checks both exponent tables, the initial interval, exceptional
extensions and all remaining branches. It uses integer bounds and exact
fractions. After largest prime 103, it sums the fourteen exceptional values
exactly and checks the maximizers at all four endpoints of Corollary 4.
A successful run prints "Sharp bounds and equality cases verified."
and exits with status zero. Counts of direct leaves exclude whole branches
settled by upper bounds. The proof of coverage is in Section 4.

The linked Lean theorem erdos_nicolas covers n > 5040. Theorem 1 also
gives the strict inequalities at all smaller positive integers.
