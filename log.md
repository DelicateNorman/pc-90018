# Inverse-square Ising chain — PC-90018 (16 December 2026 UTC)

07:51–07:54. Retrieved #174 (definition and target), #524 plus
correction request, #1067 (accepted AI-checked) and its pinned files.
Site lists #1067. Six hashes match; launched original 6500-step
NumPy/C replay. Read Duminil-Copin, Garban & Tassion 2011.04642v2,
Theorem 4(ii), Corollary 5(ii), and Douglas & Mghirbi v2.0.0
(Zenodo 24665146) §§5–6 and Appendix B. Jump normalization is
2 K m^2 >= 1: each FK bond gains 2K/r^2. No need for the proposed
equality. Disorder-side K_c > .642 via finite plus windows and
tensor trains (#1067). Order side in DM: K_c < 11544/7225 via
overlapping-cluster bootstrap. Evaluate a stronger order certificate:
can improve the seed by not discarding a dilute-defect contribution
or reduce the overlap losses at subsequent scales. Any one-sided
progress does not solve the requested .006-wide bracket.

07:54–07:59. Follow DM Appendix B.3 on the order side. In the
overlap step mark bad children greedily, skipping the next child
after each mark. Leave one K-site cell as a gap (no bridge edge
is seen in any child). Two or more marks need not cause failure.
A missed connection can instead be charged to the two adjacent
run lengths; the costs are summable in the distance, with the end
runs contributing a linear term. If both ends are short, pay for two
specific marks. Six or more marks go into a separate binomial tail.
Initial pilots in seed.py, opt.py, test.py, find.py. A uniform
choice of parameters was much weaker than adapting the first
several scales. Floating fit at K=1.36, initial density .91 and
residual cutoff 80. Plan eight scales then C growing by a factor
3/2, with failure probability decreasing by at least 2/5.
All pilot numbers to be replaced by exact inequalities.

07:59–08:03. certify.py: exact grids and fractions. N=68000 gives
seed ceiling 31028902/10^12. Eight scales leave 400818/10^12 and
density at least .84287706. Uniform ratio ceiling .453772 with D=260.
Reducing the proposed transfer supersolution factor by 10^-10
correctly failed the componentwise test. full.py/forward.cpp:
propagated directly from a point mass through 67999 transfer steps,
computed the full tiling recursion, and used exact crossing counts
in the smooth term, giving a second upper estimate below .00003037.
audit.py used independent Arb powers at real exponents, obtaining
a final ratio below .453 with input probability .000000401.

patterns.py initially treated the last mark as if it skipped a
preceding child, undercounting the right endpoint choices. Example:
C=9, D=3 and marks 1,4,7,10,13 give run lengths 1,1,1,1,1,2.
The last run is short; the penultimate possible length calculation
in that test was off by one. Fixed the test. Both numerical checks
already charged D(D+1), not D^2. Rechecked all binary patterns on
15 and 17 children, including the two short ends, zero middle runs,
six marks and size lower bounds. Exact 4096-word test of the adjacent
run costs and rearrangement inequality. Independent #1067 replay
completed in ~642 s; 308275720 residual ticks vs published 308275719;
same ceiling 879214 ppm. It is context only and not a premise.

08:03–08:06. Proof and PDF checks. Reviewed the two-to-one change
from child count to parent density; the distance separating runs
is n+1 lattice steps, and bridges are not internal to any exposed
child. Inspected conditional comparisons, exponent floor, integral
tails, induction, field before length-limit removal, and the
strict endpoint continuity argument. Literature search included
recent preprints 2611.11546 and 2611.41391, Zenodo and GitHub.
The first OpenAlex request was rate-limited; a narrower query
returned recent papers. No matching order bound found.
No assertion about the exact threshold or the simulated temperatures.
