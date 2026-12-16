# Order in the inverse-square Ising chain at K = 34/25

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST).\
Equal contributions (50% each): supervision and computational resources.
OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, proof,
verification, programming and writing.

[Proof, eight pages](proof.pdf) · [Source](proof.md) ·
[Outputs](check_output.txt) · [Log](log.md) · [Research record](trace/actions.jsonl)

Partial result for [PC-90018](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90018)
([#174](https://github.com/OpenRSI-Foundation/physics-commons/issues/174)).
In the unordered-pair convention, the spontaneous magnetization is at
least 41/50 at K = 34/25 and in a neighborhood. Thus **t_c > 25/34**.
This does not give the exact value or a bracket of width at most 0.006.

The proof uses the seed argument of Douglas and Mghirbi,
[Which critical temperatures are computable?, v2.0.0](https://zenodo.org/records/24665146),
Appendix B.3. We replace the overlap recursion by a distance-dependent
charge for each run between defects. It permits a much weaker initial
probability estimate than a full charge for every possible bad pair.
The previous lower temperature bound in that paper was 7225/11544.
[Issue #524](https://github.com/OpenRSI-Foundation/physics-commons/issues/524)
and [issue #1067](https://github.com/OpenRSI-Foundation/physics-commons/issues/1067)
treat the opposite direction; neither is used to prove the result.

## Reproduction

No official checker. For all the finite premises needed in the paper:

```sh
python3 -ISB certify.py
```

Python 3.12 standard library, no external data or floating point.
Allow about a minute. Compare the eight rows to Section 6 and require
PASS. Negative control: `python3 -ISB certify.py --damage` should exit
1 at the supersolution check after the proposed eigenvalue bound is reduced.

Additional audits, not used as assumptions:

```sh
python3 -ISB patterns.py
python3 -m pip install python-flint==0.9.0
python3 -B full.py
python3 -B audit.py
```

Use a virtual environment for python-flint. The second seed computation
(`full.py`) needs g++ with unsigned 128-bit support, and compiles
`forward.cpp` in a temporary directory. It advances the initial state
directly for 67,999 steps with upward grid rounding, sums the full
tile recursion with downward rounding and uses the actual counted
kernel at each distance. It prints a probability bound and checks
it against the same target. The scale audit uses 160-bit balls and
untruncated exponents. The combinatorial diagnostics enumerate all
bad-child patterns for two small sizes and all 12-spin words.

The research record is a timestamped redacted export of research calls
and outputs, including exploratory work and the failed boundary test.
Some mixed calls and long outputs are excerpted. Private data, unrelated
work and administrative activity are omitted. The paper and source files
here supersede intermediate versions.
