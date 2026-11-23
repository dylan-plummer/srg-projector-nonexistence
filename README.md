# Strongly regular graphs meeting the bound n <= f(f+1)/2

If a primitive strongly regular graph on n vertices has an eigenvalue of multiplicity f, and the two
nontrivial Krein parameters q^r_ff, q^s_ff of that eigenspace are nonzero, then n <= f(f+1)/2 (Neumaier;
BCN 2.3.3). This note shows that equality forces the 4-vertex condition (unless the vertex vectors span
equiangular lines), with both constants given explicitly by the parameters. Their integrality is a
feasibility condition for every parameter set meeting the bound. It excludes:

- the infinite family P(t) = ((2t^2+2t-1)(4t^2+4t-1), 2t^3(2t+3), t(2t^3+t^2-2t+2), t^2(t+1)(2t+1)), t >= 3
  (P(2) = (253,112,36,60) exists; P(3) is the complement of (1081,594,359,286));
- srg(1275,546,281,198) and srg(1081,594,359,286), open in Brouwer's table on 19 November 2026;
- srg(351,140,73,44) and srg(703,182,81,35) (short proofs; excluded earlier by Liao and Yu);
- 240 of the 270 non-triangular, non-equiangular feasible parameter sets meeting the bound with f <= 1750.

| file | contents |
|---|---|
| `note.tex`, `note.pdf` | the note (5 pages) |
| `verify.py` | exact check of every statement: closed formula vs. an independent pair-cell computation on every census entry, the family P(t) for t <= 300, the census for f <= 1750, and controls on all vertex pairs of T(5), ..., T(12) and of the srg(253,112,36,60) from S(4,7,23); Python 3 standard library only |

```
python3 verify.py          # about 15 seconds, ends with "ALL CHECKS PASSED"
pdflatex note && pdflatex note
```

The first version of this note (commit 57152df) treated only n = 1081 and 1275.
