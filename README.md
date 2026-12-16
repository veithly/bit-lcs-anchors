# bit-lcs-anchors

Find a longest common subsequence and recover its positions in both inputs.
This is useful for comparing small-alphabet event logs or repeated symbols:
equal values alone do not tell you which occurrences to keep. No dependencies;
Python 3.10 or newer.

```python
>>> from bit_lcs import length, alignment, indel_distance, verify
>>> left, right = "BANANA", "ATANA"
>>> length(left, right), indel_distance(left, right)
(4, 3)
>>> anchors = alignment(left, right)
>>> anchors
((1, 0), (3, 2), (4, 3), (5, 4))
>>> "".join(left[i] for i, _ in anchors)
'AANA'
>>> verify(left, right, anchors)
True
>>> verify(left, right, anchors[:-1])  # valid positions, but not optimal
False

```

Inputs are finite iterables of hashable tokens with ordinary equivalence-based
equality. Each iterable is consumed once per call; pass fresh iterators. Indices
start at zero. The insertion/deletion distance charges **two** for a replacement.
An alignment is deterministic but need not be the only optimum. Verification
accepts any optimum, checking the matching symbols and both strict index orders
before recomputing the optimal length.

## How it works

Encode the changes in a row of prefix scores as bits. Appending one symbol
to the prefix raises a score by either zero or one. Each old one marks the
first place a given score is reached. To update after reading a token, start
a search at position zero and just after every old one. In each interval,
take the first matching token or the old endpoint, whichever appears first.
The expression `x & ~(x - ((row << 1) | 1))`, with `x` the union of the
old row and the match mask, performs these searches by subtraction with
borrows. The final population count gives the length.

For positions, Hirschberg's divide-and-conquer splits one sequence in half.
A forward and a reversed profile supply the best score for every possible
split of the other sequence. Choose the earliest maximizing split, recurse
on the two rectangles, and emit original positions rather than token values.

With lengths n ≥ m and s distinct tokens in the shorter input, scoring uses n
updates on m-bit integers and s masks of m bits. Reconstruction repeats
scoring on progressively smaller rectangles and unpacks prefix counts
without storing a full n-by-m table. The masks themselves can take quadratic
space when every token is different; this method is intended for repeated
symbols.

## Test

Run `python -m unittest -q` and `python -m doctest README.md`. The tests
compare against ordinary dynamic programming on 16,129 ordered binary
pairs, 300 seeded random pairs and additional word-boundary and skew cases.
They also check alternative optimal alignments and malformed witnesses.

MIT licensed.
