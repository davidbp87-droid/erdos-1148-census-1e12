# Erdős #1148 — exact exception census to 10^12

**Result (finite partial, not a new solution).** Exactly 77 integers
n ∈ [1, 10^12] have no bounded representation n = x² + y² − z² with
max(x², y², z²) ≤ n; the largest exception is 6563. In particular
every n with 6563 < n ≤ 10^12 is represented, as conjectured in
OEIS A393168 ("every number greater than 6563 can be written in
this form"). This extends the author's earlier census to 10^10
(Erdős Problem a Day submission dwei1o, VERIFIED 26 December 2026)
by a factor of 100, with a new bitset implementation whose
checkpoint at 10^10 reproduces that census's stage counts exactly.

The asymptotic question was already answered affirmatively by
Chojecki (2026, Duke equidistribution; threshold ineffective),
with later claims and Lean formalisations. This package supplies
an explicit computational census; it does not reprove the theorem,
does not make the threshold effective, and claims no prize
(#1148 has no prize in the sources checked). It is not a complete
solution and is not prize-eligible.

## Counts

Candidates surviving j=1..15: 2,361,581, all witnessed at j=17..47 (histogram in log), fallback=0. Witness FNV-1a64 76cf5063f351a672. CPU 114.8s (nice -n 10, shared machine).

Filter-stage counts, witness-shift histogram and the FNV-1a64 hash
of the candidate witness stream (n,x,y,z as little-endian u64s, in
increasing n) are in `census1e12.log`. Exceptions are in
`census1e12_exceptions.txt`. Checkpoint after k=99999 (i.e. the
10^10 census) in the log: r=2499974878, j1=413830275,
j3=87388067, j5=21225916, j7=6604747, j9=1932962, j11=650460,
j13=241216, j15=87049, candidates=87049 — identical to the
earlier 10^10 package at every stage.

## Method

Write k = ⌊√n⌋, r = n − k² (0 ≤ r ≤ 2k).

**Theorem 1.** If n ≥ 4 and r ≢ 2 (mod 4), n is represented with
x = k: r odd, r = 2t+1 gives y = t+1, z = t (y ≤ k since r ≤ 2k);
r = 4t gives y = t+1, z = t−1 (t = 0 gives y = z = 0; y ≤ k since
4t ≤ 2k and k ≥ 2). All squares are ≤ k² ≤ n.

So only r ≡ 2 (mod 4) can be exceptional. For odd j with
k ≥ 2j+2 put m_j = n − (k−j)² = r + 2kj − j², which is odd, and
let dmax(m) be the largest divisor of m that is ≤ √m.

**Shift lemma.** n is represented with x = k−j iff
dmax(m_j) ≥ j+2.

*Proof.* (⇐) Let u = dmax(m_j), v = m_j/u. Then u ≤ √m_j ≤ v,
u ≥ j+2, and u ≤ m_j/(j+2) because j+2 ≤ u ≤ √m_j. Hence
u+v ≤ (j+2) + m_j/(j+2) (u+v is maximal at the endpoints of
[j+2, m_j/(j+2)]). Using m_j ≤ 2k(j+1) − j², the bound
(j+2) + m_j/(j+2) ≤ 2k reduces to 4j+4 ≤ 2k, i.e. k ≥ 2j+2.
Then y = (u+v)/2 ≤ k, z = (v−u)/2 (u, v odd) gives
n = (k−j)² + y² − z² with all squares ≤ k² ≤ n.
(⇒) A representation with x = k−j gives m_j = y²−z² = uv with
u = y−z ≤ v = y+z, u, v odd, u+v = 2y ≤ 2k. Since u is odd and j is odd,
u < j+2 means u ≤ j; if u ≤ j then
u(2k−u) ≤ j(2k−j) = 2kj − j² < m_j (since r ≥ 2), so
v = m_j/u > 2k−u, contradicting u+v ≤ 2k. Hence u ≥ j+2, and
u ≤ √m_j gives dmax(m_j) ≥ u ≥ j+2. ∎

Therefore an exception satisfies dmax(m_j) < j+2 for every odd j
with k ≥ 2j+2. `census1148.c` sieves dmax for odd m up to
512·10^6, builds bitsets of the passing condition
dmax(m) < j+2 for j = 1,3,…,15 (split by m mod 4; all m_j for
fixed k share a mod-4 class, and m_j = 4(i+offset_j(k)) + c for
r = 2+4i), ANDs the shifted bitsets per k with sparse-word
compaction, and checks each surviving candidate at
j = 17,19,…,255 via the shift lemma, recording a witness
(x,y,z). Any candidate still unwitnessed would go to an exact
factor-criterion check over all x (represented iff some x ≤ k
and u ≤ v, uv = n−x², u ≡ v (mod 2), u+v ≤ 2k); the log counts
such fallbacks (0 in this run). Direct exact check covers
n ≤ 100488, including the k=316 strip (100000 < n < 317²) that
the earlier 10^10 code's k-loop starting at 317 did not cover;
no exception lies there (the reviewer's independent direct
search to 2·10^7 also found none).

## Verification

- `alt1148.c`: adversarial second implementation, per-n
  enumeration with trial-division factorisation (no bitsets, no
  dmax sieve). At X=10^8 its stage counts, witness histogram and
  witness hash are identical to `census1148.c`.
- `verify.py`: brute-force definition check n ≤ 3000 (71
  exceptions), 6563 exception / 6564 represented, tampered-witness
  and bound-violation negative controls, shift-lemma equivalence
  on 4000 random (k,r,j) against divisor enumeration, and
  brute-check of every listed exception.
- Checkpoint at 10^10 reproduces the earlier VERIFIED census's
  counts at all eight filter stages (see above).
- Clean-copy `./run.sh` rebuilds, reruns census+alt at 10^8,
  compares them, and runs `verify.py`: see `clean_copy.log`.

## Novelty check (2026-12-28, before computing; repeated before publishing)

EPAD: only the author's own dwei1o (10^10, VERIFIED). OEIS
A393168 records the conjecture that all n > 6563 are represented;
no b-file/Links entry with a census beyond 10^10 was located.
Zenodo/DataCite searches by problem number located no #1148
census record. teorth/erdosproblems wiki records the full
solution by Chojecki et al. (2026), no census. These are dated
negative searches, not a priority proof. Prior work declared:
Chojecki 2026 (arXiv:2603.18087); Ren (Nov 2026, Hexagon)
elementary proof; Lean formalisations of the theorem and of the
weaker bound; author's 10^10 census dwei1o.

## Reproduce

```
./run.sh                                     # clean-copy checks at 1e8
gcc -O2 -o census1148 census1148.c -lm
nice -n 10 ./census1148 1000000000000 census1e12
```

Timings, counts and hashes: `census1e12.log`, `SHA256SUMS`.

Signed: David Balsa <davidbp87@gmail.com>. Consent to publish:
yes. AI disclosure: prepared with Muse (Meta) Spark 1.3; David
Balsa authorised the work and publication but did not personally
check the mathematics. No human peer review.
