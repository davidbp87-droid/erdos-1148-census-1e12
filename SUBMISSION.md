Subject: Erdos #1148 submission (exact exception census to 10^12, finite partial)

Finite partial result for Erdős Problem #1148 (no prize; not a
complete solution, not prize-eligible). The asymptotic statement
was already proved by Chojecki (2026) with an ineffective
threshold; this is an exact finite census extending my earlier
10^10 census (submission dwei1o, VERIFIED).

Claim: exactly 77 integers n in [1,10^12] have no representation
n = x^2+y^2-z^2 with max(x^2,y^2,z^2) <= n, and the largest is
6563. So every n with 6563 < n <= 10^12 is represented, as
conjectured in OEIS A393168.

Method: k=floor(sqrt n), r=n-k^2; r not 2 mod 4 is represented
explicitly. For odd shift j with k>=2j+2, m_j=n-(k-j)^2, n is
represented with x=k-j iff dmax(m_j)>=j+2, where dmax(m) is the
largest divisor of m <= sqrt(m) (proof in README). Bitset AND of
the passing conditions j=1,3,...,15, candidates checked at
j=17,...,255 with explicit witnesses, exact factor-criterion
fallback (count in log), direct check n<=100488 including the
k=316 strip the earlier code's k-loop missed.

Counts: Candidates surviving j=1..15: 2,361,581, all witnessed at j=17..47 (histogram in log), fallback=0. Witness FNV-1a64 76cf5063f351a672. CPU 114.8s (nice -n 10, shared machine).
Checkpoint at 10^10 reproduces the dwei1o census stage counts
exactly (candidates 87049). Adversarial second implementation
(per-n, trial division) agrees exactly at 10^8 (counts, witness
histogram, witness hash); verify.py brute-forces n<=3000, checks
6563/6564 and negative controls, and tests the shift lemma on
4000 random cases. Novelty checked 2026-12-28 before computing
and again before publishing: EPAD only dwei1o; OEIS A393168 no
b-file/Links census beyond 10^10 located; Zenodo/DataCite no
#1148 census record located; teorth wiki full solution only.
Negative search, not a priority proof.

Repository: https://github.com/davidbp87-droid/erdos-1148-census-1e12

Signed: David Balsa <davidbp87@gmail.com>
Consent to publish: yes.
AI disclosure: prepared with Muse (Meta) Spark 1.3. David Balsa
authorised the work and publication but did not personally check
the mathematics. No human peer review.
