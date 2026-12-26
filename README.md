# Colourings near the diagonal Ramsey bound

Thirty-one manuscripts investigate [Erdős problem 1029](https://www.erdosproblemaday.com/problem/1029). All give partial results. The question of divergence remains open.

The [current version of the seventh paper](loglog.pdf) gives a direct improvement to the lower bound for ordinary diagonal Ramsey numbers. For some absolute $C$ and every sufficiently large $k$ it gives

$$
 R(k,k)>\frac{\sqrt 2}{e}\,2^{k/2}\left(k+\frac56\log k+\frac13\log\log k-C\right).
$$

All logarithms in this statement are natural. [Lu's second edition](https://zenodo.org/records/25605688) obtains every fixed coefficient below $5/6$. Our [first version](endpoint.pdf) bounds the deficit at $5/6$ by a constant. The current proof gives a further term tending to infinity. Its size divided by $k$ tends to zero, so the question about the leading factor remains open. The proof uses Part I of Lu and the [sparse intersections paper](sparse.pdf). See [Section 7 below](#7-the-logarithmic-term-in-the-ordinary-ramsey-bound) for a reading guide.

| Manuscript | Main conclusion | Files |
| --- | --- | --- |
| Counting colourings | A uniform lower bound for the count and an upper bound on the number of edits needed from a random start | [PDF](counting.pdf) · [TeX](counting.tex) |
| Block ranks | Matching orders of growth for the least possible maximum binary rank between parts, and a rank-two construction | [PDF](blocks.pdf) · [TeX](blocks.tex) |
| Sparse intersections | A general counting theorem, an improved constant for the count in the first paper, and a logarithmic gain for linear hypergraphs | [PDF](sparse.pdf) · [TeX](sparse.tex) |
| Abelian symmetries | Lower bounds on probability sums after merging identical constraints, and limits of two local lemma criteria | [PDF](abelian.pdf) · [TeX](abelian.tex) |
| Prime cyclic groups | A parity-dependent random threshold, a count of cyclic Ramsey colourings and sharp general constants for the preceding paper | [PDF](cyclic.pdf) · [TeX](cyclic.tex) |
| Shared binary vectors | Optimal leading dimension for a common vector across all blocks in a range of part sizes and a bound for few parts | [PDF](shared.pdf) · [TeX](shared.tex) |
| Logarithmic term | A further $\frac13\log\log k$ in the ordinary diagonal Ramsey lower bound | [PDF](loglog.pdf) · [TeX](loglog.tex) |
| Two norm factors | Second-order threshold for mixtures of orbits and fixed points, and a criterion allowing repeated readings | [PDF](mixtures.pdf) · [TeX](mixtures.tex) |
| Repeated norms | Unrestricted mixtures of order $kr$ with one order per fibre, using elliptic curves | [PDF](elliptic.pdf) · [TeX](elliptic.tex) |
| Product distances | Quadratic threshold for finite ambiguity of nonzero tables after normalisation | [PDF](fibres.pdf) · [TeX](fibres.tex) |
| Dispersed cliques | An improved logarithmic term with simultaneous exclusion in two ranges of occupied parts | [PDF](dispersed.pdf) · [TeX](dispersed.tex) |
| Full binary rank | Sublinear rank at Spencer's leading term and a tradeoff between rank and order | [PDF](globalrank.pdf) · [TeX](globalrank.tex) |
| Alternating and symmetric groups | A grid obstruction with arbitrary interiors and sharp bounds on two product criteria after merging events | [PDF](alternating.pdf) · [TeX](alternating.tex) |
| Ramsey multiplicity | A factor below 0.75 for all clique sizes at least six and an optimal limit within a quadratic family | [PDF](multiplicity.pdf) · [TeX](multiplicity.tex) |
| Projective norms | Sharp thresholds for restricted clique avoidance with signed determinants and random internal orders | [PDF](projective.pdf) · [TeX](projective.tex) |
| Internal orders | Poisson law in the critical window, including repeated directions and readings | [PDF](interiors.pdf) · [TeX](interiors.tex) |
| Concentration | Maximum occupancy in one part, a deterministic obstruction and the effect of independent bits on zero determinants | [PDF](concentration.pdf) · [TeX](concentration.tex) |
| Symplectic graphs | Thresholds in dimension and order, Poisson law and joint distribution of successful shifts | [PDF](dimension.pdf) · [TeX](dimension.tex) |
| Equal norm readings | A linear upper bound and examples of linear size for disjoint lists in Lu's gradient test | [PDF](ranklemma.pdf) · [TeX](ranklemma.tex) |
| Multipartite distances | Finite ambiguity from block ratios, with independent row and column factors in every block | [PDF](multipartite.pdf) · [TeX](multipartite.tex) |
| Incomplete product distances | Finite ambiguity after deletions and with multiple unknown readings per block | [PDF](robust.pdf) · [TeX](robust.tex) |
| One direction in each part | Two sharp regimes for concentrated cliques and a bound on the largest direction cells in the restricted construction | [PDF](cells.pdf) · [TeX](cells.tex) |
| Two directions in each part | A bound on concentration across a small fraction of the parts, including very unequal occupancies | [PDF](twocells.pdf) · [TeX](twocells.tex) |
| Threshold for two directions | Bounded error in the largest clique size for half or more of the reference number of parts, with a robust upper bound | [PDF](coverage.pdf) · [TeX](coverage.tex) |
| Three directions in few parts | A covering bound of $(4/5+o(1))k$ by counting products in both orientations | [PDF](threecells.pdf) · [TeX](threecells.tex) |
| Up to five directions in few parts | Bounds of 75% asymptotically for three directions, 88% for four and 96% for five | [PDF](fivecells.pdf) · [TeX](fivecells.tex) |
| Symplectic products | A Poisson law and a sharp gap before the first positive number of repeated parts | [PDF](symplectic.pdf) · [TeX](symplectic.tex) |
| Largest symplectic cliques | A sharp profile for the maximum size at a given number of parts, with stability | [PDF](maximum.pdf) · [TeX](maximum.tex) |
| Deleting vertices | A transition from quadratic to linear clique size at the square root of the part size | [PDF](deletions.pdf) · [TeX](deletions.tex) |
| Three regimes for random restrictions | Sharp constants with sparse retained sets and a sharp boundary result for many parts | [PDF](phases.pdf) · [TeX](phases.tex) |
| Zero crossing products | Sharp clique sizes near square root retention in a common Lagrangian and with arbitrary orthogonal spans | [PDF](lagrangian.pdf) · [TeX](lagrangian.tex) |

[Research history and adversarial reviews](RESEARCH.md)

## 1. Counting colourings near the diagonal Ramsey bound

The first manuscript permits a different pair of complementary forbidden patterns on each clique.

All logs are natural. Put

$$
n=\left\lfloor \frac{\sqrt 2}{e}2^{k/2}
\left(k+\frac12\log k+\log\log k-8\right)\right\rfloor,
\quad m=\binom{k}{2},\quad N=\binom{n}{2}.
$$

For each copy of $K_k$ in $K_n$, forbid any binary pattern on its edges and its complement. Patterns may vary independently across cliques. Put

$$
\lambda=\binom{n-2}{k-2}2^{1-m},\qquad
\mu=\binom{n}{k}2^{1-m}=\frac{N\lambda}{m}.
$$

Here $\mu$ is the expected number of violations under independent fair edge bits.

* **Theorem 1.** At least $2^N\exp(-(1+o(1))\mu)$ assignments avoid all violations as $k\to\infty$, uniformly in the patterns. The exponent is sharp for the minimum over patterns. The averaging upper bound for that minimum is a special case of [Cui, Wan and Dong, Proposition 1](https://arxiv.org/pdf/2503.14879#page=5).
* **Corollary 2.** The same lower bound counts ordinary Ramsey colourings and works for any assignment of lists of two distinct colours to edges. Sharpness for ordinary colourings is not asserted.
* **Theorem 3.** With probability tending to one a uniform random assignment can be made valid by changing at most $(1+o(1))(N/m)\log\lambda$ bits. This is asymptotically smaller than $\mu$ because $\lambda\to\infty$.

The usual Ramsey case forbids the two constant patterns. For ordinary existence [Lu, second edition, Theorem 1.1](https://zenodo.org/records/25605688) reports a stronger asymptotic lower bound on $R(k)$. The first paper is independent of Lu's theorem. For an improvement to the ordinary bound see [the seventh paper](loglog.pdf).

### Checking the counting manuscript

The proof in the paper does not rely on any numerical computation. Section 2 establishes the random restriction. Sections 3 and 4 calculate the update probabilities and track violations. Section 5 excludes clusters of failures and repairs them by Hall's theorem. Sections 6 and 7 prove the counting and distance estimates separately.

Run the following commands at the repository root with Python 3.10 or later, without optimisation. The scripts use only the standard library. The recorded run used Python 3.12.

```shell
python -I -B check_patterns.py
python -I -B check_signed.py
python -I -B check_offers.py
python -I -B check_repair.py
```

| Check | What the run should report |
| --- | --- |
| [Patterns](check_patterns.py) | All 1,048,576 assignments of complementary pattern pairs to triangles of $K_5$. Mean valid count $59049/1024$, range 12 to 120. Two exact conditional generating-function checks. |
| [Signed trees](check_signed.py) | 210,000 initial bit and time configurations. 464 exact probabilities compared with independent branch calculations and 6,056 nonzero reversible transitions. |
| [Hard rounds](check_offers.py) | 228,096 initial configurations on 26 trees. Exact comparisons for the permission and demand products and tests of the private-variable implications. |
| [Repair](check_repair.py) | 14,336 exhaustive incidence patterns and 500 seeded forests, each with two activation orders. |

The decimal table in the first script illustrates the asymptotic scale. Small enumerations check identities only. None establishes a finite threshold for the theorems. To rebuild the PDF, run `tectonic counting.tex` with Tectonic and access to its TeX bundle.

## 2. Block ranks near the diagonal Ramsey bound

Partition a complete graph into $M$ equal parts of size $2^r$, where $1\le r=o(k)$. Between two distinct parts record red edges as ones and blue edges as zeros in a matrix.

* **Theorem 1.** If $M\ge 2^{ck}$ for a fixed $c>0$, any colouring with no monochromatic $K_k$ has some matrix of rank $\Omega_c(1+r^2/k)$ over every field. The proof also gives a bound for covers by monochromatic rectangles.
* **Theorem 2.** On $(\sqrt2/e+o(1))k2^{k/2}$ vertices, with the precise order and rounding given in equation (1), one can keep every such rank over $\mathbb F_2$ at most $O(1+r^2/k)$. The paper counts colourings in the construction. Thus the minimum possible maximum binary rank at these parameters has order $1+r^2/k$.
* **Propositions 7 and 8.** Set $r_*=\sqrt{k}+\tfrac12\log_2 k-\log_2 e$. For fixed $\eta>0$ and $r\le r_*-\eta$, there is a construction with rank at most two over every field. For $r\ge r_*+\eta$, with a typical internal colouring copied to every part, the specified local lemma criterion for independent row and column shifts fails. The latter is a limitation of that test. Existence above the threshold is a separate question.

These are restrictions on colourings attaining the leading constant of Spencer. The proof uses the density theorem of Erdős and Szemerédi. [Kwan, Sah, Sauermann and Sawhney](https://doi.org/10.1017/fmp.2023.17) treat robust approximation with bounded real ranks in another regime.

### Checking the block ranks manuscript

Run `python -I -B check_blocks.py` from the repository root with Python 3.10 or later. To build the PDF, run `tectonic blocks.tex`. The finite checks are independent of the asymptotic proofs.

| Check | Expected output |
| --- | --- |
| Orthogonality, probability and multiplicity | 2,772 parameter triples and 535,952 input assignments. There are 19,866 block outputs across the dimensions tested, of which 18,872 have the full prescribed rank after taking four-corner differences. |
| Three two-vertex parts | 4,096 triples of matrices representing 16,777,216 inputs. The script compares a direct count with the product formula for each occupancy. |
| Occupancies and input loads | 65,518 ordered occupancies and 1,646 retained sets with a copied asymmetric internal colouring. There are 36 unequal load vectors. |
| Second moment | Counts of internal red cliques on all 33,866 graphs with 2 to 6 labelled vertices. |

The decimal table illustrates equation (9) before rounding $M$. It does not certify any threshold at a finite $k$.

## 3. Counting colourings with sparse intersections

The [third manuscript](sparse.pdf) extends the counting result to finite families of distinct $m$-sets, with one forbidden binary vector and optionally its complement per set. Write $d_v$ for the number of sets containing $v$, and $\mu$ for the expected number of violations under fair bits. Put

$$
L=\max_F\frac{2^{1-m}}{m}\sum_{v\in F}d_v,\qquad
J=\max_F\sum_{G\ne F,\ |G\cap F|\ge 2}2^{-|G\setminus F|}.
$$

If $J\le\exp(-c m^\rho)$ and $L\le(1-\epsilon)(\rho/2)\log m$ with fixed $c>0$, $0<\rho\le1$ and $0<\epsilon<1$, at least an $\exp(-(1+o(1))\mu)$ fraction of assignments are valid. The error is uniform in the size of the instance.

* In the first manuscript's Ramsey count, the constant $-8$ in the expression for $n$ can be replaced by $\log(\sqrt{2\pi}/2)-2-\delta$ for any fixed $\delta>0$. This extends the count. The edit guarantee above still refers to the first manuscript's parameters.
* For linear hypergraphs the bound applies up to maximum edge degree $(1/2-\delta)m2^{m-1}\log m$ for fixed $0<\delta<1/2$. Trimming yields at least $(1/128-o(1))4^m(\log m)^2$ edges in a non-two-colourable linear $m$-uniform hypergraph.

### Checking the sparse intersections manuscript

Run `python -I -B check_sparse.py` with Python 3.10 or later. To build the PDF use `tectonic sparse.tex`. The [script](check_sparse.py) uses rational arithmetic and finite systems with short clauses.

| Check | Expected output |
| --- | --- |
| Transitions and deletion coupling | 23,328 starting states, 290,994 forward transitions and 1,210,321 paired states |
| Direct enumeration versus branch recursion | All 60 probabilities agree exactly. In these small examples 19 differ from the asymptotic target. |
| Deterministic repair with one cycle | 16,384 exhaustive patterns and 500 seeded samples in two orders. The largest witness collection has 43 clauses. |

## 4. Abelian symmetries and the local lemma for diagonal Ramsey numbers

The [fourth manuscript](abelian.pdf) studies **a limitation of a construction method**. A finite abelian group acts on vertices. Between distinct vertex orbits, each orbit of edges gets a fair random bit. Inside each vertex orbit use separate bits on edges or one per edge orbit. The bits are independent and are always read without a sign change. The theorem permits arbitrary group order, fixed points and nontransitive actions.

Use $m,\lambda$ from Section 1 with any $n$ such that $\log_2 n=k/2+o(k)$. Merge all identical monochromatic clique events. Let $W_z$ sum the event probabilities over distinct supports containing the bit $z$.

* Always $\max_z W_z\ge (1/2-o(1))\lambda$. Proposition 5 attains the factor $1/2$ with a prime cyclic group above the local lemma range.
* If every part using orbit colours internally has size at most $n-n^{0.99995}$, then $\max_z W_z\ge(1-o(1))\lambda$. This includes independent interiors.
* The usual product inequalities in the intersection graph require $m\lambda\le 2/e+o(1)$ in general and $m\lambda\le 1/e+o(1)$ in the second case. The constants double for the specified graph on opposite colours. The improved constants in the second case are sharp. The general constants are also sharp by [Theorem 6 of the next paper](cyclic.pdf#page=11).

The theorem concerns only these models and criteria. It permits the possibility of successful colourings by other arguments. [Lu's semilinear signed construction](https://zenodo.org/records/25605688) falls outside this model.

### Checking the abelian actions manuscript

Run `python -I -B check_abelian.py` with Python 3.10 or later. To build the PDF use `tectonic abelian.tex`. The [script](check_abelian.py) uses integers and rational arithmetic.

| Check | Expected output |
| --- | --- |
| Merged supports in 18 models | 348,573 subsets and 30,720 recoveries with two vertices fixed |
| Reconstruction from triangles | 17,909 good samples in 37,164 tests, including no good example for the prescribed pair in the group of order 41 |
| Two regular parts | 1,512 distinct supports with an internal pair fixed and 1,728 with a cross pair fixed |
| Partial spaces of relations | 1,007 sets and 48,644 independent subsets of the forest links |
| Exponents | The original erroneous choice gives $-1/50$. Corrected margins are $1/1000$, $43/4000$ and $199/10000$. |

## 5. Clique thresholds and Ramsey colourings in prime cyclic groups

In the [fifth manuscript](cyclic.pdf), a bit on the pair of differences $\{d,-d\}$ colours every edge of that difference in a group of prime order $n$. The colourings use only $(n-1)/2$ independent bits.

* **Theorem 1** gives the threshold for uniform random bits. Suppose $n/(k2^{k/2})$ stays between two positive constants. Write $H_a$ for the largest homogeneous set in any of $a$ prescribed colours, with $a=1,2$. Then $\Pr(H_a<k)=\exp(-aU)+o(1)$ for odd $k$ and $\exp(-aV)+o(1)$ for even $k$, where

$$
 U=\frac{n^{k-1}2^{-\binom k2}}{2 k!},
 \qquad V=\frac{n^s2^{-s^2}}{2^s s!}\quad(k=2s).
$$

  The difference is caused by sets of opposite pairs around a common centre. If $r2^{r/2}=en$ and $j=\lfloor r-1/2\rfloor$, the clique and independence numbers both lie in $\{j,j+1\}$ with high probability. [Li, Theorem 1.2](https://arxiv.org/abs/2612.34536) proves the leading term for more general groups.
* **Theorem 2** counts valid cyclic colourings at orders $n=(\sqrt2/e)2^{k/2}(k+\frac12\log k+\log\log k+\log\sqrt{2\pi}-2-\delta+o(1))$ for each fixed $\delta>0$. At least a fraction $\exp(-(1+o(1))2^{-m}\binom nk/n)$ are valid. This uses the [sparse intersections manuscript](sparse.pdf). The bounds of Lu and the [seventh paper](loglog.pdf) for unrestricted existence are stronger.
* **Theorem 6** counts all distinct supports at $n\sim(\sqrt2/e)k2^{k/2}$. The incident mass is $(1/2+o(1))\lambda$ at every bit. Both general product constants in the abelian actions manuscript are sharp.

### Checking the prime cyclic manuscript

Run `python -I -B check_cyclic.py` with Python 3.10 or later. To build the PDF use `tectonic cyclic.tex`. These [finite tests](check_cyclic.py) use no floating point estimates of the asymptotic probabilities.

| Check | Expected output |
| --- | --- |
| Sets containing 0 and 1 for five primes, $4\le k\le8$ | 1,124,524 sets in 22,796 affine classes. Equality in the projection bound occurs for 1,142 sets with distinct bits and 400 with a reflection and repeated bits. |
| Extension from six-term relations | 1,154 samples, 101,924 ordered pairs |
| Signed rank bound | 65,536 subfamilies |
| Direct clique search vs. upward closure of supports | 14,400 matches. For $p=17$ and $k=4$ exactly two assignments are valid. |
| Failed simplifications | Four half-integral vectors pass all twelve pair tests. Five-term relations do not suffice. Pairwise independence does not give joint independence. |
| Affine dimensions and additional bits | 18,416 tests, 4,313 additional bits |
| Marking after edge deletion | 4,185 covers, 1,518,440 triangles |
| Short progressions with $k=8$ | 1,287 sets in 1,047 translation and inversion orbits giving just 67 supports |

## 6. Shared binary vectors

At the orders of the block rank manuscript, require the colour between $v\in V_i$ and $w\in V_j$, $i\ne j$, to have the form

$$
x_v\cdot x_w+y_{v,j}\cdot y_{w,i}+z_{v,j}+z_{w,i}\pmod 2 .
$$

Write $D$ for the dimension of $x$ and $b$ for the dimension of $y$. Each $z$ is a bit. Each part has $2^r$ vertices. Internal colourings are free.

* **Theorem 1** bounds the minimum possible shared dimension $D_*$. With $L=\sqrt{(b+1)k}$, $0\le b\le k$ and $1\le r=o(k)$, it gives

$$
 2r-O(L)\le D_*\le\max(0,\lceil 2r-L/4000+200r^2/k\rceil).
$$

  Thus $D_*=(2+o(1))r$ when $L=o(r)$. When $b=0$ we can use $(2-\epsilon)\sqrt k$ in place of $L/4000$ for any fixed $0<\epsilon<2$.

* **Theorem 2** needs only $2\lceil\sqrt{2k/3}\rceil$ parts if $b=0$ and the $x$ labels are distinct inside each part. Then $r\le D/2+2\sqrt{6k}+O(\log k)$ with no restriction on $r$. The proof uses a random symplectic quotient and orthogonality of its character matrix. Corollary 4 treats a particular use of bounds on the number of Gram matrices.

### Checking the shared vector manuscript

Run `python -I -B check_shared.py` with Python 3.10 or later. To build the PDF use `tectonic shared.tex`. The [checks](check_shared.py) keep the dependence coming from the common labels.

| Check | Expected output |
| --- | --- |
| Mixed systems | 93 systems, 145,692 common tuples and 10,884 pairs of spans and targets. Exact multiplicities account for 178,939,716,192 assignments. |
| Profile inequalities | 28,627 partitions and 86,664 mixed estimates |
| Isotropic spaces and quotient matrices | 414 spaces, 11,682 orthogonal row pairs |
| Rounding in the selection argument | 10,009 checks |

## 7. The logarithmic term in the ordinary Ramsey bound

The [second version](loglog.pdf) uses Lu's signed norm construction at an extension degree on the scale $k^{1/3}/(\log k)^{2/3}$, up to a factor depending on the allowed deficit. Theorem 1 is a one-sided estimate. No upper bound on the excess or numerical value for the remainder constant is claimed. The [first version](endpoint.pdf) and [its source](endpoint.tex) are retained for comparison.

* Sections 2–3 select the primes, quotient by the symmetries and bound the overlaps of transversal supports.
* Sections 4–6 give descriptions of sets meeting few parts, with parameters that allow several appearances of a coordinate within a group of parts.
* Section 7 bounds dependent pairs after conditioning the function field of a joint variety. Equality of the sums of pole divisors is important in the closure argument. A rational example in Section 7.2 explains why.
* **Section 8 is the main change.** A nearly complete table still determines the order of a subgroup up to a vanishing relative error. Three samples reduce the description cost for whole classes of rows. An extra family of prohibitions handles small transversals admitting short descriptions.
* Sections 9–10 test a union of two orbits to control the overhead of describing positions outside the regular parts.
* Section 11 uses the restriction and existence argument in Sections 2–5 of [sparse.pdf](sparse.pdf). The entropy bound in that paper is unnecessary here.

The reference for Lu is [Zenodo 25605688](https://zenodo.org/records/25605688), second edition of 24 December 2026. Its local geometric lemmas are inputs to this paper.

### Checking the seventh paper

To build the current PDF use `tectonic loglog.tex`. Run `python -B check_loglog.py` from the repository root with Python 3.10 or later. The [new checks](check_loglog.py) import the cubic field operations from [check_endpoint.py](check_endpoint.py).

| Check | Expected output |
| --- | --- |
| Monomial comparisons | 6 scale identities and 52 vanishing ratios with exact rational exponents |
| Small products | 539,472 pairs, 34,415 strict passes and 88 failures at equality |
| Several designated rows | 1,200 tables, 4,109 pairs giving the group and 6 tables with small total error |
| Classes on affine curves | 23,976 positions, 8,136 classes, 7,920 full classes and 191,808 decodings |
| Small transversal witnesses | 15 rows, 3 eligible coordinates and 165,165 ratio tests, with maximum fibre size 6 |

The remaining checks apply to both versions. Run `python -I -B check_endpoint.py`. To build the first version use `tectonic endpoint.tex`. These [checks](check_endpoint.py) are finite tests of individual steps and possible failure modes.

| Check | Expected output |
| --- | --- |
| Conditioning of subspace ranks | 5,028 systems and 242,632 dimension drops, with 72 initial dependent pairs at deficiency 8 in a separate example |
| Rational product identities | 14,700 specialisations, of which 13,812 are coordinatewise distinct with nonzero product |
| Inseparable multiplicities | 656 checks |
| Group inclusions | 84,224 pairs of subsets, 19 common subgroups |
| Cubic norm fields | 15,000 operations and 12,600 tables, with 86 having multiple representatives on both sides and no repetition among designated entries |
| Two orbits | 28,000 tests, 1,785 passes, and an example with single losses 0 and 0 but joint loss 2 |
| Finite fibres | 15,000 points with anchors, maximum counts 6 and 18 for raw and squared readings |
| Exterior cost and short parts | 13,515 and 13,260 tests |
| Prime sieve | 587 trials, 370 accepted |

## 8. Mixed cliques in two norm factors

The [eighth paper](mixtures.pdf) analyses the obstruction in Appendix A of [Lu's second edition](https://zenodo.org/records/25605688) with a single order per fibre and the random signs specified in Section 1. Set $k=2\log_2(|F|\,|E|)$, $r=[F:\mathbb F_p]$, $Q=k/r$ and $\beta=2\log_2|E|/k$. Theorem 1 gives the largest monochromatic mixture with distinct unsigned first readings at different steps of each moving pair, under the stated growth hypotheses. With high probability the maximum in each colour is

$$
 (1/2+\beta)(k-Q)+o(Q).
$$

The result extends to repeated readings under condition (3). For equal field sizes a monochromatic mixture reaching $k$ must then contain a subfamily of more than $1+Q/8$ moving packets with large losses at every packet. Theorem 2 gives a finite optimisation for prescribed families allowing arbitrary repetitions, with an uncertainty of $o(Q)$ bits per slot. We have not evaluated that optimisation in all cases. These results concern a specific random model and class of configurations.

### Checking the eighth paper

Run `python -B check_mixtures.py` from the repository root. The [checks](check_mixtures.py) import [the cubic field arithmetic](check_endpoint.py). Build with `tectonic mixtures.tex`.

| Check | Expected output |
| --- | --- |
| Cyclic tournaments | 46 tournaments, 2,826 transitive sets and 127,218 pairs |
| Moving pairs over the field of order 343 | 112,896 pairs, 50,400 incompatible, 24,192 with zero loss, 36,288 with loss one and 2,016 with loss two |
| Containment probabilities | 1,054 tests, value 4/3 for signed readings and 5/3 if signs are discarded |
| Direct and pairwise second moments | 1,048,576 assignments, 302,548 successes, 90 ordered conflicting pairs, second moment 104/9 |
| Forests | 8,847 loss sums, 5,247 signed forests, 3,837 at the cap |
| Size optimisation | 83,796 checks, including a comparison with exhaustive search for the two smallest degrees tested |
| Exponent sums and weighted exposure | 6,239 reused sums and 4,341 exposure laws |

## 9. Coincident norms from elliptic curves

The [ninth paper](elliptic.pdf) addresses the case of extensive repetitions left out of the threshold in Section 8. Keep the notation there and write $d=[E:\mathbb F_q]$. Take $r$ a growing odd prime, both fields of odd characteristic, $\beta$ bounded away from 0 and 1, and $r^2+rd+d\log_2 k=o(k)$. There are at least $2k$ parts. In the signed random model of Section 1 of the paper, including zero readings, with one order per fibre, independent random orientation signs and $\log_2 M=o(k)$, the largest monochromatic mixture has size between

$$
 (\beta/6-o(1))kr \quad\text{and}\quad (\beta/2+o(1))kr
$$

with high probability. The maximum is over all mixtures as defined in the paper. Even with arbitrary internal colours independent of the random crossing tables, one colour contains a clique of size at least $(\beta/10-o(1))k\log_2 r$ with high probability. Theorem 6 shows failure of the product local lemma for the specified events even after identical events are merged.

Theorem 2 constructs many disjoint Frobenius orbits. For a pair of different types, the norm of the difference is constant across the whole Cartesian product of the two orbits. The construction uses translation by a point of order $r$ on an elliptic curve over the prime field. It works without a congruence assumption on $p$ modulo $r$ in the stated growth range. The result obstructs a random construction. It leaves exceptional choices of the crossing tables open.

### Checking the ninth paper

Run `python -I -B check_elliptic.py` from the repository root. The [code](check_elliptic.py) uses the Python standard library. Build with `tectonic elliptic.tex`.

| Check | Expected output |
| --- | --- |
| Curves and orbits | 10 curves and 113 orbits, with seven examples having $p\not\equiv\pm1\bmod r$ |
| Direct products | 698 internal and 5,566 crossing products, 522 pairs of different types |
| Pairs of the same type | 16 separated and 178 exceptional in these small examples |
| Exact second moment | 241/6 in each of two examples with 16,384 table assignments each |
| Nodal specialisation and allocation | 16 coefficients and 75,918 weighted allocations |

## 10. A quadratic threshold for product distances

The [tenth paper](fibres.pdf) studies configurations of $n$ labelled rows over an algebraically closed field with every product of the $r$ coordinate differences on a pair prescribed and nonzero. After fixing the first two rows to be the all-zero and all-one vectors, let $f(r)$ be the largest $n$ with an infinite fibre for some field and prescribed data, or zero if none exists. Theorem 1 proves

$$
 1\le\liminf_{r\to\infty}f(r)/r^2\le\limsup_{r\to\infty}f(r)/r^2\le\gamma^2<6/5.
$$

A valuation gives $r$ weighted laminar families with additive pair weights. Counting pairs in windows of several lengths in circular orders proves the upper bound. Binary forms vanishing on a finite projective line give the lower construction after addition to a form nonzero there. The lower examples use small characteristic relative to $r$. Corollary 4 treats prescribed entries of a signed norm table, including exceptional configurations. It bounds ambiguity in a part of the overlap analysis of Section 7 above. It does not show alignment by a single field symmetry.

### Checking the tenth paper

Run `python -I -B check_fibres.py` from the repository root. The [code](check_fibres.py) uses the Python standard library. Build with `tectonic fibres.tex`.

| Check | Expected output |
| --- | --- |
| Integral up to 65 | Strictly between 0.105509 and 0.105510 |
| Windows | 198,415 subset tests, 182 sharp minima and 182 zero sums |
| Two lengths | Lower bounds 7, 13, 25 and 49 when $N$ is 64, 256, 1,024 and 4,096 |
| Affine planes | 8,778 pairs |
| Norm examples | 240 parameters and eight distinct tables over the field with 243 elements |
| Binary forms | 126 forms, 100 tables, 30 pairs of different forms giving equal data |

## 11. Two ranges of occupied parts

The [eleventh paper](dispersed.pdf) improves the logarithmic term for a restricted family in Lu's signed norm construction. Let $u=\log k$ with natural logarithms and take $k^{-1/4}\sqrt{u}\le\delta\le1$. For some absolute $C$ and every sufficiently large $k$ there is a colouring on at least

$$
 \frac{\sqrt2}{e}2^{k/2}\left(k+u+\frac12\log u+\log\delta-C\right)
$$

vertices, in $2^{(1+o(1))\sqrt{ku}}$ equal parts. In the **same colouring** every monochromatic copy of $K_k$ must meet a number $g$ of parts satisfying

$$
 \sqrt{k/u}<g<\delta k.
$$

The theorem counts such assignments and bounds the discrepancy on every pair of parts. For instance, with $\delta=u^{-1/4}$ the term after $k$ becomes $\log k+\frac14\log\log k-C$ and any monochromatic copy meets $o(k)$ parts. The intermediate range is open in this construction. The bound for ordinary Ramsey numbers is still the one in Section 7.

### Reading guide

- Sections 2–4 adapt the sparse counting argument. The number of active vertices in a shared forest controls the low overlap range. A common neighbourhood of $r+1$ well chosen anchors suffices near full agreement. Several simultaneous reading equations at one row control a linear range of repeated positions.
- Sections 5–8 use the prime extension degree $r$. In an intermediate dimension $a$ a new class of size $c<r$ contributes at least $1/r$ in absolute value to the rounding error. A matching of pairs of parts with equal tables then forces a dimension loss. Equality would give a subgroup too small to exist.
- Section 9 uses the fact that any two parts in a compatible set share at most one coordinate. It modifies the sampling bound of Lu for the few parts that more than double the cumulative size in the description.

### Checking the eleventh paper

Run `python -I -B check_dispersed.py` from the repository root. The [code](check_dispersed.py) uses the Python standard library. Build with `tectonic dispersed.tex`.

| Check | Expected output |
| --- | --- |
| Nonempty graphs through six vertices | 33,861 graphs, 113 attaining the active-vertex bound |
| Signed tables over the field of order 27 | 1,458 Gram identities and 18,850 accepted tuples out of 18,954 for the multiplicity cutoff |
| Pairs of disjoint tests over the field of order $7^5$ | 120 systems, maxima 510, 514 and 516 |
| Order and rounding identities | 1,344 priority systems and 139,880 intermediate dimensions with class data |
| Semilinear maps over the field of order 343 | 58,653 maps, only the identity squaring to the identity |
| Few parts | 2,625 pairwise intersection systems and 55,986 arrival orders |
| Sampling in two fields | 16 and 4,096 masks with detection probabilities $3/4$ and $3367/4096$ |

## 12. Rank of the whole graph over the binary field

The [twelfth paper](globalrank.pdf) studies the adjacency matrix $A$ of the red graph with diagonal zero. For $n_0=\lfloor (\sqrt 2/e) k2^{k/2}\rfloor$, we can exclude every monochromatic copy of $K_k$ on $n_0$ vertices and achieve

$$
 \operatorname{rank}_{\mathbb F_2} A
 \le \left(\frac{4e^2}{\sqrt{2\pi}}+o(1)\right)\frac{n_0}{\sqrt k\log k}.
$$

For any fixed $0<\theta<1$ we can also achieve rank $O(n^\theta)$ at order

$$
 n \ge \frac{2^{\theta/2}}{e}2^{k/2}
 \left(k+(\theta-\tfrac12)\log k+\log\log k-O_\theta(1)\right).
$$

The rank claim is for one colour. Adding the two adjacency matrices gives the matrix with every entry one off the diagonal and zero on it, of rank at least $n-1$. The order $n_0$ is Spencer's leading term. The unconstrained lower bound in Section 7 is larger.

A single label in $\mathbb F_2^{6k}$ is used for each vertex. Edges read an alternating form on the two labels, with a binary shift for crossing edges. A shift may belong to a whole pair of parts, or to a vertex and a later part in a fixed order. With just one shift per pair of parts, the dimension of the labels must be at least linear in $k$ at Spencer's leading term once the parts have size at least $k^{22}$ and their number is at least $2^{(1/2-o(1))k}$. This holds even allowing arbitrary interior colours and any symmetric bilinear form.

### Checking the twelfth paper

Run `python -I -B check_globalrank.py` from the repository root. The [code](check_globalrank.py) uses the Python standard library. Build with `tectonic globalrank.tex`.

| Check | Expected output |
| --- | --- |
| Label tuples and simultaneous danger | 336,210 tuples and 18 comparisons |
| Transversals in five parts of size three | 81,810 and 30,780 pairs sharing at least two bits, including 16,200 and 405 pairs with coincident supports |
| Direct search for monochromatic sets of size four on eight vertices | 20 valid assignments out of 64, then 824 out of 4,096, and 48 sets with one doubled part per rule |
| Rank tails | 33,867 alternating matrices and 40,960 systems of triangular rows |

## 13. Alternating and symmetric groups

The [thirteenth paper](alternating.pdf) treats parts indexed internally by a square grid. The colour of each crossing edge may depend on the pair of parts, on whether the rows agree, and on whether the columns agree. The colours within each part are arbitrary.

* For any fixed $\epsilon>0$, at least $2^{\epsilon k}$ parts and side length at least $k^{1-\delta}$ force a monochromatic $K_k$ for a suitable $\delta=\delta(\epsilon)>0$ when $k$ is large. Conversely for each fixed $0<\delta<1$ we can avoid one on grids of side $\lfloor k^{1-\delta}\rfloor$ at some positive exponential rate. The same holds for two-element subsets with crossing colours depending on the intersection size and pair of parts.
* For an arbitrary action of the alternating or symmetric group of degree $d$ on $n\le 2^k$ vertices, let its orbits be the parts and require invariance between parts. If $d\ge C_\epsilon k/\log_2 k$ and the colouring is valid, fewer than $2^{\epsilon k}$ parts are exceptional. Here the exceptions are the parts on which the alternating group acts neither trivially nor as copies of the natural action.
* At $\log_2 n=k/2+o(k)$ and $d\ge C k/\log_2 k$, the two product criteria of the [fourth paper](abelian.pdf), with direct readings of independent bits on crossing orbits, have the same sharp asymptotic thresholds as on independent edges, even after merging identical events. This leaves other criteria, and constructions using signed readings, open.

### Checking the thirteenth paper

Run `python -I -B check_alternating.py` from the repository root. The [code](check_alternating.py) uses the Python standard library. Build with `tectonic alternating.tex`.

| Check | Expected output |
| --- | --- |
| Grid thinning, profiles, common neighbours | 36 edges, 24 profiles with template records, 128,000 ordered samples |
| Constant scalar products on two pairs of vertices | 28,790 out of 232,884 tests |
| Commutators, triples, intervals, grid exchanges | 9,378 commutators, 1,024 systems of triples, 32,768 colourings, 256 ordered pairs |
| Natural and quotient actions | 128 prescribed supports, 112,112 supports counted over 32 rules, 315 transversal checks and 45 mixed supports |

## 14. Multiplicity and quadratic forms

The [fourteenth paper](multiplicity.pdf) studies the least limiting proportion $c_k$ of monochromatic copies of $K_k$. Relative to the probability $p_k=2^{1-\binom{k}{2}}$ under independent fair edges we obtain

$$
 \frac{c_k}{p_k}<0.74976\quad(k\ge6),\qquad
 \frac{c_k}{p_k}<0.743032023\quad(k\ge22).
$$

For large $k$, start with a quadratic form of negative sign in $2(k-1)$ binary coordinates, evaluated at the sum of two independent uniform labels. Independently recolour each blue edge red with probability $x/\binom{k}{2}$ for $x$ near $0.19706258$. Matchings give the limit and a pair of edges with a common vertex gives the leading correction. At $k=11,12$ we use nonzero singular labels in two more coordinates.

In the uniform full space of dimension at least $2(k-1)$ we find the optimal factor for large $k$ up to an error of order $1/k^2$. It equals $\gamma-\beta/k+O(1/k^2)$ with $\gamma$ between $0.7430320220$ and $0.7430320221$, and $\beta$ between $0.0062903$ and $0.0062904$. The optimisation allows either sign, any independent graph added modulo two, and a common stochastic rule applied independently to each resulting edge. Achieving a factor $\exp(-\omega(k))$ in general would imply the divergence in problem 1029. Even the question of Rödl about decay to zero remains open.

### Checking the fourteenth paper

Run `python -I -B check_multiplicity.py` from the repository root. The [code](check_multiplicity.py) uses the Python standard library. Build with `tectonic multiplicity.tex`.

| Check | Expected output |
| --- | --- |
| Rational certificate for sizes 6 through 39 | Peaks at 6, 12, 13 and 39 in the four ranges of Section 6 |
| Series and large cliques | Rational bounds on the minimiser, minimum, leading correction and tails |
| Sparse patterns and direct comparisons | 10,732 pattern checks, 234,219,425 ordered label quadruples counted in groups |
| Binary transitions | 1,600 combinations of graph and probabilities |

## 15. Projective norm colourings

The [fifteenth paper](projective.pdf) has parts of size $(p^3+1)(p-1)$ and uses the norm of a determinant, with complementary colours on opposite nonzero readings between any two parts. It gives a colouring at

$$
 n\ge (2^{3/4}/e)2^{k/2}(k-5\sqrt k)
$$

in which **every monochromatic $K_k$ has more than $k^{9/10}$ vertices in parts containing more than $k^{1/100}$ of its vertices each**. There is also a separate exclusion for sets using at least $(1-10^{-6})k$ parts. These statements allow cliques concentrated on fewer parts and give no new leading constant for ordinary Ramsey numbers. The problem of avoiding the specified sets without the restrictions on the crossing tables would be much easier.

The paper proves a probability law for this avoidance property, with leading threshold $2^{5/8}/e$ for the random experiment, and a sharp product criterion for the main events. Each crossing matrix has spectral norm at most $(1+p^{3/2})(p-1)$. Random orders inside parts are important. Using independent fair internal colours instead gives cliques of size at least $1.02k-O(1)$ in each colour with high probability, using at most three vertices per part.

### Checking the fifteenth paper

Run `python -I -B check_projective.py` from the repository root. The [code](check_projective.py) uses the Python standard library. Build with `tectonic projective.tex`.

| Check | Expected output |
| --- | --- |
| Group action over the field of order 27 | 19,656 images of the triple, 1,512 of the pair, stabiliser of size 13 |
| Order exclusions | 440 Frobenius cycles in the cubic extension of the field of order 11, overlapping triple example and two-part example |
| Cubic polynomials | 4,340 pencils, 10 cyclic, 3,852 with two split levels and 138,672 tensor tests |
| Pairings and subspaces | 3,844 comparisons of different pencils, 32 refinements and 257 exceptions |
| Charges and thresholds | Joint payments and mixture parameters checked exactly |

## 16. Cliques within a part

The [sixteenth paper](interiors.pdf) studies all monochromatic $K_k$ within individual parts of the preceding construction. Let $p>3$ be prime, $V=(p^3+1)(p-1)$, $M$ the number of independent parts, and $\mu=M\binom Vk2^{1-\binom k2}$. For $1\le M\le p^{O(1)}$ and $k\sim8\log_2 p$, the probability of avoiding every such clique is

$$
 \exp(-\mu)+o(1).
$$

For bounded $\mu$ the law of the count is within $o(1)$ in total variation of a Poisson law with mean $\mu$. This includes all repeated readings and arbitrary concentrations on projective directions. At the order in Section 15 the exclusions there can be required simultaneously with the condition that each monochromatic $K_k$ has fewer than $\lceil k-2\log_2 M+C\rceil$ vertices in any one part, for any fixed $C>5/2$. This still allows cliques spread across several large parts.

### Checking the sixteenth paper

The [integer certificate](check_interiors.py) is part of the proof of Lemma 6. Run `python -I -B check_interiors.py` with assertions enabled. It requires only the Python standard library. The separate consistency tests at the end of the script are supplementary. Build the paper with `tectonic interiors.tex`.

| Check | Expected output |
| --- | --- |
| Energy of the supplied vector | Upper bound 2.94515538 |
| Potential on the grid | Lower bound 0.97335431 on 12,032 points |
| Logarithms by binary squaring | 425 intervals |
| Comparison inequalities | 729 oriented graphs, 543 acyclic |

## 17. Concentration in a direction or in a part

The [seventeenth paper](concentration.pdf) studies the construction in Section 15 with $\ell=\log_2 M=4\sqrt{k}+O(1)$ and $MV\asymp k2^{k/2}$. The original rule uses a shared bit on all zero determinants between two parts. It forces a monochromatic $K_k$ for every choice of the colours and orders when $k$ is large.

With high probability the following estimates hold.

* With the shared bit the largest clique of each colour has size $(2+o(1))k^{3/2}$. All but at most $k^{133/90+o(1)}$ vertices of any monochromatic clique lie in one projective direction. Among cliques of size $k$ of each colour, the maximum occupancy of one part is $k-2\ell-4\log_2 k+O(1)$.
* With independent bits on crossing edges of determinant zero, every monochromatic clique has size at most $k^{7/5+o(1)}$. Every monochromatic $K_k$ has at most $(1-\delta)k$ vertices in any one part for an absolute $\delta>0$.

Theorem 3 gives simultaneous exclusions at the enlarged order of Section 15. In the independent model one dispersion condition requires a restriction on how many parts use each direction. The result still allows monochromatic $K_k$.

### Checking the seventeenth paper

Build with `tectonic concentration.tex`. The proof uses the earlier [integer certificate](check_interiors.py) via Section 16. The [supplementary tests](check_concentration.py) use the standard library and the finite field code in [check_projective.py](check_projective.py). Run `python -I -B check_concentration.py` from the repository root.

| Check | Expected output |
| --- | --- |
| Rational maxima of the four exponent problems | 9/20, 13/30, 43/90 and 2/5 |
| Four-anchor tests over the field of order 125 | 3,000 samples, 426 attain six |
| Scale reconstruction | 681 seeds, 14,629 further scales |
| Comparisons and volumes | Star orders up to seven leaves and simplex bounds through dimension 29 |

## 18. Thresholds for shifted symplectic graphs

The [eighteenth paper](dimension.pdf) gives a dimension threshold and a separate transition in the number of vertices for the first model of [Section 12](globalrank.pdf). In $M=2^\ell$ equal parts put independent uniform labels in a binary symplectic space of dimension $2r$. One may shift each pair of parts by its own bit after seeing the labels. Inside each part use the original pairing.

Set $B=\binom M2$, $\mu=2^{1-\binom k2}\binom nk$ and $L_0=2^B e^{-\mu}$. Assume $\ell=\Theta(k^\alpha)$ for $0<\alpha<1$, $\mu>0$, $\mu=O(B)$ and $|\log\mu|=O(\ell)$. For every fixed $\epsilon>0$ the following statements hold.

* For $r\le k-(1+\epsilon)\sqrt{2k\ell}$ a fixed part already forces failure with high probability.
* For $r\ge k-(1-\epsilon)\sqrt{2k\ell}$ the number of successful shifts has mean asymptotic to $L_0$ and concentrates around that mean when it diverges. If $L_0$ converges to a finite limit, the count converges in law to a Poisson variable with that mean. For bounded $L_0$ the whole set of successes is within $o(L_0)$ in total variation of independent inclusion with probability $e^{-\mu}$.
* For any dimension the success probability tends to zero if $\mu-B\log 2\to+\infty$.

Section 6.4 covers bounded $L_0$ under the original hypotheses, including $\mu-B\log 2\to+\infty$. The finer dimension bounds in Theorem 2 depend on how often a graph on the parts contains small principal submatrices of low rank. The order here is asymptotic to $k2^{k/2}/(\sqrt2 e)$. The paper also treats a necessary dimension for arbitrary labels and arbitrary colours within parts.

### Checking the eighteenth paper

Build with `tectonic dimension.tex`. Run `python -I -B check_dimension.py` from the repository root. The [supplementary tests](check_dimension.py) use the standard library and elementary functions from [check_globalrank.py](check_globalrank.py).

| Check | Expected output |
| --- | --- |
| Gram matrices and kernels | 1,377,281 maps, 12,672 entries, 7,916 parameter triples |
| Restriction tests | 236 minimal and 236 unrestricted kernel cases, 1,152 collision identities |
| Conditional variance | 21/16 after division by the squared conditional mean in the six-vertex example |
| Success counts | 8,448 assignments across three cases, with 72 having zero successes |
| Maxima | 20,000 algebraic identities checked |

## 19. Equal norm readings and cyclic bases

The [nineteenth paper](ranklemma.pdf) treats a local question in Section 6 of [the ordinary Ramsey proof](loglog.pdf). Let $r$ be prime. On a variety of dimension $a\ge 2$ in $r$ split coordinates suppose there are $q\ge a$ disjoint lists of $m\ge2$ anchors, with identical norm products within each list. Put $v=r-am$ and suppose $0\le v<m$. Under the varying-coordinate and rank or Frobenius hypotheses of Theorem 1, the generic gradient rank $h$ satisfies

$$
 a(m-1)-v\le h\le r-a,\qquad q\le 75h.
$$

For $m=2$ there are examples with $q=h=a+1$ for arbitrarily large prime $r$. The pair estimate of [Lu, Lemma 7.1](https://zenodo.org/records/25605688) also holds with $m-v/a$ in place of $m-v$. The uniform bound removes a factor of order $a^2$ from the earlier estimate when $v\le m/2$ and $m\ge4$. For this particular row test, $r^2=o(k)$ now suffices. Other parts of the proof still limit the ordinary Ramsey bound.

### Checking the nineteenth paper

Build with `tectonic ranklemma.tex`. Run `python -I -B check_ranklemma.py` from the repository root. The [supplementary tests](check_ranklemma.py) use the standard library of Python 3.10 or later.

| Check | Expected output |
| --- | --- |
| Plane intersections | 21 binary modules, 297,786 comparisons and one composite-length counterexample |
| Sampling a basis | 3,166 exact mean comparisons |
| Constants | 1,270,742 parameter triples |
| Block determinants | 225 tests |
| Examples with independent gradients | 51 cases in eight binary extensions, including 20 with $q>a$ |

## 20. Recovering a configuration from ratios between parts

In [the twentieth paper](multipartite.pdf) points have $r$ coordinates over an algebraically closed field, distinct in each column. Retain the products of coordinate differences only between distinct parts. Each crossing block may have its own unknown multipliers on all its rows and columns. If there are at least $200r$ parts of size at least $200r$, the configurations on these parts lie in finitely many orbits under separate projective transformations in the columns. With only one unknown multiplier per block the conclusion holds for affine transformations. Examples with $r-1$ parts of size $r-1$ show the order of the simultaneous threshold over all fields.

For the signed norm construction this bounds transversals admitting a common array of anchors with rank one matrices of squared readings on all crossing blocks. When $\log U=\Theta(k)$ and $\log M=o(h)$, the probability sum for this class at $h=\lceil k/(r\log k)\rceil$ is at most $2^{-(1/2-o(1))h^2}$ for $r=o(k^{2/5}/(\log k)^{3/5})$. The exact anchor condition appears just before Corollary 5. There is no general reduction to such arrays.

### Checking the twentieth paper

Build with `tectonic multipartite.tex`. Run `python -I -B check_multipartite.py` from the repository root. The [checks](check_multipartite.py) use the standard library of Python 3.10 or later.

| Check | Expected output |
| --- | --- |
| Bounds on the crossing entries | 250 examples with 31,500 pair comparisons |
| Cancellation between two families | $[320000,0]$ against $[160000,160000]$, scaled discrepancy $50688960000$ |
| Projection and complementation | 300 and 8,100 identities |
| Partition examples | Ten affine planes and five examples at the upper threshold |
| Integer inequalities | 250,499 pairs |
| Rank one after squaring | 11,928 signed splittings and a six-point example with ratios 4, 9 and 4 |
| Binary forms | 3,984 evaluations |

## 21. Incomplete data and several readings

The [twenty-first paper](robust.pdf) extends the previous theorem. If $g\ge32r$ parts each have size $s\ge8192r$, then projective finiteness survives the loss of up to $s/8192$ crossing entries per label in total. Theorem 1 also permits extra unknown multipliers with prescribed integer exponents. A consequence for complete blocks requires no rank hypothesis. If each crossing block takes at most $c$ distinct squared product values, $g\ge32r$ and $s\ge2^{19}c^2r^3$, there are only finitely many configurations up to affine transformations in each column. The $c$ values need not be prescribed.

The count of witnesses with deleted entries does not require the mask to be given. It keeps the regime $r=o(k^{2/5}/(\log k)^{3/5})$ of the twentieth paper under the repetition and size conditions in Section 5. The bound for several arbitrary values needs larger arrays. Neither statement implies that every monochromatic set in the ordinary problem admits these witnesses.

### Checking the twenty-first paper

Build with `tectonic robust.tex`. Run `python -I -B check_robust.py`. The [checks](check_robust.py) use the standard library of Python 3.10 or later.

| Check | Expected output |
| --- | --- |
| Gap between the rounded energy bounds | $19/8000$ |
| Sparse centring and random sign identity | 570 examples |
| Maxima under two norms | 180 inequalities |
| Aggregate diagonal identity | 674 contrasts |
| Retained minors and rank one completion | 4,096 cases, 128 completions and one smaller obstruction |

## 22. Cliques using one direction per part

In [the twenty-second paper](cells.pdf) we return to the independent-zero model of [concentration.pdf](concentration.pdf). Let $W_\beta$ be the largest clique of a given colour using at most $\beta k$ parts and one direction in each occupied part. Directions may differ from part to part. For $0<\beta<1$ and primes $p$ such that $p-1$ has no odd prime divisor up to $k^2$,

$$
 \frac{W_\beta}k\ \xrightarrow{\mathrm{prob.}}\ \tau(\beta)=
 \max\left\{\frac{1+\beta}{2},\frac{1+\sqrt{1+48\beta}}8\right\}.
$$

The upper bound can be imposed simultaneously with Theorem 3 of [concentration.pdf](concentration.pdf) for the independent-zero model. Keeping the largest direction cell in each part of any remaining monochromatic $K_k$ must omit at least $(1-\tau(1-10^{-6})-o(1))k$ vertices in total.

For arbitrary primes the deficit $k-W_\beta$ is at least $((3/2)^{2/3}-o(1)) k^{2/3}(\log_2 k)^{1/3}$ with high probability. Theorem 2 gives the law at this scale truncated at any fixed multiple. The optimum is attained using a coset of an odd prime order subgroup with one element deleted. Corollary 3 proves a stability statement for each near-optimal clique. These results leave the case of several directions per part in the ordinary Ramsey question.

### Checking the twenty-second paper

Build with `tectonic cells.tex`. Run `python -I -B check_cells.py`. The [checks](check_cells.py) use the standard library of Python 3.10 or later.

| Check | Expected output |
| --- | --- |
| Scale ranks | 3,323 cases, 1,561 without a small odd factor and 1,150 with nonzero relation rank |
| Probability of the prescribed order | 1,391 cases, including 19 cycle obstructions |
| Dense overlaps | 1,721,400 pair and 1,147,600 progression inequalities |
| Transition between the two branches | 999 comparisons |
| Four anchors | 60,024 evaluations over the field of order 125, largest fibre of size six |
| Bonferroni truncations | 10,976 comparisons |

## 23. Two directions in a small number of parts

In [the twenty-third paper](twocells.pdf), take the model with independent bits on crossing edges of determinant zero, choosing primes with no odd divisor of $p-1$ up to $k^2$ other than one. For some constant $\delta>0$, any choice of two directions per part in at most $\delta k$ parts covers fewer than $(1-\delta)k$ vertices of any monochromatic clique, with probability tending to one. The directions can differ in every part. The upper bound even holds if we ignore the edges between different directions inside each part.

Corollary 3 imposes this restriction along with Theorem 3 of [concentration.pdf](concentration.pdf) for that model and Corollary 5 of [cells.pdf](cells.pdf). It leaves open the case of two directions in many parts and the general question of avoiding $K_k$.

### Checking the twenty-third paper

Build with `tectonic twocells.tex`. Run `python -I -B check_twocells.py`. The [checks](check_twocells.py) use the standard library of Python 3.10 or later.

| Check | Expected output |
| --- | --- |
| Rectangles of readings | 12,388 compatible and 17,612 incompatible examples, with 6,957 compatible cases containing a zero |
| Pair estimates | 65,536 comparisons and one algebraic example of negative surplus with four times the surplus equal to −34 |
| Sums with unequal sizes | 5,000 tests of the finite identities and lower bounds |

## 24. The threshold for two directions

The [twenty-fourth paper](coverage.pdf) removes the restriction to few occupied parts in the preceding result on $K_k$. In the independent-zero model with the same prime choice, let $Z(\beta,\rho)$ be the largest clique of a given colour using at most $\beta k$ parts and with at most $\rho k$ of its vertices outside the two largest direction cells of each part, counted in total. For each fixed $1/2\le\beta<1$ and some $\rho>0$, both $Z(\beta,0)$ and $Z(\beta,\rho)$ are, with probability tending to one,

$$
 k-8(1-\beta)\sqrt k+2(1-\beta)\log_2 k+O(1).
$$

For each fixed $0<\beta<1/2$ there is a linear gap below $k$ for sufficiently small $\rho>0$. Combining the upper bounds with [concentration.pdf](concentration.pdf) gives a colouring at the restricted leading factor $2^{3/4}/e$ in which **every monochromatic $K_k$ has a positive fraction of its vertices outside the two largest cells per part**. The unrestricted Ramsey question remains open.

### Checking the twenty-fourth paper

Build with `tectonic coverage.tex`. Run `python -I -B check_coverage.py`. The [checks](check_coverage.py) use the standard library of Python 3.10 or later.

| Check | Expected output |
| --- | --- |
| Local charges and positive quadratic form | 22 leader checks and 68,921 evaluations |
| Components | 2,000 trials including 1,810 with joins, 16,408 star terms |
| Ordering the neighbours | 258,082 cases |
| Placements and the threshold | 11,629 placement sums, 224 threshold and overlap identities |

## 25. Three directions in few parts

In [the twenty-fifth paper](threecells.pdf) the model and prime choice are as in [coverage.pdf](coverage.pdf). For each $\epsilon>0$ there is some $\delta>0$ such that at most three direction cells per part in at most $\delta k$ parts cover fewer than $(4/5+\epsilon)k$ vertices of a monochromatic clique, with probability tending to one. The bound also holds simultaneously with the construction in Corollary 2 of the preceding paper. The constant $4/5$ is an upper bound and its sharpness is open.

The proof tracks the directions and scales of entire cells separately. When a moving direction gives a triple coincidence, a pencil of binary cubics limits the choices for the opposite part. In other cases the two partitions of a product table into components give an estimate with an extra term for the number of components on the opposite side.

### Checking the twenty-fifth paper

Build with `tectonic threecells.tex`. Run `python -I -B check_threecells.py`. The [checks](check_threecells.py) use the standard library of Python 3.10 or later.

| Check | Expected output |
| --- | --- |
| Scale table partitions | Of 20,000 trials, 4,427 are compatible, 1,353 compatible with both sides split |
| Dimension and cell inequalities | 2,560 and 62,160 cases |
| Two orientations | 1,440 comparisons and 400 tests of the rank cutoffs |
| Cubic pencils | 3,020 pencils, 9,261 finite triples and 251,523 evaluations |

## 26. Up to five directions in few parts

In [the twenty-sixth paper](fivecells.pdf) the model and prime choice are again those of [coverage.pdf](coverage.pdf). For each $\epsilon>0$ there is some $\delta>0$ such that in at most $\delta k$ parts a monochromatic clique has fewer than $(3/4+\epsilon)k$ vertices covered by three direction cells per part, fewer than $22k/25$ covered by four and fewer than $24k/25$ covered by five. These bounds hold simultaneously with high probability. They are also compatible with the restricted construction in Corollary 2 of [coverage.pdf](coverage.pdf).

The proof uses a single rational vector space for all crossing tables. The classes in that space track rectangles with only one nonzero reading across many tables. A second step assigns each component of the graph of repeated readings to the first direction cell it meets. This improves the bound for three directions in the preceding paper and avoids the classification of cubic pencils for these conclusions.

### Checking the twenty-sixth paper

Build with `tectonic fivecells.tex`. Run `python -I -B check_fivecells.py`. The [checks](check_fivecells.py) use the standard library of Python 3.10 or later.

| Check | Expected output |
| --- | --- |
| Conditional dimensions and high ranks | 3,984 cases and 206,625 pairs |
| Positive margins for four and five directions | $69/379456$ and $19/48000$ |
| Synthetic tables | 4,293 tables, 21,949 component assignments and 15,716 rectangles |
| Constant rectangles in the rational partition | 1,273 without zeros, including 4 with at least eight positions on the two sides together |

## 27. Repeated parts in symplectic colourings

The [twenty-seventh paper](symplectic.pdf) uses every vector of a symplectic space over the field of order $p$ in each part. Each part pair has an independent random function of the symplectic product. At the transition for monochromatic transversals, the order is $k2^{k/2+D/4+O(1)}$ for even dimension $D\sim10^{-4}\sqrt k$. At bounded limiting mean the number of monochromatic transversal orbits converges to a Poisson variable.

The least **positive** value of $k$ minus the number of parts used by a monochromatic $K_k$ is $2\log_2 p+O(1)$ with high probability. The gap below this point holds even if one ignores all internal edge colours. At the upper end there is a genuine monochromatic clique for every choice of internal colours, including choices made after the crossing functions are revealed. This rules out this random experiment as a typical way to obtain a diverging factor for the ordinary problem.

### Checking the twenty-seventh paper

Build with `tectonic symplectic.tex`. Run `python -I -B check_symplectic.py`. The [checks](check_symplectic.py) use the standard library of Python 3.10 or later.

| Check | Expected output |
| --- | --- |
| Projections and comparisons between two lines | 240 and 4,713 |
| Spanning fibres and agreements missing one edge | 286 and 144 |
| Marked pairs and singletons | 1,500 |
| Group order, ordered pairs and combined colour sum | 51,840, 2,160 and 207,360 |

## 28. The largest monochromatic cliques in symplectic colourings

The [twenty-eighth paper](maximum.pdf) determines the typical maximum in the preceding construction with independent fair bits inside the parts. At the parameters of [symplectic.pdf](symplectic.pdf), cliques using $(x+o(1))k$ parts for fixed $0<x<1$ have maximum size $(x(1-x)/2+o(1))k^2$. The overall maximum is $(1/8+o(1))k^2$, and almost every occupied part of a near-maximum clique contains close to $k/4$ vertices. The full result also treats exponentially many parts.

When internal colours can be chosen after the crossing functions are revealed, the minimum possible maximum still has quadratic order with high probability. If even the crossing functions can be chosen, the minimum is of order $k^{3/2}$ at those parameters. Thus exceptional crossing functions cannot make this construction with full label sets solve the ordinary problem.

### Checking the twenty-eighth paper

Build with `tectonic maximum.tex`. Run `python -I -B check_maximum.py`. The [checks](check_maximum.py) use the standard library of Python 3.10 or later.

| Check | Expected output |
| --- | --- |
| Configurations, labels recovered, nontrivial fibres | 108, 1,966 and 1,484 |
| Old and fresh products | 7,888 and 3,908 |
| Colourings, successful draws and squared count | 4,096, 3,114 and 967,680 |
| Profile comparisons | 464,799 |

## 29. Deleting vertices in symplectic colourings

The [twenty-ninth paper](deletions.pdf) allows each part of size $V$ in the preceding construction to be reduced to $\lceil V^{1-\gamma}\rceil$ vertices. The sets may be chosen after all colours are known. With $K=2\log_2 V$ and the growth hypotheses of that paper, for fixed $0\le\gamma<1/2$ the smallest attainable maximum monochromatic clique size is typically quadratic in $K$. Its leading term is determined even with a prescribed number of occupied parts in the stated range.

For fixed $1/2<\gamma<1$ the minimum has linear order. At $\gamma=1/2$ this paper gives an upper bound of order $K^{3/2}+KD\log_2 K$ where $D$ is the dimension. The linear lower bound and this upper bound leave a gap.

### Checking the twenty-ninth paper

Build with `tectonic deletions.tex`. Run `python -I -B check_deletions.py`. The [checks](check_deletions.py) use the standard library of Python 3.10 or later.

| Check | Expected output |
| --- | --- |
| Nonzero cosets in dimension four for fields of order 2, 3 and 5 | 45, 320 and 3,744 |
| Independent ordered orthogonal pairs | 90, 1,920 and 74,880 |
| Additional examples with rank-one prefixes and linear recovery | 8 |
| Main examples, selected prefixes, coset indices, full labels and linear recoveries | 200, 52, 312, 1,465 and 2,824 |

## 30. Three regimes for random restrictions

The [thirtieth paper](phases.pdf) sharpens the sparse estimate in [deletions.pdf](deletions.pdf) for **random** retained sets. Suppose each of $M$ parts retains $\lceil V^{1-\gamma}\rceil$ labels, $K=2\log_2 V$, $2\log_2 M/K\to\rho$, and the growth hypotheses of the paper hold. For fixed $1/2<\gamma<1$ put $\delta=\gamma-1/2$. The maximum monochromatic clique size divided by $K$ converges in probability to

$$
\max\left\{\max_{0\le q\le 1+\rho-\gamma}\frac{q(1+\rho-q)}{\gamma},\ \frac{\rho^2}{4\delta}\right\}.
$$

The three regimes come from transversals, parallel lines and a maximal totally isotropic subspace. At $\gamma=1/2$ the paper also gives an asymptotic formula if $K=o((\log_2 M)^{3/2})$ and $D\log_2 K=o(\sqrt{\log_2 M})$. This boundary result does not cover the parameters from [symplectic.pdf](symplectic.pdf).

### Checking the thirtieth paper

Build with `tectonic phases.tex`. Run `python -I -B check_phases.py`. The [checks](check_phases.py) use the standard library of Python 3.10 or later.

| Check | Expected output |
| --- | --- |
| Tuples, lost pairs, reference uses | 240, 18,807 and 704 |
| Half weights, exceptions and strict improvements by the second encoding | 2,223, 204 and 200 |
| Parameter tuples and feasible bounds | 793,611 and 282,083 |
| Cases above the optimum, including the third regime | 41,156,093 in all, of which 41,133,884 in the third regime |
| Two-level profiles and hit counts | 444 and 28 |

## 31. Zero crossing products near square root retention

The [thirty-first paper](lagrangian.pdf) asks for the largest monochromatic clique in which the symplectic product between any two labels from distinct parts vanishes. It gives the asymptotic answer in a range about square root retention. To leading order one can use the better of a clique in a single part and a clique in a common Lagrangian subspace, optimising over all such subspaces.

At the parameters of [symplectic.pdf](symplectic.pdf), retain $\sqrt V$ random labels in each part of original size $V$, with $L=\log_2 p$ and $\ell=\log_2 M$ for field size $p$ and number $M$ of parts. Then the largest clique of this type has size $(\sqrt{\ell/(8L)}+o(1))k$ with high probability. Here $99\le\ell/L\le101$. Thus these products alone give a strong obstruction even at this retention level.

### Checking the thirty-first paper

Build with `tectonic lagrangian.tex`. Run `python -I -B check_lagrangian.py`. The [checks](check_lagrangian.py) use the standard library of Python 3.10 or later.

| Check | Expected output |
| --- | --- |
| Lagrangians in dimension four at field order 2, then 3 | 15 and 40 |
| Ordered pairs by intersection dimension | 120, 90, 15 and 1,080, 480, 40 |
| Overlap checks | 27 per field |
| Orthogonal triples in the binary case, including nonzero ranks | 2,494 in all, of which 843 with nonzero rank |
| Integer optimisation iterations (including six repeated parameter choices) | 16,440 |

## Attribution and status

Lidia López Sanz directed this research project. OpenAI Codex (GPT-6) developed and wrote the argument and code. Separate AI sessions attempted to refute the argument. They identified an error in an earlier transition rule, which was replaced and checked again. See the [review notes](RESEARCH.md). The thirty-one papers are research manuscripts for external scrutiny. Human peer review, formal verification and priority certification have not taken place.
