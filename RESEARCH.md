# Research record

## 26 December 2026

[Problem 1029](https://www.erdosproblemaday.com/problem/1029) asks whether $R(k)/(k2^{k/2})\to\infty$ for ordinary two-colour Ramsey numbers. [Bloom's entry](https://www.erdosproblems.com/1029) gives the source as Erdős (1993), page 337. We consulted the [community catalogue](https://github.com/teorth/erdosproblems) and the [Problem a Day board](https://www.erdosproblemaday.com/). The public problem page showed a skipped report from July and no published reader submissions at selection. Private submissions cannot be ruled out.

### Abelian actions

We investigated whether a large group of translations could reduce the local cost of each random bit. Giving every cross edge the colour of the difference of two projections creates repeated readings. For example, with quadratic polynomials over a field of size $q$, taking a fibre of $q^2$ polynomials with the same evaluation towards one other part forces all edges from that fibre to each vertex of the other part to agree. Products of actions also risk having too many fixed points. See [Lu, Appendix A](https://zenodo.org/records/25605688) for a high-probability obstruction in a different model with two norms.

The [fourth paper](abelian.pdf) treats arbitrary abelian actions with the precise unsigned rules in its introduction. Counting a set once per group orbit could overstate the true load on a bit. The proof merges all equal events. A first counting argument finds a vertex at which only few representations remain. Configurations repeated by common group elements then force small stabilisers after a negligible deletion. Typical supports are reconstructed by prescribing two vertices or by testing triangles. The additional factor from inversion can only be necessary when almost the whole graph is in one vertex orbit.

Three independent AI reviewers were asked to refute the theorem without being given a verdict. They identified two counting errors. Choosing $k/8$ pairs in a matching gives $k/8$ independent choices. Counting $k/4$ would give an incorrect positive exponent where the actual margin is $-0.02$. We changed the first matching size to $\lfloor k/20\rfloor$ and retained $\lfloor k/8\rfloor$ with its correct exponent in the second argument. We also clarified that the torsion restriction applies when a part using rule 2 survives. The stronger bound for multiple surviving parts was checked on rereading.

One reviewer suggested the prime cyclic example for the sharp mass bound at order $k^5 2^{k/2}$. The final proof in Proposition 5 works already above $2048 k^2 2^{k/2}$. It applies the projection argument of [Li, Lemma 2.4 and Theorem 2.5](https://arxiv.org/pdf/2612.34536#page=6) to partial relation spaces and counts many labelled bases of a forest. It uses only an inequality for the number of translations and reflections representing a support. Other representations can exist. See the [finite tests](check_abelian.py) for exact counts. The case of the cyclic group of order 41 is included because a preliminary test assumed without justification that good extensions would exist at that small size.

Three independent AI readers examined the final argument including Proposition 5, with no outstanding mathematical objection. They recommended stating some intermediate inequalities more explicitly. For instance, the estimate before the last count of bases uses $2^{-\Delta}(kt/2)^{t-\ell}\le k^2(k^{4/k}/2)^\Delta\le k^2$ for large $k$. The reviewed source has SHA-256 `d73881baa846b59edb6a78f22d19ef1968ca1da12eb9c6bca1d6fbca4b865a19`.

### Sparse intersections

The [third paper](sparse.pdf) extends the count to irregular instances of unbounded size. The two constant patterns give ordinary two-colourability. For linear hypergraphs, [Kozik and Shabanov](https://arxiv.org/abs/1409.6921) prove sufficiency of maximum edge degree of order $m2^{m-1}$ and give a trimming argument for a lower bound on edge count. Our Corollary 2 adds a logarithmic factor in the sufficient degree and applies trimming again. Corollary 3 improves the additive constant in the Ramsey count. This still gives a finite limiting leading constant.

The original regular-tree comparison needs rather tight estimates for both incidence signs. In a system with heavily unbalanced signs one sign can be missing altogether. The replacement uses upper bounds alone, freezes high-degree variables, and normalises each direction of a flip by its own product over clauses. One must keep the original rates when deleting the parent clause. The two log rates then cancel in expectation, up to controlled errors. The reverse experiment includes the hard rounds. Charging every simultaneous offer without requiring a change would lose a factor essential to the proof.

We also replaced the assumption that an entire witness collection is acyclic. The irregular Moore bound of [Alon, Hoory and Linial](https://web.math.princeton.edu/~nalon/PDFS/ahl1.pdf) bounds repeated occurrences and intersections among the required exterior balls. Three choices per active clause suffice for the final matching.

Three independent AI reviewers tried to refute [the manuscript](sparse.tex) without being told a verdict. They examined the conditioning and local distributions, geometry and repair, and path entropy. The first draft used an ambiguous description of a fixed satisfier. Two offered satisfiers can block each other even if both stay put. Section 3.1 now requires no earlier offer at the specified variable. Lemma 10 also specifies that the limit of $8w$ variables applies to each centre. A whole component may be much bigger. All three readers rechecked the corrected manuscript and reported no outstanding objection. SHA-256 of their source was `4d95ea23fdbdddd3fd32e0cce8ce42d675baa36896cd4b947a37c785ba8457d3`.

[Reproducible checks](check_sparse.py) compare the joint transition kernels with the independent branch recursion on three signed trees. The finite target discrepancy is expected because deleting a parent leaves the normalising rate unchanged. Separate tests check the coupling, reverse transition ratios and repair on components with one cycle. The estimates in the manuscript are analytical.

### Block ranks and the limits of projection constructions

After the first paper we examined a possible amplification by projecting each vertex into a small alphabet for each other part. Equal projections may repeat all colours into a large part. For instance, with $3k/4$ vertices in one part and pairs in $k/8$ other parts, equality of both projections of each pair towards the first part saves $3k^2/32$ conditions. Counting a set as though all its edges read distinct independent bits can fail badly.

The [second paper](blocks.pdf) gives a general obstruction. In a partition into exponentially many parts of size $2^r$, $r=o(k)$, a projection using $d$ bits at each end forces at most $2^d$ distinct rows per block. Theorem 1 gives $1+d=\Omega_c(1+r^2/k)$. The construction uses binary inner products and independent shifts to match the order of this requirement. The rank over $\mathbb F_2$ and the real rank must be distinguished.

Separate AI readers tried to refute [the manuscript](blocks.tex) without being told a verdict. The first cost identity was wrong. If $t=k-1$ parts are occupied, one part supplies two vertices. The event that the cross edges are all of one colour has probability $2^{2-\binom{k}{2}}$, twice the old upper bound. With $h=k-t$ the correct exponent sum is

$$
\sum_{i<j}(s_i+s_j-1)=k(t-1)-\binom t2
=\binom k2-\binom{h+1}2.
$$

The correction is carried into equations (6) and (7) and the split into large and small $t$. The [script](check_blocks.py) includes the case $h=1$. The interval cited from [Kwan et al., Lemma 10.1](https://doi.org/10.1017/fmp.2023.17) was checked against the published text. The lower endpoint there is $n^\delta/2$.

For the rank-two extension, preserving the factorial in the internal counts and summing over profiles sharpened the sufficient condition. The local lemma calculation first sums over inputs for an ordered pair of parts. The same internal graph in every part ensures symmetry between parts, while vertices within one part can have different loads. A separate second moment argument proves the obstruction for a typical copied internal colouring. The final two propositions and their scope were reread independently. No mathematical objection remains outstanding from those internal reviews. The threshold concerns the specified product criterion and dependency graph.

The block results still have the leading constant $\sqrt2/e$. The next question is whether one can coordinate the shifts between pairs of parts to decrease the mass of monochromatic transversals, while retaining the control of repetitions. These notes and the experiments do not establish priority or external verification.

### Counting colourings

The starting point was [Gu's preprint](https://zenodo.org/records/25225278). Its weighted intersection estimates make the clique hypergraph accessible despite pairs sharing many edges. The constant upper bound on the incident load in its sufficient criterion prevents a growing improvement in the parentheses. Randomly leaving a small set of edges free gives a much sparser incidence structure. We used an auxiliary family of independent coins to control the lower tail of the degree counts after conditioning on the absence of short cycles.

An initial proof with just the hard update rule gave a further $\log\log k-O(1)$ term relative to Gu. A literature check then located [Lu's first edition](https://zenodo.org/records/25588365) and [second edition](https://zenodo.org/records/25605688). The latter reports a stronger result for ordinary existence via signed field norms. We therefore looked for consequences that do not follow from the larger ordinary existence bound. The present paper establishes a uniform count, including arbitrary local patterns, and an edit estimate.

A direct record of all changes in the first construction loses too much entropy for the target exponent. The remedy is to start with reversible updates, penalise violations gradually, and estimate the likelihood ratio against the reverse experiment. The hard phase and deterministic repair have a smaller cost.

### Adversarial review and correction

Separate AI reviewers read the mathematics without being given a verdict. They examined the conditional local lemma, tree recursion, stability, cluster estimates, deterministic repair, path reversal, entropy and removal of conditioning. These were internal checks.

* An intermediate rule proposed a flip with probability 1 for $B=0$, with probability $x^B$ for $A=0$ and $B>0$, and otherwise with probability 0. This satisfies detailed balance but fails the deletion test. A variable that alone satisfies one clause, with one additional unsatisfied clause, would flip with probability 0. Removing the latter clause gives probability $x>0$. Thus the variable might satisfy the deleted clause only in the comparison process. Both an adversarial reader and the exact response test detected this error.
* Equation (11) now uses $x^B$ for **all** $A$. The balance identity follows from $x^A x^B=x^B x^A$. The rule is constant in $A$, restoring the deletion implication. The corrected calculation gives $G_t=x_tL_t$ and a variable contraction rate $wuL_t$. The calculation and the entropy argument were reviewed again.
* The conditional fairness assertion in the reference calculation concerns each deleted-branch root given its own offer time. Fixing every descendant's schedule could bias that root. The current text specifies precisely the times exposed. The private-branch estimates take a union over specifications. They do not assume independence of the actual failures of adjacent clauses.
* The matching argument uses the intersection graph of the full active clauses before any restriction to allowed representatives. The size estimate uses a separate exclusion for many clauses having the same unique satisfier.

The final mathematical text passed the internal reread. The last typesetting changes adjust only the line break in the title and the alignment of the bibliography. The finite checks, their scopes and commands appear in the [README](README.md). In particular all comparisons of transition probabilities in the tree checks use exact arithmetic.

### Frontier and next question

At a fixed $C>\sqrt2/e$, taking $n\sim C k2^{k/2}$ makes $\lambda^{1/k}$ tend to $Ce/\sqrt2>1$. Uniform existence for all patterns is impossible once $\lambda>m\log 2$, by [the averaging bound](https://arxiv.org/pdf/2503.14879#page=5). Thus the ordinary question requires a use of the coherence of the two constant patterns. One concrete next question is whether a symmetry reduction can retain the concentration estimates of Section 2 for the reduced constraints while handling the low-cardinality orbits separately. No proof of the divergence or claim for its prize is made here.
