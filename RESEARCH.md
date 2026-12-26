# Research record

## 26 December 2026

[Problem 1029](https://www.erdosproblemaday.com/problem/1029) asks whether $R(k)/(k2^{k/2})\to\infty$ for ordinary two-colour Ramsey numbers. [Bloom's entry](https://www.erdosproblems.com/1029) gives the source as Erdős (1993), page 337. We consulted the [community catalogue](https://github.com/teorth/erdosproblems) and the [Problem a Day board](https://www.erdosproblemaday.com/). The public problem page showed a skipped report from July and no published reader submissions at selection. Private submissions cannot be ruled out.

### What changed during the investigation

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
