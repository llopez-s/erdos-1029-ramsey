# Counting colourings near the diagonal Ramsey bound

[Read the paper (PDF)](counting.pdf) · [LaTeX source](counting.tex) · [Research and review notes](RESEARCH.md)

**Partial result for [Erdős problem 1029](https://www.erdosproblems.com/1029).** The divergence of $R(k)/(k2^{k/2})$ remains open. This manuscript concerns the number of colourings, the more general setting of two forbidden complementary patterns per clique, and the distance from a random colouring to a valid one.

## Statements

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

The usual Ramsey case forbids the two constant patterns. For ordinary existence [Lu, second edition, Theorem 1.1](https://zenodo.org/records/25605688) reports a stronger asymptotic lower bound on $R(k)$. This work does not claim a new record for that number. The proof here is independent of Lu's theorem.

## How to check it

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

## Attribution and status

Lidia López Sanz directed this research project. OpenAI Codex (GPT-6) developed and wrote the argument and code. Separate AI sessions attempted to refute the argument. They identified an error in an earlier transition rule, which was replaced and checked again. See the [review notes](RESEARCH.md). The paper is a research manuscript for external scrutiny. Human peer review, formal verification and priority certification have not taken place.
