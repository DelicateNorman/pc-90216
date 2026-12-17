# PC-90216 · Attainment and a linear layer bound

[Proof (PDF)](proof.pdf) · [Markdown](submission/proof.md) · [Checks](check_output.txt) · [Log](log.md)

For **every** open interval and contrast in [#2055](https://github.com/OpenRSI-Foundation/physics-commons/issues/2055), every global optimum of the relaxed problem is binary with **fewer than 4200 N layers**. Hence the original supremum is attained. For each fixed N this reduces the conjecture, including the universal contrast and dispersion parameters, to a finite real closed field sentence.

This partial result does not establish that 2N layers suffice. It uses Qian's normal switching law from [#2293](https://github.com/OpenRSI-Foundation/physics-commons/issues/2293), which also proves the sharp result near both ends. Here an auxiliary contrast estimate and a constrained interface variation work throughout the interior. Our original proposals and the earlier solution are cited in the proof.

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), solvers, 50% each, supervision and computational resources. OpenAI Codex (gpt-6.3-astra xhigh) performed research, derivation, programming, checks and drafting.

## Reproduction

The proof is analytic. The scripts are optional cross-checks. From a clean checkout, Python 3.12 with assertions enabled (tested with 3.12.3):

~~~sh
python -m pip install sympy==1.14.0
python -IB submission/constants.py
python -IBS submission/variation.py
~~~

The first script checks the fastest traversal integrals, the first and second variation densities modulo total derivatives, and the rational inequalities. The second needs only the standard library. It translates selected light layers of an equal bilayer repetition on the original unit circle. It compares the second-order coefficient of the Lagrangian, computed by transfer matrices, to its bulk and interface terms. This is a check of the expansion at stationary examples, **not** a test of optimality or of an exactly constrained family. The multiplier is K times the energy, and the interface slope is from [Qian, Lemma 4.1](https://github.com/QingyunQian/OpenProblemHunter/blob/e2efadcbabc7a4b5d81a59f1404bdf93dea7bca4/problems/PC-090216-acoustic-dispersion-boundaries/proof.md). All shifts have zero total velocity and the first layer stays fixed, so the primitive derivative is piecewise constant on the translated layers and zero elsewhere. The mean corrector on a layer of length h and sign u is −u h²/12. The trace coefficients through spectral order three have width degrees at most six (a closed product uses upper and lower off-diagonal entries equally often), and the squared second coefficient has degree at most eight. Hence nine exact rational nodes suffice.

Original writing and data CC BY 4.0; original software Apache-2.0. Third-party materials retain their own terms.
