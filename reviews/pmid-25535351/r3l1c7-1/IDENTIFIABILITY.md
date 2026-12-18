# Methods note · What can one ratio identify?

[Tomasetti et al., PNAS 112, 118–123](https://doi.org/10.1073/pnas.1421839112), especially pp. 121–123. See the [source audit](README.md) for why the lung comparison is difficult to interpret as incidence. Here we grant the two printed ratios for the sake of the argument.

**A count that fits best among single paths need not occur in any path that generated the same aggregate ratio.** The paper itself allows mixtures. The calculations below ask what follows if we take that possibility seriously.

## 1. Follow the waiting times through the growth adjustment

For a fixed path with independent exponential waiting times, constant stage rates uᵢ, rare events and negligible competing risks, the leading density is

    Iₙ(t) ≈ (∏ uᵢ) t^(n−1) / (n−1)!

Multiplying each rate by x gives a ratio xⁿ at that order. This is an approximation. For example, with identical stage rates u, the exact Erlang density ratio is xⁿ exp[−(x−1)ut]. A density, a hazard and a cumulative risk are distinct quantities even before introducing mortality.

The paper then relaxes independence. With equal successive fitness increments, the rule used for Figures 3 and 4 on p. 123 is

    h(n) = 1 + Σ 1/j,   j = 1,…,n−1
    rₙ = x^h(n)

Thus h(1) = 1, h(2) = 2, h(3) = 5/2 and h(4) = 17/6. Treating x³ as the three-driver prediction for the actual graph would misread the method.

## 2. Introduce a separate promotion multiplier

Suppose **T = P x^h(n)**. This is an illustrative extension in which P is a separable change in the observed ratio after accounting for x. The original comparison has no separately estimated P. Assuming other effects cancel does not show that smoking acts entirely through mutagenesis. Inflammation, turnover and selection could affect several stages or even x itself. Applying P twice to the same effect would double count it.

|n|Growth prediction at x = 3.23|P giving T = 16.2|
|---:|---:|---:|
|1|3.2300|5.0155|
|2|10.4329|1.5528|
|3|18.7502|0.8640|
|4|27.7166|0.5845|

If P can take any positive value, choosing P = T/rₙ fits every candidate. With P ≥ 1 and x > 1, **h(n) ≤ log(T)/log(x)**. For strictly positive additional promotion, P > 1, use a strict inequality. The right side is 2.37531 for the lung point inputs, leaving n = 1 or 2 in this exact single-path exercise. Imposing a known lower limit of two stages would narrow it further. The paper compares uncertain distributions, so this exercise does not exclude three in actual patients. No human measurement here estimates P.

## 3. Match both central ratios with zero three-driver paths

At a fixed age let w be the fraction of **baseline incidence** from four-driver paths. Give the remaining paths two drivers. Hold x and the growth rule common across paths, with P = 1. Solving

    T = (1−w) x² + w x^(17/6)
    w = (T−x²)/(x^(17/6)−x²)

gives the following explicit counterexamples.

|Comparison|x|Two|Three|Four|T|
|---|---:|---:|---:|---:|---:|
|Lung|3.23|66.6328%|0%|33.3672%|16.2|
|Colorectal|7.81|80.8072%|0%|19.1928%|114.2|

The script uses unrounded weights. These examples match one point per comparison. They leave the actual path frequencies, age curves and bootstrap distributions unknown.

**How much is still identified?** Keep only the six plotted candidate counts, exact inputs, P = 1 and the same growth rule. Require nonnegative weights summing to one with Σwₙrₙ = T. The smallest and largest possible baseline-weighted mean counts are then 2.4824 to 2.6934 for lung and 1.6295 to 2.4860 for colorectal. The lower endpoints use mixtures of one and six, the upper endpoints two and three. These are mathematical bounds for this restricted exercise. They are sensitive to the admissible paths and are not statistical intervals.

Here is a way to verify sharpness. Draw the line through each proposed pair of (rₙ,n) values. The program checks that the lower line is at or below all six points and the upper line at or above all six. Averaging preserves both inequalities, and the two mixtures attain them. This argument needs no inverse transformation of a mean.

## 4. Time cancels within a path. What happens across paths?

On p. 122 the independent rare-event model has Iₙ(t) = aₙ t^(n−1). With shared x and fixed nonnegative aₙ, let wₙ(t) = Iₙ(t)/ΣIⱼ(t). The aggregate ratio is T(t) = Σwₙ(t)xⁿ. Differentiating each weight with respect to log t gives wₙ times the difference between n−1 and its weighted mean. Therefore

    dT / d log t = Cov_w(n−1, xⁿ)
                 = Σ_{i<j} wᵢ wⱼ (j−i)(xʲ−xⁱ).

For x > 1 this is positive whenever two distinct counts have positive weight. A common age transformation can still change the mixture. For example, the independent two/four mixture with x = 3.23 needs a 5.8601% four-driver share at age 40 to reach 16.2. Holding path coefficients fixed gives 11.94 at age 20, 22.52 at 60 and 30.05 at 80. The script checks the derivative by finite differences. These are invented ages in a mathematical example. The derivation does not extend automatically to clonal growth or an observed population with competing risks.

The paper correctly uses Jensen's inequality to bound the weighted mean count by logₓ T in the independent model. That inequality holds at each age. Approximate dominance by the shortest paths requires evidence about their number and coefficients. For the growth rule, a direct Jensen argument bounds the mean of h(n). The separate line calculation above addresses the mean of n itself.

## 5. A tumor sample and a clock

The paper's R is a detected tumor count divided by age at diagnosis. If a simplified lineage accumulates events at d(t) divisions per year with mutation probability μ(t) per division at a fixed set of detectable sites, the expected total involves the integral of d(t)μ(t) over time. A common conversion to mutations per division requires comparable division histories, detectable sites, lineage selection and ascertainment across groups. Two group-specific constants need not cancel.

A constant 3.23 expected units per year for 60 years gives 193.8. So does 1 per year for 50 years followed by 14.38 per year for ten. The same annualized estimate permits different early rates. A tumor sampled after transformation contains changes from multiple periods. The final count alone does not date them.

**What evidence could decide between these explanations?** Compare incidence in matched age, smoking and histology groups. Measure earlier normal-tissue rates, division histories, timing of repair loss, inflammatory changes and selection separately. Specify which stages change under exposure. Fit alternative paths jointly to several age strata and predict held-out strata. The original path weights and any independent constraint on promotion are especially important. Without them the preferred single path is conditional on the model.
