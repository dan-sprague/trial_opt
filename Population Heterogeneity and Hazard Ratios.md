## Arm-Dependent Mortality Selection in Randomized Clinical Trials of Heterogeneous Diseases

In the simplest case of a clinical trial, eligible patients are randomized into a placebo and active arm. Each patient then has their survival measured from enrollment, or are censored, and this data is used to fit a survival distribution for each arm. Clinicians can then test if the expected survival between the arms differs, and often report hazard ratio ("HR") as a measure of drug's efficacy.

This process works well for diseases where patients all follow the **same** disease process. That is, patients share the same hazard function and variance in survival time comes from randomness in when death occurs (Eq 1).

$$
h(t) = e^{a + bt}
$$
Heterogeneity is variation in the underlying processes governing disease progression. This means that patients do not share the same hazard anymore. In Eq 2, the hazard is now conditional on a given patients disease process $z$, hereafter referred to as *frailty*, literally indicating that they are following *their own unique hazard trajectory*. 
$$
h(t|z) = e^{a+bt+cz}
$$
Visualizing Eq. 2 below shows each case. Taking $c=0$ in Eq. 2 to be equal to Eq. 1, we can see that all patients follow the same hazard function with variance in their actual time of death (a disease with high variance would have a shallow slope on the hazard function). For $c \in {0.5,1.0,2.0}$ we see that patients at different frailties form unique survival distributions. 

![survival_curves](/Users/dansprague/Documents/repos/trial_opt/survival_curves.png)

Fig 1. Conditional survival probability distributions for fixed frailties (5th,median,95th) at different amounts of heterogeneity $c$. 

It must be stated clearly that highly variable survival is not a requirement for a heterogeneous population, as the law of total variance shows (Eq. 3). The second term is $0$ when $c=0$ and the first term can be as large as it wants to be.
$$
\operatorname{Var}(T) = \underbrace{E[\operatorname{Var}(T\mid Z)]}_{\text{stochastic variability in survival time}} + \underbrace{\operatorname{Var}(E[T\mid Z])}_{\text{disease process heterogeneity}}
$$
Eq. 3 implies that it is typically difficult or impossible to identify a heterogenous population without longitudinal data or a known hazard curve. To study the behavior of clinical models of heterogenous diseases, let's make the following assumptions:

1. Fatal disease with exponentially increasing hazard (Gompertz)
2. Fixed latent frailty $Z \sim N(0,1)$, with effect size $c\geq 0$.
3. Randomization ensures identical baseline frailty distributions.
4. Treatment immediately multiples survival time by $\beta > 1$, regardless of frailty.
5. No competing risks or censoring.

#### Model Definition

$$
h_0(t|z) = e^{a+bt+cz}
$$

$$
H_0(t\mid z)
=\int_0^t h_0(t\mid z)\,dt
=\int_0^t e^{a+bt+cz}\,dt
$$

$$
S_0(t|z) = e^{-H_0(t|z)}
$$

Instaneous hazard (4), cumulative hazard (5), and survival probability (6) are sufficient to produce the plots shown thus far. Each curve shown in Fig. 1 is for a particular frailty $z$. However, patient frailty $z$ is latent. Further, what is desired for a clinical trial readout is the marginal likelihood of survival.

#### Marginal Survival

To average over the effect of $z$ on $S(t)$, we marginalize out the variable via integration. Computationally, this was performed via quadrature using Simpson's method.
$$
S_{\mathrm{pop}}(t)=\int S_0(t\mid z)\phi(z)\,dz
$$
![population_survival](/Users/dansprague/Documents/repos/trial_opt/population_survival.png)

Fig 2. Marginal survival probability distributions from homogenous $c=0$ to highly heterogenous populations $c=2$.

What is essential to take away from this plot is that relatively small amounts of heterogeneity do not cause substantial divergence from the homogenous (lightest blue) population. However, when heterogeneity is large, the resulting survival distribution and particularly its median and expectation can no longer be considered approximately equal.  

#### Survival Benefit via Accelerated Failure Time Models (AFT)

Rather than assuming proportional hazards between arms in a trial, an increasingly common method is to estimate treatment effect on the scale actually be measured in the clinical, i.e. time.  We simple state that at any time in the placebo arm $T_0$, the time at which an equiavlent portion of people will be alive in the active arm is $T_1 = \beta T_0$.

Using this, we can derive conditional survival and hazard
$$
S_1(t|z) = S_0\left({t}/{\beta}|z\right)
$$

$$
h_1(t|z) = \frac{h_0\left(t/\beta |z\right)}{\beta}
$$

as well as conditional hazard ratio
$$
\text{HR}_{\text{cond}}(t)=\frac{1}{\beta}e^{-bt\left(1 - 1/\beta\right)}
$$
Neatly, we can show that primary benefit of the AFT is retained even after marginalizing over the population frailty.
$$
S_{\text{pop},1}(t) = S_{\text{pop},0}(t/\beta)
$$

$$
Q_1(p) = \beta Q_0(p)
$$

All quantiles simply scale by $\beta$. This effect is visualized in Fig. 3, where the time $t$ at which $p$ proportion of survivors remain is scaled precisely by $\beta$ no matter how extreme heterogeneous the population becomes with increasing $c$.

![treatment_survival](/Users/dansprague/Documents/repos/trial_opt/treatment_survival.png)

Fig 3. Survival time rescaling holds for marginal survival distributions.

#### Survival Frailty Distribution from Baye's Theorem

The probability distribution of frailty conditional on survival to time $t$ can be easily derived from quantities we already have.
$$
p\left(z|T > t\right)= \frac{S_0(t|z)\phi(z)}{S_{\text{pop}}(t)}
$$
For which we can quickly calculate the expected frailty $E[Z]$.
$$
E[f(Z)\mid T>t]
=\frac{\int f(z)S_0(t\mid z)\phi(z)\,dz}
{S_{\mathrm{pop}}(t)}
$$

#### Arm-Dependent Mortality Selection Over Time and Inflated Marginal Hazard Ratios



![survivor_frailty](/Users/dansprague/Documents/repos/trial_opt/survivor_frailty.png)

**Fig. 4** Patients with fast progression die faster than slow progressors, which incombination with the effect of drug leads to diverging frailty distributions over time.

Finally, we can show that the marginal hazard ratio $\text{HR}_{\text{marg}}$ will always be greater than or equal to the conditonal hazard ratio (hazard ratio conditioned on frailty) $\text{HR}_{\text{cond}}$ for beneficial treatment.

We can use the population hazard
$$
h_{\mathrm{pop},0}(t)
=E[h_0(t\mid Z)\mid T_0>t]
$$
to derive an expression proving that as heterogeneity $c$ increases, the marginal hazard ratio $\text{HR}_{\text{marg}}$ increases.
$$
\mathrm{HR}_{\mathrm{marg}}(t)
=
\underbrace{\mathrm{HR}_{\mathrm{cond}}(t)}_{\text{Individual treatment effect}}
\cdot
\underbrace{
\frac{E[e^{cZ}\mid T_0>t/\beta]}
{E[e^{cZ}\mid T_0>t]}
}_{\text{Differential mortality selection}}
$$

$$
\mathrm{HR}_{\mathrm{marg}}\geq\mathrm{HR}_{\mathrm{cond}}
$$

![hazard_ratios](/Users/dansprague/Documents/repos/trial_opt/hazard_ratios.png)

Fig 5. Conditional and marginal hazards over time, illustrating that increased heterogeneity leads to inflated hazard ratios. 

| Frailty effect (c) | Conditional HR | Marginal HR |
| ------------------ | -------------- | ----------- |
| 0.0                | 0.068          | 0.068       |
| 0.5                | 0.068          | 0.18        |
| 1.0                | 0.068          | 0.26        |
| 2.0                | 0.068          | 0.34        |

Table 1. Illustrative example of how increasing heterogeneity inflates estimates HR over the patient population.

#### Discussion

We have derived AFTs for heterogenous diseases and shown that HRs are not an optimal readout of efficacy in such cases because the population pool is changing over time. This advocates for measuring survival time increase directly, which is invariant under increasing heterogeneity. 
