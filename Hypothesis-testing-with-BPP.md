## Background

In **model selection** we want to choose between two models $M_1$ and $M_0$ on the basis of observed data $X$. The parameters of each model are represented by vectors $\theta_1$ and $\theta_2$. We assess the two models using the **Bayes Factor**, i.e. the **ratio of marginal likelihood values** for the two models:

$$ B_{10} = \frac{f(X\ |\ M_1)}{f(X\ |\ M_0)} $$

where 

$$ f(X\ |\ M) = \int_\theta f(X\ |\ \theta, M) f(\theta\ |\ M)d\theta $$

is the marginal likelihood for model $M$. It is a likelihood function that has been integrated over the parameter space, i.e. the probability of generating the observed sample for all possible parameter values. You may think of it as the probability of the model (but it's not).

(**Start of note:** If you want to consider the probability of a model given the data, you could use Bayes' theorem:

$$ P(M_k\ |\ X) = \frac{P(X\ |\ M_k)P(M_k)}{P(X)} $$

where $P(X) = \sum_j P(X\ |\ M_j)P(M_j)$ is the total probability of the data considering all possible models.  **End of note**)

For $B_{10}>1$ we have evidence in favor of $M_1$, while $B_{10}<1$ means evidence in favor of $M_0$. We typically operate on log-scale, and we consider the test is significant when $|\log B_{10}| > 4.6$ (i.e., $|B_{10}| > 100$). Below is a table from Kass and Raftery, 1995 

| $2\log_e(B_{10})$ |  $B_{10}$ |      Evidence against $M_0$        |
| ----------------- | :-------: | :--------------------------------: |
| 0 to 2            | 1 to 3    | not worth more than a bare mention |
| 2 to 6            | 3 to 20   | positive                           |
| 6 to 10           | 20 to 150 | strong                             |
| >10               | >150      | very strong                        |

To approximate the marginal likelihood, we will use the path-sampling or thermodynamic integration approach, which requires us to generate a series of so-called power posteriors, defined as

$$ f(\theta\ |\ X) \propto f(X\ |\ \theta)^\beta f(\theta), \quad \beta \in [0,1] $$

which becomes the prior if $\beta = 0$ or the posterior if $\beta=1$, so that different values of $\beta$ form a path from the prior to the posterior. The rationale is that varying $\beta$ smoothly interpolates between the prior and posterior, allowing us to connect the two distributions. The logarithm of the marginal likelihood $f(X) = \int_\theta f(\theta)f(X\ |\ \theta)d\theta,$ is then given by

$$ \log f(X\ |\ M) = \int_0^1 {\cal E}_\beta \\{ \log f(X\ |\ M) \\} d\beta $$

We use Gaussian quadrature to approximate the integral over $\beta$, using $n=8$ integration points in the Gauss-Legendre rule. The $\beta$ values are given as $\beta_i = \frac{1}{2}(x_i + 1)$, for $i=1,\ldots,n$, where $x_i$, with $-1 < x_i < 1$, are the standard Gauss-Legendre points. For each $\beta_i$, we run an MCMC algorithm to generate a sample from the power posterior distribution, and then calculate the average of $\log f(X | \theta)$ over the MCMC sample as an approximation to the expectation ${\cal E}_{\beta_k}\\{ \log f(X\ |\ \theta)\\}$. The integral is then approximated by

$$ \log f(X\ |\ M) \approx \frac{1}{2} \sum_{i=1}^n w_i \times {\cal E}_{\beta_i} \\{\log f(X\ |\ \theta)\\} $$

Determining the number of steps required can be challenging, but we can repeat the analysis with increasing numbers of steps to check the stability of the marginal lnL estimate.
We will use 8 steps here to expedite the process, but we will also examine some results with 32 steps to assess the impact of the number of steps on marginal lnL estimates and model selection outcomes.

## Practical 1: Estimating Marginal Likelihoods for Model Comparison

Here, we will compare the fit of four models on our simulated data:

![](https://github.com/bpp/smbe-2025-workshop/blob/main/figs/4-small.png)

<table>
  <tr>
    <td><b>Model</b></td><td><b>Description</b></td><td><b>Control file</b></td>
  </tr>
  <tr>
    <td>MSC-I</td><td>Episodic introgression from B to C</td><td><a href="https://github.com/bpp/smbe-2025-workshop/blob/main/data/msci.ctl">msci.ctl</a></td>
  </tr>
  <tr>
    <td>ABC</td><td>No gene flow, A and B sister</td><td><a href="https://github.com/bpp/smbe-2025-workshop/blob/main/data/abc.ctl">abc.ctl</a></td>
  </tr>
  <tr>
    <td>BCA</td><td>No gene flow, B and C sister</td><td><a href="https://github.com/bpp/smbe-2025-workshop/blob/main/data/bca.ctl">bca.ctl</a></td>
  </tr>
  <tr>
    <td>MSC-M</td><td>Continuous migration from B to C</td><td><a href="https://github.com/bpp/smbe-2025-workshop/blob/main/data/mscm.ctl">mscm.ctl</a></td>
  </tr>
</table>

We will use the directory structure from the previous practical.
```bash
cd
mkdir -p BPP-DEMO/{MSCI,MSCM,BCA,ABC}
cd BPP-DEMO
wget -O MSCI/msci.ctl https://raw.githubusercontent.com/bpp/smbe-2025-workshop/refs/heads/main/data/msci.ctl
wget -O MSCM/mscm.ctl https://raw.githubusercontent.com/bpp/smbe-2025-workshop/refs/heads/main/data/mscm.ctl
wget -O ABC/abc.ctl https://raw.githubusercontent.com/bpp/smbe-2025-workshop/refs/heads/main/data/abc.ctl
wget -O BCA/abc.ctl https://raw.githubusercontent.com/bpp/smbe-2025-workshop/refs/heads/main/data/bca.ctl
```
**Note:** If you don't have `wget` installed you can use `curl`:

```bash
# Alternative -- if wget not available
cd
mkdir -p BPP-DEMO/{MSCI,MSCM,BCA,ABC}
cd BPP-DEMO
curl -L -o MSCI/msci.ctl https://raw.githubusercontent.com/bpp/smbe-2025-workshop/refs/heads/main/data/msci.ctl
curl -L -o MSCM/mscm.ctl https://raw.githubusercontent.com/bpp/smbe-2025-workshop/refs/heads/main/data/mscm.ctl
curl -L -o ABC/abc.ctl https://raw.githubusercontent.com/bpp/smbe-2025-workshop/refs/heads/main/data/abc.ctl
curl -L -o BCA/abc.ctl https://raw.githubusercontent.com/bpp/smbe-2025-workshop/refs/heads/main/data/bca.ctl
```

#### Generate control files

Next, we generate 32 control files for each model using the Gauss–Legendre quadrature rule. These are used for thermodynamic integration to estimate marginal likelihoods. 

```bash
# Generate 32 control files for each model using the Gauss–Legendre quadrature rule
# These are used for thermodynamic integration to estimate marginal likelihoods
cd MSCI; bpp --bfdriver msci.ctl --points 32; cd ../
cd MSCM; bpp --bfdriver mscm.ctl --points 32; cd ../
cd ABC; bpp --bfdriver abc.ctl --points 32; cd ../
cd BCA; bpp --bfdriver abc.ctl --points 32; cd ../

# Each generated control file is named model.ctl.X (X = 1..32) and has the same jobname (e.g. "msci")
# We now update the jobname in each control file to ensure uniqueness, e.g. jobname = msci-X
# and avoid having different runs write to the same files
for i in {1..32}; do sed -i "s/msci/msci-${i}/" MSCI/msci.ctl.$i; done
for i in {1..32}; do sed -i "s/mscm/mscm-${i}/" MSCM/mscm.ctl.$i; done
for i in {1..32}; do sed -i "s/abc/abc-${i}/" ABC/abc.ctl.$i; done
for i in {1..32}; do sed -i "s/bca/bca-${i}/" BCA/bca.ctl.$i; done
```

To verify the result, inspect one of the generated control files:
```bash
# Display the MSCI control file for integration point 3
cat MSCI/msci.ctl.3
```

If everything worked correctly, you should see that:
* The `jobname` is unique to the control file, e.g.:
```
jobname = msci-3
```

* The `BayesFactorBeta` value is set appropriately for the integration point, e.g.:
```
BayesFactorBeta = 0.017619   # w=0.025392
```
* A file named `msci.ctl.betaweights.csv` has been created inside the `MSCI/` folder. This file contains the integration weights and temperatures used for thermodynamic integration (`model.ctl.betaweights.csv` is generated in each `MODEL/` directory).

#### Running BPP (or maybe not?)

Next, BPP should be run on all 128 control files (32 per model) to generate the power posterior samples required for estimating the marginal likelihood of each model via thermodynamic integration. However, since this step is computationally intensive, we will skip running it here. Instead, we provide the output files from completed runs below, which will be used to compute the marginal likelihoods.

```bash
cd
cd BPP-DEMO

# Download the archive containing output from precomputed runs
wget https://github.com/bpp/smbe-2025-workshop/raw/main/output/BF.tar.gz

# Alternatively, using curl:
# curl -L -O https://github.com/bpp/smbe-2025-workshop/raw/main/output/BF.tar.gz

# Extract the archive
tar zxvf BF.tar.gz
```

After extraction, you should see a directory named `BF/` containing four subdirectories: `MSCI/`, `MSCM/`, `ABC/`, and `BCA/`. Each of these contains:
* 32 BPP output files (one for each power posterior point)
* A `model.ctl.betaweights.csv` file containing the integration weights and temperatures.

#### Calculating marginal likelihoods and deciding on best fitting model

Calculate the marginal likelihood for the `MSCI` model:

```bash
cd BF/MSCI

# Extract BFbeta values from each of the 32 output files and write them to col32.txt
grep BFbeta msci-{1..32}.txt | cut -d '=' -f 3 | sed 's/^ //' > col32.txt;

# # Combine integration weights from the CSV file with BFbeta values
paste -d ',' <(tail -n +2 msci.ctl.betaweights.csv) col32.txt > bf.txt

# # Fix formatting issue: remove extra comma (resulting from paste on a CSV with a leading empty column)
sed -i 's/,,/,/' bf.txt

# Compute the marginal likelihood using the trapezoidal rule approximation:
# Multiply weight × BFbeta for each line, sum the products, then divide by 2
cut -f 2,3 -d',' bf.txt | tail -n +2 | awk -F ',' '{printf "%.6f\n", $1 * $2}' | paste -sd+ | bc -l | awk '{printf "%.6f\n", $1/2}'
```

You can repeat the same procedure for the remaining three models (ABC, BCA, and MSCM) by replacing the directory and file name prefixes accordingly. The following loop automates the marginal likelihood calculation for each model:

```bash
cd ../  # move back to the BF/ directory

for model in ABC BCA MSCM; do
  cd $model

  # Extract BFbeta values
  grep ${model,,}-{1..32}.txt -e BFbeta | cut -d '=' -f 3 | sed 's/^ //' > col32.txt

  # Combine integration weights with BFbeta values
  paste -d ',' <(tail -n +2 ${model,,}.ctl.betaweights.csv) col32.txt > bf.txt

  # Remove any extra comma from the third column
  sed -i 's/,,/,/' bf.txt

  # Compute marginal likelihood
  echo -n "$model marginal log-likelihood: "
  cut -f 2,3 -d',' bf.txt | tail -n +2 | awk -F ',' '{printf "%.6f\n", $1 * $2}' | paste -sd+ | bc -l | awk '{printf "%.6f\n", $1/2}'

  cd ..
done
```
Compare your computed marginal likelihood values with the [reference results](https://raw.githubusercontent.com/bpp/smbe-2025-workshop/refs/heads/main/output/bf-results.txt) to verify correctness.

Based on the marginal likelihoods, determine which model provides the best fit to the data.

#### Plotting E[log-likelihood] vs β for Thermodynamic Integration

[This script](https://raw.githubusercontent.com/bpp/smbe-2025-workshop/refs/heads/main/scripts/bf-plot.py) reads a CSV file (`bf.txt`) containing three columns:

- `beta`: the power posterior parameter (β), ranging from 0 (prior) to 1 (posterior),
- `weight`: the Gauss–Legendre quadrature weights,
- `ElnfX`: the average log-likelihood computed from MCMC samples at each β.

and plots the expected log-likelihood  

$$ \mathbb{E}_{\beta}[\log p(X \mid \theta)] $$

against β to assess the smoothness of the thermodynamic integration path.

Below is an example plot for the MSCI model.
![](https://github.com/bpp/smbe-2025-workshop/blob/main/figs/bfplot.png)

## Practical 2: Bayes factor approximation with the Savage-Dickey density ratio

When comparing **nested models**, we can approximate the Bayes factor using the **Savage–Dickey density ratio**. This method avoids the computational cost of thermodynamic integration and quadrature, making it a convenient alternative when applicable.

Suppose we have a scalar parameter $\phi$ (e.g., an introgression probability), and we want to compare:
* Model $M_1$: $\phi$ is a free parameter (e.g., introgression is allowed),
* Model $M_0$: $\phi = \phi_0$ is fixed (e.g., no introgression, so $\phi_0 = 0$).

These models are nested, since $M_0$ is a special case of $M_1$ with a fixed parameter value.

Let $(\phi^{(1)},\phi^{(2)},\ldots,\phi^{(N)})$ be an MCMC sample from the **posterior distribution** $\pi(\phi\ |\ X)$ under model $M_1$. These are the $\phi$ values (introgression probability) sampled during the MCMC, with the values for other parameters ignored.

To approximate the Bayes factor, we define a *null region* or region of null effects,around $\phi_0$, for example:

 $$ ø := \\{ \phi\ :\ |\phi - \phi_0| < \varepsilon\\} $$

The null region is a small part of the parameter space for $M_1$ that represents $M_0$, i.e. represnts value of $\phi$ that are "effectively zero" within a small tolerance $\varepsilon$.

The Bayes factor in favor of $M_1$ over $M_0$ is then approximated by:

$$ B_{10,\varepsilon} = \frac{1 - \mathbb{P}(ø\ |\ X)}{\mathbb{P}(ø\ |\ X)} / \frac{1 - \mathbb{P}(ø)}{\mathbb{P}(ø)} \approx \frac{\mathbb{P}(ø)}{\mathbb{P}(ø\ |\ X)}$$

Here:
* $\mathbb{P}(ø)$ is the **prior probability** that $\phi$ lies in the null region (under model $M_1$),
* $\mathbb{P}(ø \mid X)$ is the **posterior probability** that $\phi$ lies in the null region (based on the MCMC samples under $M_1$).

The approximation reflects how much more (or less) plausible the null region becomes after observing the data.

**Note**: this is **not** a log Bayes factor.

### Intuition Behind the Savage–Dickey Ratio

Think of the Bayes factor as a measure of how much the data **compress** or **concentrate** the probability mass around $\phi_0$ (the null hypothesis). If the data strongly support the null, then the posterior will place **more mass** near $\phi_0$ than the prior did, and the Bayes factor will favor $M_0$.

- If the **posterior concentrates** around $\phi = 0$ compared to the prior, we gain evidence *against* gene flow.
- If the **posterior spreads away** from $\phi = 0$, placing less mass in the null region, we gain evidence *for* gene flow (i.e., support for $M_1$).

This method is especially useful because it allows us to quantify support for or against the null without requiring marginal likelihood estimation over the full parameter space.


### Comparing the MSCI against the ABC model

To compare **model MSCI** (episodic introgression from population `B` to `C`) against **model ABC** (no gene flow), we set $\phi_0 = 0$ to represent the null hypothesis of no introgression. We define a small **null region** around $\phi_0$ using a cutoff value of 0.01, i.e., we treat $\phi < 0.01$ as effectively equivalent to no gene flow.

- The **posterior probability** of the null region is estimated as the proportion of $\phi$ values in the MCMC sample (from model MSCI) that are **less than 0.01**.
- The **prior probability** of the null region is calculated using the cumulative distribution function (CDF) of the prior on $\phi$, which is assumed to follow a $\mathrm{Beta}(a, b)$ distribution.

The Bayes factor in favor of **model MSCI** over **ABC** is then approximated as the ratio of the prior to the posterior probability of the null region:

$$
B_{10} \approx \frac{\mathbb{P}(\phi < 0.01)}{\mathbb{P}(\phi < 0.01 \mid X)}
$$

This quantifies how much more (or less) likely the data make the null region compared to the prior belief.




The python code below illustrates the calculation.

```python
import pandas as pd

# set our cutoff
cutoff = 0.01

# read the MCMC file for model 2 as a table
data = pd.read_table('msci-r1.mcmc.txt')

# posterior is the proportion of phi samples smaller than cutoff in the MCMC file
posterior =  len(data.loc[data['phi:8<-6:T<-S'] < cutoff]) / len(data)

# calculate prior
# Note: the prior can be calculated using: scipy.stats.beta.cdf(cutoff,a=1,b=1)
# but since Beta(a=1,b=1) corresponds to the uniform distribution, then the cdf = cutoff.
prior = cutoff

# calculate bayes factor
bf = prior / posterior

```

You can download the following [script file](https://raw.githubusercontent.com/bpp/smbe-2025-workshop/main/scripts/savage-dickey.py):
```
wget https://raw.githubusercontent.com/bpp/smbe-2025-workshop/scripts/savage-dickey.py
chmod +x savage-dickey.py
./savage-dickey.py 0.01 "phi:8<-6:T<-S" 1 1 mcmc-r1.mcmc.txt
```
**Note:** it's important to enclose the column name "phi:8<-6:T<-S" in quotes to escape the character <-, which may otherwise cause issues with the linux shell (bash).

The syntax is: `./savage-dickey.py cutoff column beta_prior_a beta_prior_b mcmcfile`

You can use the MCMC file from the previous exercise:
```bash
wget https://raw.githubusercontent.com/bpp/smbe-2025-workshop/main/output/msci-r1.tar.gz
tar zxvf msci-r1.tar.gz

./savage-dickey.py 0.01 "phi:8<-6:T<-S" 1 1 mcmc-r1.mcmc.txt
```
Based on the Bayes factor approximation, decide which model provides the best fit to the data.