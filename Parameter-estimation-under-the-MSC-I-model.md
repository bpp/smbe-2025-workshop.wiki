In this demo we will infer the parameters for the MSC-I model with the following topology:

![](https://github.com/bpp/smbe-2025-workshop/blob/main/figs/sim-diag.png)

The tree consists of three extant populations/species and four ancestral populations, resulting in a total of 7 population size parameters ($\theta$), 3 divergence times ($\tau$), and 1 introgression probability ($\phi$). Note that $S$ and $T$ are treated as distinct ancestral populations, each with its own $\theta$ parameter. If $S$ and $T$ are instead considered part of populations $B$ and $C$, respectively, the `linked-theta` option must be used (see BPP documentation).
Based on this species tree and parameter values, we simulated 2 sequences per species (6 sequences in total) across 100 loci.

If you are running BPP on **your own PC** please follow the [Installation](Installation) instructions to obtain a BPP binary for your operating system and computer architecture.
