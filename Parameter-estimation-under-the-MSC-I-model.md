In this demo we will infer the parameters for the MSC-I model with the following topology:

![](https://github.com/bpp/smbe-2025-workshop/blob/main/figs/sim-diag.png)

The tree consists of three extant populations/species and four ancestral populations, resulting in a total of 7 population size parameters ($\theta$), 3 divergence times ($\tau$), and 1 introgression probability ($\phi$). Note that $S$ and $T$ are treated as distinct ancestral populations, each with its own $\theta$ parameter. If $S$ and $T$ are instead considered part of populations $B$ and $C$, respectively, the `linked-theta` option must be used (see BPP documentation).
Based on this species tree and parameter values, we simulated 2 sequences per species (6 sequences in total) across 100 loci.

Below are the steps to create the folder structure, download the data files, and copy control files to the folders where we will run BPP:
```bash
cd
wget https://github.com/bpp/smbe-2025-workshop/raw/main/data/BPP-DEMO.tar.gz
tar zxvf BPP-DEMO.tar.gz
```
**Note:** If `wget` is not available on your machine, you can use `curl` instead:
```bash
cd
curl -L -O https://github.com/bpp/smbe-2025-workshop/raw/main/data/BPP-DEMO.tar.gz
tar zxvf BPP-DEMO.tar.gz
```

The folder structure should look like this:
```
.
|-- ABC
|   |-- abc-r1.ctl
|   `-- abc-r2.ctl
|-- BCA
|   |-- bca-r1.ctl
|   `-- bca-r2.ctl
|-- data
|   |-- concatenatedfile.txt
|   |-- Imap.txt
|   `-- mydatafile.txt
|-- MSCI
|   |-- msci-r1.ctl
|   `-- msci-r2.ctl
`-- MSCM
    |-- mscm-r1.ctl
    `-- mscm-r2.ctl

6 directories, 11 files
```

You can check if your folder structure resembles the one described above using the commands:
```bash
cd ~/BPP-DEMO
tree --charset=ascii
```

## Constructing the newick format for an MSC-I model (Optional)

To create the newick format for the MSC-I model you can use the BPP `--msci-create` utility. Revisit the section [Specifying an MSC-I model](https://github.com/bpp/smbe-2025-workshop/wiki/Models-of-gene-flow#specifying-an-msc-i-model) if you need help.

The MSC-I newick format is already provided for you in the files `msci-r1.ctl` and `msci-r2.ctl`. Below are the steps how to create it.
Create a file called `msci-defs.txt` and use the following specifications to define the MSC-I model:

```
tree (A,(B,C)V)R;
hybridization V B, R C as S T tau=no,yes phi=0.3
```
You can create the file with the following commands without the need of using an editor:
```bash
cd ~/BPP-DEMO
echo 'tree ((A,B)V,C)R;' > msci-defs.txt
echo 'hybridization V B, R C as S T tau=no,yes phi=0.3' >> msci-defs.txt
```

and then run the `--msci-create` switch:
```bash
bpp --msci-create msci-defs.txt
```

You should obtain the following newick string, which is already included in your control files:
```
((A,(T[&phi=0.300000,tau-parent=no],B)S)V, (C)T[&phi=0.700000,tau-parent=yes])R;
```

For more information on the `--msci-create` option, see the [documentation](https://github.com/bpp/bpp/releases/download/v4.8.2/msci-create.pdf) or section [Specifying an MSC-I model](https://github.com/bpp/smbe-2025-workshop/wiki/Models-of-gene-flow#specifying-an-msc-i-model).

## Running BPP

**Note:** If you are running BPP on **your own PC** please follow the [Installation](Installation) instructions to obtain a BPP binary for your operating system and computer architecture.

We will use the following control file for the inference (which already includes the correct MSC-I model):

```
          seed = -1

       seqfile = ../data/mydatafile.txt
      Imapfile = ../data/Imap.txt
       jobname = msci-r1

  species&tree = 3 A B C 
                   2 2 2
                   ((A,(B ,T[&phi=0.6,&tau-parent=no])S)V,(C)T[tau-parent=yes])R;

       usedata = 1  * 0: no data (prior); 1:seq like
         nloci = 50 * number of data sets in seqfile

     cleandata = 1    * remove sites with ambiguity data (1:yes, 0:no)?

    thetaprior = gamma 3 200   # gamma(a, b) for theta
      tauprior = gamma 3 200   # gamma(a, b) for root tau
      phiprior = 1 1           # Beta(a, b) for phi

      finetune = 1

         print = 1 0 0 0   * MCMC samples, locusrate, heredityscalars, Genetrees
        burnin = 32000
      sampfreq = 2
       nsample = 500000
       #threads = 2 3 1
```

Check that the BPP control files `BPP-DEMO/MSCI/msci-r1.ctl` and `BPP-DEMO/MSCI/msci-r2.ctl` point to the right PHYLIP (sequence alignment) and map files. They should have the following form:

```
 seqfile = ../data/mydatafile.txt
Imapfile = ../data/Imap.txt
```

You can check by:
```bash
cd ~/BPP-DEMO/MSCI/
grep 'seqfile =\|Imapfile =' msci-r{1,2}.ctl
```

Finally, run bpp:

```bash
cd ~/BPP-DEMO/MSCI
bpp --cfile msci-r1.ctl
```

If you run into problems with core pinning, or BPP exits with the error: "Error while pinning thread to core." then try running BPP with the `--no-pin` option:

```bash
bpp --no-pin --cfile msci-r1.ctl
```

Typically, we need to make at least two runs in order to check for convergence. We will compare runs when they finish.

### :zzz: Synchronization point: Make sure everybody reached this stage

Once the analysis is complete, we will examine the BPP output. The initial section contains a table summarizing the node relationships in the species tree, along with details of any nodes involved in hybridization or introgression events.
See a sample [output file](https://raw.githubusercontent.com/bpp/smbe-2025-workshop/main/output/msci/msci-r1.txt) for the MSC-I analysis.

```
Analysis started at: Thu Jul 17 12:32:51 2025
Using BPP version: 4.8.5
pver sha1: eb6e8ab5b5817dc11767a317a276d89994004284
Command: bpp --cfile msci-r1.ctl 

Seed: 42845557 (randomly generated)
Initial species tree: ((A,(B ,T[&phi=0.6,&tau-parent=no])S)V,(C)T[tau-parent=yes])R;
Species tree contains hybridization/introgression events.

Hybridization events: 1
Bidirectional introgressions: 0
Label        Node  Child1  Child2  Parent
A               0     N/A     N/A       4
B               1     N/A     N/A       5
C               2     N/A     N/A       6
R               3       4       6     N/A
V               4       0       5       3
S               5       1       7       4
T               6       2     N/A       3   [tau = 1, phi = 0.400000, prop_tau = 1, has_phi = 0]
T               7     N/A     N/A       5   Mirrored hybridization node [Hybrid = T (6)]   [tau = 0, phi = 0.600000, prop_tau = 0, has_phi = 1]  phi_T : S -> T


 Locus | Model | Sequences | Length | Ambiguous sites | Compressed | Base freqs 
-------+-------+-----------+--------+-----------------+------------+------------
     1 |  JC69 |         6 |   1000 |               0 |          8 |      Fixed 
     2 |  JC69 |         6 |   1000 |               0 |         13 |      Fixed 
.
.
.
```
The last two lines of the output table:
```
T               6       2     N/A       3   [tau = 1, phi = 0.400000, prop_tau = 1, has_phi = 0]
T               7     N/A     N/A       5   Mirrored hybridization node [Hybrid = T (6)]   [tau = 0, phi = 0.600000, prop_tau = 0, has_phi = 1]  phi_T : S -> T
```
indicate that node `T` is a *hybridization node*, which has two parents and therefore appears twice in the table - once for each parent: node `R` (index 3) and node `S` (index 5).
The parameter `phi_T : S -> T` ($\varphi_T$) specifies the proportion of genetic information in **T** that originates from population **S**.

The next section of the output displays values printed to the screen during the MCMC run. These can be grouped into three main categories:
* **Progress indicator:** The first column reports the percentage of the MCMC run completed. Negative values indicate that the chain is still in the burn-in phase.
* **Acceptance proportions:** The next block of columns shows the acceptance rates (`Pjump`) for each enabled MCMC move. In this example,nine proposals are active.
* **Chain state summaries:** The remaining columns display running averages for a subset of model parameters. In this case we have three population sizes ($\theta$), three divergence times ($\tau$), the introgression probability ($\varphi$), the sum of gene tree log-densities, and the mean log-likelihood.

Since the `finetune` option was set to 1, BPP adaptively tunes step-lengths during the burn-in phase to target acceptance rates around 30%. It typically performs four rounds of tuning, reporting:
* `Current Pjump`: current acceptance proportions for each MCMC move
* `Current finetune`: current step-length values (tuning parameters), and
* `New finetune`: the updated values optimized for the next phase of sampling


BF:
```bash
bpp --bfdriver mscm.ctl --points 32
for i in {1..32}; do sed -i "s/mscm/mscm-${i}/" mscm.ctl.$i; done
```