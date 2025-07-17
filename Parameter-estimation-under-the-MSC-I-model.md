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

```
-*- Terms index -*-

  Prgs: progress of MCMC run (negative progress means burnin)
  Gage: gene-tree age proposal
  Gspr: gene-tree SPR proposal
   th1: species tree theta proposal (tips)   (sliding window)
   th2: species tree theta proposal (inner)  (sliding window)
   thg: species tree theta proposal (inner)  (gibbs sampler)
   tau: species tree tau proposal
   mix: mixing proposal
  phis: MSC-I phi parameter proposal (sliding window)
  phig: MSC-I phi parameter proposal (gibbs sampler)
theta1: mean theta of node 1
theta2: mean theta of node 2
theta3: mean theta of node 3
  tau1: mean tau of node 3
  tau2: mean tau of node 4
  tau3: mean tau of node 5
  phi1: mean of phi_T : S -> T
log-PG: log-probability of gene trees (MSC-I)
 log-L: mean log-L of observing data

     |            Acceptance proportions            |
Prgs | Gage Gspr  th1  th2  thg  tau  mix phis phig | theta1 theta2 theta3    tau1   tau2   tau3    phi1      log-PG         log-L
----------------------------------------------------------------------------------------------------------------------------------

                     Gage    Gspr     th1     th2     tau     mix    phis  
Current Pjump:     0.28163 0.56712 0.94917 0.80529 0.17525 0.01450 0.99933
Current finetune:  5.00000 0.00100 0.00050 0.00200 0.00100 0.30000 0.00100
New finetune:      4.64845 0.00243 0.01226 0.01243 0.00055 0.01341 0.10000

=> 'finetune = 1 Gage:4.648455 Gspr:0.002427 th1:0.012264 th2:0.012431 tau:0.000554 mix:0.013413 phis:0.100000'


                     Gage    Gspr     th1     th2     tau     mix    phis  
Current Pjump:     0.28200 0.36166 0.10854 0.27764 0.37658 0.61600 0.28883
Current finetune:  4.64845 0.00243 0.01226 0.01243 0.00055 0.01341 0.10000
New finetune:      4.32798 0.00304 0.00414 0.01137 0.00073 0.03822 0.09570

=> 'finetune = 1 Gage:4.327979 Gspr:0.003040 th1:0.004144 th2:0.011370 tau:0.000731 mix:0.038216 phis:0.095699'


                     Gage    Gspr     th1     th2     tau     mix    phis  
Current Pjump:     0.28160 0.30467 0.48495 0.32549 0.27233 0.30975 0.21858
Current finetune:  4.32798 0.00304 0.00414 0.01137 0.00073 0.03822 0.09570
New finetune:      4.02320 0.00310 0.00776 0.01252 0.00065 0.03967 0.06715

=> 'finetune = 1 Gage:4.023201 Gspr:0.003096 th1:0.007757 th2:0.012520 tau:0.000654 mix:0.039674 phis:0.067147'

   0%  0.28 0.30 0.27 0.37 0.93 0.31 0.31 0.36 1.00   0.0190 0.0222 0.0149  0.0146 0.0102 0.0055  0.5587  1000.53331  -91552.28863  0:33

                     Gage    Gspr     th1     th2     tau     mix    phis  
Current Pjump:     0.28186 0.30002 0.27179 0.37250 0.30975 0.30838 0.35890
Current finetune:  4.02320 0.00310 0.00776 0.01252 0.00065 0.03967 0.06715
New finetune:      3.74383 0.00310 0.00693 0.01628 0.00068 0.04097 0.08331

=> 'finetune = 1 Gage:3.743835 Gspr:0.003096 th1:0.006925 th2:0.016278 tau:0.000679 mix:0.040973 phis:0.083312'

   5%  0.28 0.30 0.31 0.30 0.93 0.30 0.29 0.32 1.00   0.0190 0.0222 0.0149  0.0147 0.0102 0.0055  0.5603   978.74634  -91552.07125  1:26
  10%  0.28 0.30 0.31 0.31 0.93 0.30 0.29 0.33 1.00   0.0190 0.0221 0.0149  0.0147 0.0102 0.0055  0.5621   977.38020  -91552.12934  2:19
  15%  0.28 0.30 0.31 0.31 0.93 0.30 0.29 0.34 1.00   0.0190 0.0221 0.0149  0.0147 0.0102 0.0055  0.5622   974.46918  -91552.15831  3:12
  20%  0.28 0.30 0.31 0.31 0.93 0.30 0.29 0.34 1.00   0.0190 0.0221 0.0148  0.0147 0.0102 0.0055  0.5627  1003.70691  -91552.15724  4:05
  25%  0.28 0.30 0.30 0.31 0.93 0.30 0.29 0.35 1.00   0.0190 0.0221 0.0149  0.0147 0.0102 0.0055  0.5627   976.45716  -91552.16338  4:57
  30%  0.28 0.30 0.30 0.31 0.93 0.30 0.29 0.35 1.00   0.0190 0.0221 0.0149  0.0147 0.0102 0.0055  0.5629   964.34402  -91552.15977  5:50
  35%  0.28 0.30 0.30 0.31 0.93 0.30 0.29 0.35 1.00   0.0190 0.0221 0.0149  0.0147 0.0102 0.0055  0.5627   981.42520  -91552.16728  6:43
  40%  0.28 0.30 0.30 0.31 0.93 0.30 0.29 0.36 1.00   0.0190 0.0221 0.0149  0.0147 0.0102 0.0055  0.5624   967.92465  -91552.17361  7:36
  45%  0.28 0.30 0.30 0.31 0.93 0.30 0.29 0.36 1.00   0.0190 0.0221 0.0149  0.0147 0.0102 0.0055  0.5625   995.65632  -91552.17672  8:29
  50%  0.28 0.30 0.30 0.31 0.93 0.30 0.29 0.36 1.00   0.0190 0.0222 0.0149  0.0147 0.0102 0.0055  0.5623   985.00244  -91552.17691  9:21
  55%  0.28 0.30 0.30 0.31 0.93 0.30 0.29 0.36 1.00   0.0190 0.0222 0.0149  0.0147 0.0102 0.0055  0.5622   983.70029  -91552.17126  10:14
  60%  0.28 0.30 0.30 0.31 0.93 0.30 0.29 0.36 1.00   0.0190 0.0222 0.0149  0.0147 0.0102 0.0055  0.5622   982.91217  -91552.16768  11:07
  65%  0.28 0.30 0.30 0.31 0.93 0.30 0.29 0.36 1.00   0.0190 0.0222 0.0149  0.0147 0.0102 0.0055  0.5620  1010.94974  -91552.17429  12:00
  70%  0.28 0.30 0.30 0.31 0.93 0.30 0.29 0.37 1.00   0.0190 0.0222 0.0149  0.0147 0.0102 0.0055  0.5621   990.93069  -91552.17508  12:52
  75%  0.28 0.30 0.30 0.32 0.93 0.30 0.29 0.37 1.00   0.0190 0.0222 0.0149  0.0147 0.0102 0.0055  0.5621  1002.27758  -91552.17918  13:45
  80%  0.28 0.30 0.30 0.32 0.93 0.30 0.29 0.37 1.00   0.0190 0.0222 0.0149  0.0147 0.0102 0.0055  0.5622   953.05149  -91552.17853  14:38
  85%  0.28 0.30 0.30 0.32 0.93 0.30 0.29 0.37 1.00   0.0190 0.0222 0.0148  0.0147 0.0102 0.0055  0.5621   981.00235  -91552.19010  15:31
  90%  0.28 0.30 0.30 0.32 0.93 0.30 0.29 0.37 1.00   0.0190 0.0222 0.0148  0.0147 0.0102 0.0055  0.5620   970.46585  -91552.19161  16:23
  95%  0.28 0.30 0.30 0.32 0.93 0.30 0.29 0.37 1.00   0.0190 0.0222 0.0149  0.0147 0.0102 0.0055  0.5620   988.45288  -91552.18697  17:16
 100%  0.28 0.30 0.30 0.32 0.93 0.30 0.29 0.37 1.00   0.0190 0.0222 0.0149  0.0147 0.0102 0.0055  0.5620  1002.64332  -91552.19175  18:09

18:09 spent in MCMC
```

The last part provides a summary:
```
Node-Index  Node-Type  Node-Label
---------------------------------
1           Tip        A
2           Tip        B
3           Tip        C
4           Root       R
5           Inner      V
6           Inner      S
7           Hybrid     T (parental node index: 4)
8           Hybrid     T (parental node index: 6)

 param      mean     median      S.D       min       max       2.5%     97.5%    2.5%HPD   97.5%HPD      ESS*         Eff*      rho1  
--------------------------------------------------------------------------------------------------------------------------------------
theta:1   0.019038  0.018690   0.003308  0.008774  0.043866  0.013581  0.026472  0.013036  0.025650  416095.480195  0.832191  0.064943
theta:2   0.022166  0.021487   0.005086  0.008891  0.063254  0.014222  0.033971  0.013381  0.032448  303253.301151  0.606507  0.149362
theta:3   0.014855  0.014492   0.003035  0.005922  0.041884  0.009997  0.021833  0.009453  0.020935  348492.754060  0.696986  0.101351
theta:4   0.010112  0.009976   0.001817  0.003898  0.021425  0.006948  0.014055  0.006741  0.013765   49612.518639  0.099225  0.415366
theta:5   0.011982  0.011669   0.003027  0.001285  0.043703  0.006990  0.018780  0.006514  0.018060   85754.605419  0.171509  0.495615
theta:6   0.008378  0.008171   0.001930  0.002315  0.024189  0.005209  0.012731  0.004884  0.012242   72961.218000  0.145922  0.478880
theta:7   0.013889  0.012469   0.007234  0.000286  0.086353  0.004072  0.031682  0.002644  0.028255  165590.441899  0.331181  0.296043
tau:4     0.014691  0.014674   0.000920  0.010846  0.020790  0.012937  0.016546  0.012892  0.016495   13200.545538  0.026401  0.879924
tau:5     0.010225  0.010226   0.000545  0.007661  0.012782  0.009157  0.011293  0.009157  0.011293   65124.468272  0.130249  0.673265
tau:6     0.005504  0.005506   0.000396  0.003584  0.007424  0.004725  0.006279  0.004721  0.006273   67347.804621  0.134696  0.708571
tau:7     0.005504  0.005506   0.000396  0.003584  0.007424  0.004725  0.006279  0.004721  0.006273   67347.804621  0.134696  0.708571
phi:8<-6  0.562016  0.561422   0.073426  0.235804  0.909851  0.420214  0.707661  0.418980  0.706353   50046.545917  0.100093  0.364061

lnL       -91552.183775  -91551.837000  11.100254  -91606.058000  -91508.759000  -91574.908000  -91531.330000  -91574.190000  -91530.746000  243577.088819  0.487154  0.216364

List of nodes, taus and thetas:
Node (+1)       Tau      Theta    Label
0          0.000000   0.019038    A [ A ]
1          0.000000   0.022166    B [ B ]
2          0.000000   0.014855    C [ C ]
3          0.014691   0.010112    R [ A B C ]
4          0.010225   0.011982    V [ A B C ]
5          0.005504   0.008378    S [ B C ]
6          0.005504   0.013889    T [ C ]
7          0.005504  -1.000000    T [ C ]

Species tree network:
((A,(B,T[&phi=0.562016,tau-parent=no])S)V, (C)T[&phi=0.437984,tau-parent=yes])R;

Species tree network with attributes (thetas and tau 95% HPD), and branch lengths (tau difference):
((A: 0.010225, (B: 0.005504, T: 0.000000)S[&height_95%_HPD={0.00472100, 0.00627300}, theta=0.0083779]: 0.004720)V[&height_95%_HPD={0.00915700, 0.01129300}, theta=0.0119824]: 0.004467, (C: 0.005504)T[&height_95%_HPD={0.00472100, 0.00627300}, theta=0.0138892]: 0.009187)R[&height_95%_HPD={0.01289200, 0.01649500}, theta=0.0101116];

Species tree network with taus and thetas:
((A #0.019038, (B #0.022166, T[&phi=0.562016,tau-parent=no]:0.005504 )S:0.005504 #0.008378)V:0.010225 #0.011982, (C #0.014855)T[&phi=0.437984,tau-parent=yes]:0.005504 #0.013889)R:0.014691 #0.010112;
```
<table>
  <tr>
  <td><b>param</b></td>
  <td><b>mean</b></td>
  <td><b>median</b></td>
  <td><b>S.D</b></td>
  <td><b>min</b></td>
  <td><b>max</b></td>
  <td><b>2.5%</b></td>
  <td><b>97.5%</b></td>
  <td><b>2.5%HPD</b></td>
  <td><b>97.5%HPD</b></td>
  <td><b>ESS</b></td>
  <td><b>Eff</b></td>
  <td><b>rho1</b></td>
  </tr>
  <tr>
  <td><b>theta:1</b></td>
  <td>0.019038</td>
  <td>0.018690</td>
  <td>0.003308</td>
  <td>0.008774</td>
  <td>0.043866</td>
  <td>0.013581</td>
  <td>0.026472</td>
  <td>0.013036</td>
  <td>0.025650</td>
  <td>416095.480195</td>
  <td>0.832191</td>
  <td>0.064943</td>
  </tr>
  <tr>
  <td><b>theta:2</b></td>
  <td>0.022166</td>
  <td>0.021487</td>
  <td>0.005086</td>
  <td>0.008891</td>
  <td>0.063254</td>
  <td>0.014222</td>
  <td>0.033971</td>
  <td>0.013381</td>
  <td>0.032448</td>
  <td>303253.301151</td>
  <td>0.606507</td>
  <td>0.149362</td>
  </tr>
  <tr>
  <td><b>theta:3</b></td>
  <td>0.014855</td>
  <td>0.014492</td>
  <td>0.003035</td>
  <td>0.005922</td>
  <td>0.041884</td>
  <td>0.009997</td>
  <td>0.021833</td>
  <td>0.009453</td>
  <td>0.020935</td>
  <td>348492.754060</td>
  <td>0.696986</td>
  <td>0.101351</td>
  </tr>
  <tr>
  <td><b>theta:4</b></td>
  <td>0.010112</td>
  <td>0.009976</td>
  <td>0.001817</td>
  <td>0.003898</td>
  <td>0.021425</td>
  <td>0.006948</td>
  <td>0.014055</td>
  <td>0.006741</td>
  <td>0.013765</td>
  <td>49612.518639</td>
  <td>0.099225</td>
  <td>0.415366</td>
  </tr>
  <tr>
  <td><b>theta:5</b></td>
  <td>0.011982</td>
  <td>0.011669</td>
  <td>0.003027</td>
  <td>0.001285</td>
  <td>0.043703</td>
  <td>0.006990</td>
  <td>0.018780</td>
  <td>0.006514</td>
  <td>0.018060</td>
  <td>85754.605419</td>
  <td>0.171509</td>
  <td>0.495615</td>
  </tr>
  <tr>
  <td><b>theta:6</b></td>
  <td>0.008378</td>
  <td>0.008171</td>
  <td>0.001930</td>
  <td>0.002315</td>
  <td>0.024189</td>
  <td>0.005209</td>
  <td>0.012731</td>
  <td>0.004884</td>
  <td>0.012242</td>
  <td>72961.218000</td>
  <td>0.145922</td>
  <td>0.478880</td>
  </tr>
  <tr>
  <td><b>theta:7</b></td>
  <td>0.013889</td>
  <td>0.012469</td>
  <td>0.007234</td>
  <td>0.000286</td>
  <td>0.086353</td>
  <td>0.004072</td>
  <td>0.031682</td>
  <td>0.002644</td>
  <td>0.028255</td>
  <td>165590.441899</td>
  <td>0.331181</td>
  <td>0.296043</td>
  </tr>
  <tr>
  <td><b>tau:4</b></td>
  <td>0.014691</td>
  <td>0.014674</td>
  <td>0.000920</td>
  <td>0.010846</td>
  <td>0.020790</td>
  <td>0.012937</td>
  <td>0.016546</td>
  <td>0.012892</td>
  <td>0.016495</td>
  <td>13200.545538</td>
  <td>0.026401</td>
  <td>0.879924</td>
  </tr>
  <tr>
  <td><b>tau:5</b></td>
  <td>0.010225</td>
  <td>0.010226</td>
  <td>0.000545</td>
  <td>0.007661</td>
  <td>0.012782</td>
  <td>0.009157</td>
  <td>0.011293</td>
  <td>0.009157</td>
  <td>0.011293</td>
  <td>65124.468272</td>
  <td>0.130249</td>
  <td>0.673265</td>
  </tr>
  <tr>
  <td><b>tau:6</b></td>
  <td>0.005504</td>
  <td>0.005506</td>
  <td>0.000396</td>
  <td>0.003584</td>
  <td>0.007424</td>
  <td>0.004725</td>
  <td>0.006279</td>
  <td>0.004721</td>
  <td>0.006273</td>
  <td>67347.804621</td>
  <td>0.134696</td>
  <td>0.708571</td>
  </tr>
  <tr>
  <td><b>tau:7</b></td>
  <td>0.005504</td>
  <td>0.005506</td>
  <td>0.000396</td>
  <td>0.003584</td>
  <td>0.007424</td>
  <td>0.004725</td>
  <td>0.006279</td>
  <td>0.004721</td>
  <td>0.006273</td>
  <td>67347.804621</td>
  <td>0.134696</td>
  <td>0.708571</td>
  </tr>
  <tr>
  <td><b>phi:8<-6</b></td>
  <td>0.562016</td>
  <td>0.561422</td>
  <td>0.073426</td>
  <td>0.235804</td>
  <td>0.909851</td>
  <td>0.420214</td>
  <td>0.707661</td>
  <td>0.418980</td>
  <td>0.706353</td>
  <td>50046.545917</td>
  <td>0.100093</td>
  <td>0.364061</td>
  </tr>
</table>

## Convergence

Try completing 4 runs and analyze convergence. A helpful tool is [Tracer](https://github.com/beast-dev/tracer), but BPP provides some helpful summary statistics too. Here, we provide a python script ([scatter-params.py](https://raw.githubusercontent.com/bpp/bpp-tutorial-geneflow/main/third-day/scripts/scatter-params.py)) to help plot posterior means and 95% CI for theta and tau parameters. If we are satisfied, we can use one MCMC analysis from BPP or combine them to report parameter estimates. The plotting script can be executed from the command line with

```bash
# download script
wget https://raw.githubusercontent.com/bpp/bpp-tutorial-geneflow/main/third-day/scripts/scatter-params.py

# add execute permission
chmod +x scatter-params.py

# run script on your two mcmc files
./scatter-params.py mcmc1.txt mcmc2.txt
```

**Note:** If you are using {ana,mini,''}conda or similar package managers and get an error when running the above command, then please run the script using:
```bash
python3 scatter-params.py mcmc1.txt mcmc2.txt
```

The script will produce scatter plots that visualise the posterior means and 95\% CI for parameters &tau; and &theta;

![](https://github.com/bpp/smbe-2025-workshop/blob/main/figs/pmeans-msci.png)


## Sample result files

Below are some results from our runs. 

<table>
<tr>
  <td rowspan=2><b>Model</b></td><td colspan="3" align="center"><b>Run 1</b></td><td colspan="3" align="center"><b>Run 2</b></td>
</tr>
<tr>
  <td align="center"><b>CTL</b></td><td align="center"><b>Output</b></td><td align="center"><b>Tarball</b></td><td align="center"><b>CTL</b></td><td align="center"><b>Output</b></td><td align="center"><b>Tarball</b></td>
</tr>
<tr>
  <td>MSC-I</td>
  <td><a href="https://raw.githubusercontent.com/bpp/smbe-2025-workshop/main/data/msci-r1.ctl">msci-r1.ctl</a></td>
  <td><a href="https://raw.githubusercontent.com/bpp/smbe-2025-workshop/main/output/msci-r1.txt">msci-r1.txt</a></td>
  <td><a href="https://raw.githubusercontent.com/bpp/smbe-2025-workshop/main/output/msci-r1.tar.gz">msci-r1.tar.gz</a></td>
  <td><a href="https://raw.githubusercontent.com/bpp/smbe-2025-workshop/main/data/msci-r2.ctl">msci-r2.ctl</a></td>
  <td><a href="https://raw.githubusercontent.com/bpp/smbe-2025-workshop/main/output/msci-r2.txt">msci-r2.txt</a></td>
  <td><a href="https://raw.githubusercontent.com/bpp/smbe-2025-workshop/main/output/msci-r2.tar.gz">msci-r2.tar.gz</a></td>
</tr>
<tr>
  <td>MSC-M</td>
  <td><a href="https://raw.githubusercontent.com/bpp/smbe-2025-workshop/main/data/mscm-r1.ctl">mscm-r1.ctl</a></td>
  <td><a href="https://raw.githubusercontent.com/bpp/smbe-2025-workshop/main/output/mscm-r1.txt">mscm-r1.txt</a></td>
  <td><a href="https://raw.githubusercontent.com/bpp/smbe-2025-workshop/main/output/mscm-r1.tar.gz">mscm-r1.tar.gz</a></td>
  <td><a href="https://raw.githubusercontent.com/bpp/smbe-2025-workshop/main/data/mscm-r2.ctl">mscm-r2.ctl</a></td>
  <td><a href="https://raw.githubusercontent.com/bpp/smbe-2025-workshop/main/output/mscm-r2.txt">mscm-r2.txt</a></td>
  <td><a href="https://raw.githubusercontent.com/bpp/smbe-2025-workshop/main/output/mscm-r2.tar.gz">mscm-r2.tar.gz</a></td>
</tr>
<tr>
  <td>ABC</td>
  <td><a href="https://raw.githubusercontent.com/bpp/smbe-2025-workshop/main/data/abc-r1.ctl">abc-r1.ctl</a></td>
  <td><a href="https://raw.githubusercontent.com/bpp/smbe-2025-workshop/main/output/abc-r1.txt">abc-r1.txt</a></td>
  <td><a href="https://raw.githubusercontent.com/bpp/smbe-2025-workshop/main/output/abc-r1.tar.gz">abc-r1.tar.gz</a></td>
  <td><a href="https://raw.githubusercontent.com/bpp/smbe-2025-workshop/main/data/abc-r2.ctl">abc-r2.ctl</a></td>
  <td><a href="https://raw.githubusercontent.com/bpp/smbe-2025-workshop/main/output/abc-r2.txt">abc-r2.txt</a></td>
  <td><a href="https://raw.githubusercontent.com/bpp/smbe-2025-workshop/main/output/abc-r2.tar.gz">abc-r2.tar.gz</a></td>
</tr>
<tr>
  <td>BCA</td>
  <td><a href="https://raw.githubusercontent.com/bpp/smbe-2025-workshop/main/data/bca-r1.ctl">bca-r1.ctl</a></td>
  <td><a href="https://raw.githubusercontent.com/bpp/smbe-2025-workshop/main/output/bca-r1.txt">bca-r1.txt</a></td>
  <td><a href="https://raw.githubusercontent.com/bpp/smbe-2025-workshop/main/output/bca-r1.tar.gz">bca-r1.tar.gz</a></td>
  <td><a href="https://raw.githubusercontent.com/bpp/smbe-2025-workshop/main/data/bca-r2.ctl">bca-r2.ctl</a></td>
  <td><a href="https://raw.githubusercontent.com/bpp/smbe-2025-workshop/main/output/bca-r2.txt">bca-r2.txt</a></td>
  <td><a href="https://raw.githubusercontent.com/bpp/smbe-2025-workshop/main/output/bca-r2.tar.gz">bca-r2.tar.gz</a></td>
</tr>
</table>


### Additional options

See the theta models regarding population size parameters. See page 28 of the [BPP manual](https://github.com/bpp/bpp/blob/master/bpp4DOC.pdf)

#### Next: [Optional: Hypothesis testing with BPP](Hypothesis-testing-with-BPP)



BF:
```bash
bpp --bfdriver mscm.ctl --points 32
for i in {1..32}; do sed -i "s/mscm/mscm-${i}/" mscm.ctl.$i; done
```