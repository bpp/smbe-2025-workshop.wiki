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

## Constructing the newick format for an MSC-I model

To create the newick format for the MSC-I model you can use the BPP `--msci-create` utility. Create a file called `baobab-msci-defs.txt` and use the following specifications to define the MSC-I model:


If you are running BPP on **your own PC** please follow the [Installation](Installation) instructions to obtain a BPP binary for your operating system and computer architecture.

