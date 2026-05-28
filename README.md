# scSMASH - Profiling of Copy Number Variations at the Single-Cell Level


This software repository on https://github.com/spang-lab/scSMASH
relates to the following scientific article:

Robust profiling of copy number variations enables tumor cell
identification at the single-cell level
Sarah M. Hücker* 1, Sibylle Wilfling* 2,3, Jens Kunze 1, Enrico

O. Mayer 2, Barbara Alberter 1, Sebastian Scheitler 1, Christoph
A. Klein 1,4, Claudio Lottaz 2, Stefan Kirsch 1

## Installation

The software needs the following dependences from Linux, Python and R:

### Python modules

pysam - https://niyunyun-pysam-fork.readthedocs.io/en/latest/api.html
biopython - https://biopython.org
matplotlib - https://matplotlib.org
pandas - https://pandas.pydata.org

### R packages

dnacopy - https://bioconductor.org/packages/release/bioc/html/DNAcopy.html
openpyxl - https://pypi.org/project/openpyxl

### Linux tools

STAR - https://github.com/alexdobin/STAR
java-jdk - https://openjdk.org/
seqtk - https://github.com/lh3/seqtk
bbmap - https://sourceforge.net/projects/bbmap

### Installation using conda

For installation of needed Python-moduls and R-packages, you can use
an installation script in conda. Have a look at the following link for
more information on conda:

https://docs.anaconda.com/free/anaconda/install/linux/

The conda version used here is
Anaconda3-2021.11-Linux-x86_64.sh. After using this script to install
conda, add bioconda as additional solver as follows:

```bash
$ conda config --add channels defaults
$ conda config --add channels bioconda
$ conda config --add channels conda-forge
$ conda config --set channel_priority strict
```

A new conda environment can be installed as follows:

```bash
$ conda create --name smash
```

The environment can now be activated with:

```bash
$ conda activate smash
```

Then, change to src/0_Setups/ and update all paths in init.py Befor starting setup.py using python 3.8.5.

```bash
$ cd src/0_Setups/
$ vim init.py
$ python3 setup.py
```


## Data

Our software is based on the data used on the previous SMASH version
from the following scientific article:

Wang, Z. et al. SMASH, a fragmentation and sequencing method for
genomic copy number analysis. Genome research 26, 844–851;
10.1101/gr.201491.115 (2016).  Jobanputra

The data used for analysis is expected in the data-directory in the
git repository. However, the large data parts are not to be stored in
the git-repository and hence included in the .gitignore file.

### Genome data and generation of the STAR index

The following genomic data is used:

Human genome GRCh37.75 - stored and unzipped in data/STAR/.
ftp://ftp.ensembl.org/pub/release-75/fasta/homo_sapiens/dna/Homo_sapiens.GRCh37.75.dna.primary_assembly.fa.gz

GTF file for annotation - stored and unzipped in data/STAR/.
ftp://ftp.ensembl.org/pub/release-75/gtf/homo_sapiens/Homo_sapiens.GRCh37.75.gtf.gz

The STAR genome index is built as follows (overhang set to 300 bp):

```bash
$ STAR --runThreadN 4 --runMode genomeGenerate --sjdbOverhang 300 --genomeDir data/STAR/
       --genomeFastaFiles data/STAR/Homo_sapiens.GRCh37.75.dna.primary_assembly.fa
       --sjdbGTFfile data/STAR/Homo_sapiens.GRCh37.75.gtf
```

SMASH relies on a file holding the absolute chromosome start
positions. The script added_generate_chromosom_positions.py generates
this based on the STAR index. Likewise, our software uses annotations
by bins and generates the related data with the script
annotate_genes_to_bins.py. These scripts are called as follows and
generate the respective files in the data sub-directory:

```bash
$ cd src/0_Setup
$ python3 added_generate_chromosom_positions.py
$ python3 annotate_genes_to_bins.py
```

## Test the scSMASH script

For testing the scSMASH script, call the script example_smash_runs.py:

```bash
$ cd src
$ python3 example_smash_runs.py
```

This reads data from the directory data/P23c_SMASH_run4/ and writes
results into results/SMASHsc_on_BRCA_and_lymphoblasts/.
