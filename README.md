VirMatcher
==========

A tool to predict virus-host relationships, leveraging a variety of bioinformatic methods, including; host 
CRISPR-spacers, integrated prophage, host tRNA genes, and k-mer signatures calculated by WIsH. The methodology is 
detailed in the citation section.

This is a "pythonized" version of aforementioned method, converting most of the bash, perl, R and python into a *nearly* 
single script. Two supporting scripts are included, one integrates the various results from each bioinformatic method (
and R script), while the other is a "workaround" for large scale WIsH runs (python).

**This is _prototype_ code. While every effort has been made to identically preserve the original pipeline, errors may 
 have been made. We are not responsible for any result of its use. While the underlying methodology has been
successfully used, it has not been rigorously compared against other virus-host tools.**

This will be updated *mainly* to streamline the python and implement bug fixes.

## Methodology

Forthcoming...

## Installation

VirMatcher has several notable dependencies:

 * NCBI BLAST
 * tRNA-Scan SE
 * MINCED
 * WIsH

In addition to several python packages:

 * Biopython
 * Pandas
 * Psutil

And R...

 * Here
 * Seqinr
 * dplyr
 * Data.table
 * Stringr

The easiest way to install all of VirMatcher's dependencies is through [Miniconda](https://docs.conda.io/en/latest/miniconda.html)

```bash
conda install -c bioconda -c conda-forge minced blast trnascan-se r-here r-seqinr r-dplyr r-data.table r-stringr pandas biopython psutil
git clone https://github.com/soedinglab/WIsH.git && cd WIsH && cmake . && make && chmod +x WIsH && cp WIsH $PATH
git clone https://bitbucket.org/MAVERICLab/virmatcher && cd virmatcher && pip install . --no-deps
```

(As long as WIsH is in your system's $PATH, VirMatcher will find it.)

## Inputs

VirMatcher has a number of required inputs.

**--virus-fp**: The putative/suspected/known viruses in a single FASTA-formatted file.

**--archaea-host-dir**: A folder with potential archaeal host genomes. One genome per file.

**--archaea-taxonomy**: A tab-delimited archaeal genome taxonomy file. Should be in the format of "host name \<TAB\> taxon". 
The taxon can be any level.

**--bacteria-host-dir**: Same as Archaea, but with Bacteria.

**--bacteria-taxonomy**: Same as Archaea, but with Bacteria.

**--decoy-virus-dir**: Folder with "decoy" viruses.

**--decoy-virus-taxonomy**: Taxonomy of decoy viruses.

**--output-dir**: Output directory. If it doesn't exist, will be created.

**--threads**: Optionally, specify the number of CPU cores to use during processing. VirMatcher will attempt to use the 
maximum, but on some systems it may report the incorrect cores. If that occurs, specify them directly.

## Outputs

A single tab-delimited file, "VirMatcher_Summary_Predictions.tsv" will be produced.

## Citation

The theory behind VirMatcher was previously published in:

1. Gregory, A. C. et al. The Gut Virome Database Reveals Age-Dependent Patterns of Virome Diversity in the Human Gut. Cell Host Microbe 28, 724-740.e8 (2020). [DOI: 10.1016/j.chom.2020.08.003](https://doi.org/10.1016/j.chom.2020.08.003)

If you'd like to cite this repository for the python "version," feel free to do so.

### Supporting Citations

These tools help make VirMatcher possible:

1. Minced: Mining CRISPRs in Environmental Datasets [https://github.com/ctSkennerton/minced/tree/master]

2. Lowe, T. M. & Eddy, S. R. tRNAscan-SE: A Program for Improved Detection of Transfer RNA Genes in Genomic Sequence. Nucleic Acids Res. 25, 0955–0964 (1997).

3. Galiez, C., Siebert, M., Enault, F., Vincent, J. & Söding, J. WIsH: Who is the host? Predicting prokaryotic hosts from metagenomic phage contigs. Bioinformatics 1–2 (2017). doi:10.1093/bioinformatics/btx383

4. Altschul, S. F., Gish, W., Miller, W., Myers, E. W. & Lipman, D. J. Basic local alignment search tool. J. Mol. Biol. 215, 403–410 (1990).

## Future Work

There's a list of updates forthcoming, and will be worked on at a glacial pace.

 * Continue filling out methodology with additional information
 
 * Expand description of inputs
 
 * Highlight tool dependencies used
 
 * Clean-up of dependencies and revise setup.py
 
 * Moderate revision of VirMatcher itself, as some portions of the python code mirrors the converted bash, which is 
 actually terribly inefficient and an affront to python
 
 * Continue removing linux commands in comments of VirMatcher
 
 * Detail promiscuous tRNAs used
