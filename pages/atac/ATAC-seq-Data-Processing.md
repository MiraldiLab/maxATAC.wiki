# Processing ATAC-seq data for maxATAC

There are many ATAC-seq data processing pipelines available. For example:

* `TOBIAS`
* `PEPATAC`
* `ATACQC`
* `HINT-ATAC`

The above methods use about the same approach for processing ATAC-seq, but do not include the sequencing depth normalization of slopped Tn5 signal, removal of blacklist regions (specific to ATAC-seq), or min-max normalization.

This walkthrough details the steps that are necessary for processing ATAC-seq data for use with maxATAC. The overall workflow is implemented in several ways:

1) The `maxATAC prepare` function to process BAM files
2) [snakeATAC](https://github.com/tacazares/snakeATAC), a snakemake pipeline for ATAC-seq
3) A [common workflow language](https://github.com/Barski-lab/workflows/blob/master/devel/miraldi/atacseq-pe-bowtie2.cwl) pipeline for ATAC-seq
4) A [primitive](https://github.com/MiraldiLab/maxATAC_data/blob/main/scripts/ATAC/ATAC_bowtie2_pipeline.sh) shell script

The sections below describe the logic behind each step in the processing of ATAC-seq data.

## Data Requirements

### Paired-end sequencing vs single-end sequencing for ATAC-seq

The ATAC-seq experiments used for training maxATAC models are generated using the Illumina paired-end library format. The Illumina PE technology allows the sequencing of both DNA strands enabling placement of reads more accurately. This approach uses the same amount of DNA, but sequence both ends of the DNA fragment. PE sequencing is currently the standard for ATAC-seq and is the data type that this write-up focuses on.

#### Paired-end sequencing increases the mapping rate for the same amount of input

ATAC-seq data analysis benefits from PE sequencing because open regions of chromatin can fall in repetitive regions or regions with structural variations. Using SE reads would increase the total sequencing depth required to achieve the same coverage as PE sequencing. One major contributor to this problem is that SE reads (35-100 bp) are harder to place with modern aligners, especially in regions containing repetitive and structural variants (Figure 1). PE sequencing helps in these cases by providing information about fragment size that can help alignment algorithms more accurately place the reads.

![PE](https://github.com/MiraldiLab/maxATAC/wiki/pages/atac/figures/Paired_end_sequencing.png)

<figcaption align = "center"><i>Fig.1 - Paired-end sequencing can resolve multi-mapped reads due to repeat elements in the genome. <b>(Top)</b> Single-end reads only sequence one end (red squares) of the DNA fragment (dashed yellow line). This ~35-100 bp sequence can map multiple locations if they fall within repeat elements. <b>(Bottom)</b> Paired-end sequencing sequences both ends of the DNA fragment(red and blue squares). The size of the fragment (solid yellow line) can help alignment algorithms resolve hard to place reads.</i></figcaption>

</p>

#### Paired-end sequencing can be used to identify nucleosome positions

Additionally, PE data provides us information about sequencing fragment size distributions that can be used to infer nucleosome positioning[@Buenrostro2013]. The method for performing this type of analysis is covered later in [assess fragment length distribution](#quality-control-of-read-alignment)

___

## From `.sra` to `.fastq`: Retrieving Public ATAC-seq Data

Millions of next generation experiments have been performed across the world and deposited in public databases for free use by other scientists. Often, you will find yourself wanting to retrieve experimental data that might have been performed by another group to compare or supplement your own work. The quick access to sequencing data for use across the world is a hallmark of the National Center for Biotechnology Information ([NCBI](https://www.ncbi.nlm.nih.gov/)) databases such the short read archive ([SRA](https://www.ncbi.nlm.nih.gov/sra)) and gene expression omnibus ([GEO](https://www.ncbi.nlm.nih.gov/geo/)) [@Wheeler2008].

GEO is a database that catalogues experimental data such as sequencing data, data analysis, and expression data related to the study of gene expression grouped by project[@Wheeler2008]. The GEO database helps organize sequencing data into coherent experiments and projects that are labeled by an accession that starts with the prefix `GSM` or `GSE`. Most GEO entries will link to an entry in the SRA database of raw sequencing data that was used in the experiments.

Sometimes the experimental sequencing data is not included in GEO. In addition to these databases, there have been other large-scale efforts to generate and curate genomics data. We will use data from the Encyclopedia of DNA Elements ([ENCODE](https://www.encodeproject.org/)) [@Abascal2020] to supplement data available from GEO. The ENCODE data are QC'd, annotated, and reproducibility processed compared to data randomly generated and dumped in GEO. There is also overlap between the two databases, but sometimes there is a lag in deposits and annotations.

**In this section, we will:**

1) Identify a maxATAC model that we are interested in that has at least 3 cell types for training.
2) We will then use GEO and ENCODE to find the publicly available OMNI ATAC-seq data for download.
3) Finally, we will download the sequencing data in `.sra` format from the SRA database and convert the reads to a `.fastq` file. A `.sra` file is an archival format of next generation sequencing data used by NCBI to store the output of sequencing machines.

### Curating ATAC-seq data from maxATAC metadata

We have curated the cell types with ATAC-seq and ChIP-seq (as of July 2021) from multiple databases and this data is available in [supplementary table 1](https://www.biorxiv.org/content/10.1101/2022.01.28.478235v2.supplementary-material#:~:text=%5Bsupplements/478235_file02.xlsx%5D) of the maxATAC publication. Additionally, the file [`maxATAC_v1_meta.tsv`](data/maxATAC_v1_meta.tsv) is an updated table is available with SRR IDs instead of ENCODE IDs.

For this example we will use MCF-7 from ENCODE as an example. The experimental meta information is available in the table below.

| ENCODE_ACCESSION | CELL_TYPE | ENCODE_BIO_REP | TECH_REP    | BIO_REP     | SOURCE |
|------------------|-----------|----------------|-------------|-------------|--------|
| ENCSR422SUG      | MCF-7     | 1              | SRR14103347 | SRX10475183 | ENCODE |
| ENCSR422SUG      | MCF-7     | 2              | SRR14103348 | SRX10475184 | ENCODE |

The next few steps are geared towards using curated data from the maxATAC publication to find and download raw `.fastq` files. You can still use the following approaches for your own experimental data as well, you will just need to find the accession in your publication of interest.

If you want to skip downloading, alignment, and filtering, you can download the processed data from the [maxATAC Zenodo page](https://zenodo.org/record/6761768#.Yt666OzML0o). The signal tracks are available for biological replicates.

### Download `.fastq` files from ENCODE

This section focuses on downloading the samples that were derived from ENCODE.

The `BIO_REP` column in the maxATAC metadata corresponds to the individual experimental biological replicate. ENCODE samples in our meta data are labeled by the experiment accession. For example, the entry `ENCSR422SUG_1` corresponds to the experiment [`ENCSR422SUG`](https://www.encodeproject.org/experiments/ENCSR422SUG/).

![ENCODE Experiment Summary for ENCSR422SUG](https://github.com/MiraldiLab/maxATAC/wiki/pages/atac/figures/ENCODE_experiment_summary.png)
<figcaption align = "center"><i>Fig.2 - Example Experiment Summary for sample ENCSR422SUG. <b>(Blue)</b> The experiment for ENCSR422SUG. <b>(Red)</b>There are two isogenic replicates that have accession IDs that are found in the TECH_REP column of the maxATAC data table.</i></figcaption>

</p>

***NOTE***: The accession IDs found in the maxATAC metatable have the suffix `_1` or `_2` next to the ENCODE experimental ID to denote that we consider those entries to be biological replicates. The ENCODE definition of biological replicate is described below:

[ENCODE Data Standards](https://www.encodeproject.org/data-standards/terms/)

> Biological replication – Replication on two distinct biosamples on which the same experimental protocol was performed. For example, on different growths, two different knockdowns, etc.
> 
> Isogenic replication – Biological replication. Two replicates from biosamples derived from the same human donor or model organism strain. These biosamples have been treated separately (i.e. two growths, two separate knockdowns, or two different excisions).

> Technical replication – Two replicates from the same biosample, treated identically for each replicate (e.g. same growth, same knockdown).

The maxATAC metadata breaks the single ENCODE bioreplicate into two bioreplicates based on the available isogenic replicates (Figure 2; red box). For example, with experiment `ENCSR422SUG`, the isogenic replicate `ENCBS105SMU` corresponds to `ENCSR422SUG_1`.

You can download the ENCODE data by adding it to your ENCODE cart. The cart for all maxATAC data used from ENCODE is [here](https://www.encodeproject.org/carts/b183bf07-e6fe-4636-b8b6-8d0aa45e777e/). The cart allows you to build a meta file that can be used to systematically download the fastq files. The meta file for all ATAC-seq data used by maxATAC is [here](./data/ENCODE_ATAC_fastq.txt).

The easiest way to download these files is to use `curl`.

Example to download all ATAC-seq data:

```bash
xargs -L 1 -P 8 curl -O -J -L < ENCODE_ATAC_fastq.txt
```

#### 07/26/2022 Update

The original ENCODE data curated by maxATAC was referencing ENCODE IDs. The updated maxATAC meta data for the ATAC-seq data references the individual `SRR` and `SRX` IDs. Therefore, this previous method is unnecessary.

### Download `.sra` files and convert them to `.fastq` files with SRA `prefetch` and `fasterq-dump` using SRR ID

NCBI has developed a toolkit, [SRAtoolkit](https://github.com/ncbi/sra-tools), for interacting with genomics data in their databases. This toolkit has commands like `prefetch` and `fastq-dump` that can be used to retrieve publicly available sequencing data. We use SRA `prefetch` to pre-download the SRA file to our system. Then we use `fasterq-dump` to convert the SRA file to `.fastq` format. The `prefetch` to `fastq-dump` workflow allows for pre-downloading SRA files and converting those files locally as needed.

#### Prefetch the SRA files

The input to the prefetch function is the `SRR` or `SRX` ID.

```zsh
▶ prefetch SRR14103347

2022-07-26T16:36:20 prefetch.2.10.1: 1) Downloading 'SRR14103347'...
2022-07-26T16:36:20 prefetch.2.10.1:  Downloading via https...
2022-07-26T16:44:13 prefetch.2.10.1:  https download succeed
2022-07-26T16:44:13 prefetch.2.10.1: 1) 'SRR14103347' was downloaded successfully
2022-07-26T16:44:13 prefetch.2.10.1: 'SRR14103347' has 0 unresolved dependencies
```

#### Convert the SRA files to `.fastq` files

You do not need to prefetch the `.sra` file before using `fasterq-dump`, but prefetching helps pre-download files for faster dumping. You can change the `-e` flag to fit the number of cores available.

```zsh
▶ fasterq-dump -e 2 SRR14103347
spots read      : 45,575,539
reads read      : 91,151,078
reads written   : 91,151,078
```

#### Gzip files to save space

The `fasterq-dump` function does not gzip files as they are converted to `.fastq`. This results in pretty large plain-text `.fastq` files. For example, the `.fastq` files for `SRR14103347` total 24GB.

```zsh
▶ du -h SRR14103347_*.fastq
 12G	SRR14103347_1.fastq
 12G	SRR14103347_2.fastq
 ```

If you gzip the files you can decrease the `.fastq` file size by more than half.

```bash
▶ pigz *.fastq
▶ du -h SRR14103347_*.fastq.gz
2.4G	SRR14103347_1.fastq.gz
2.6G	SRR14103347_2.fastq.gz
```

Most software can work with the gzipped files directly. This saves space and time. You should work with the gzipped files whenever possible and only unzip them as needed. Some `.fastq` files can be >30GB when unzipped.

If you are downloading a lot of SRA files and have limited space, make sure to use [`vdb-config -i`](https://github.com/ncbi/sra-tools/blob/master/README-vdb-config) to set the download path to a disk with enough space.

### Combining technical replicates

Technical replicates are concatenated into a single file per read. For all maxATAC samples, the biological replicate is the `SRX` ID and the technical replicates correspond to the `SRR` IDs.

The following code assumes that the technical replicates are in the same directory grouped by sample.

```bash
# cat read 1 technical replicates
cat *_1.fastq.gz > ${srx}_1.fastq.gz

# cat read 2 technical replicates
cat *_2.fastq.gz > ${srx}_2.fastq.gz
```

___

## Read QC, Trimming, and Alignment: Fastq to BAM

After technical replicates are combined into a single biological replicate `.fastq` file, the reads can be QC'd and aligned to the genome. Quality control of reads is extremely important to generating high quality ATAC-seq signal tracks.

Reads produced from sequencing experiments use adapters to help index, prime, and keep track of reads in an experiment. [These sequencing primers need to be removed before downstream data analysis](https://support.illumina.com/bulletins/2016/04/adapter-trimming-why-are-adapter-sequences-trimmed-from-only-the--ends-of-reads.html).

The adapters contain the sequencing primer binding sites, the index sequences, and the sites that allow library fragments to attach to the flow cell lawn. Libraries prepared with Illumina library prep kits require adapter trimming only on the 3’ ends of reads, because adapter sequences are not found on the 5’ ends. Most of our experiments use paired-end Illumina sequencing technology, so we must process the `.fastq` file that is downloaded with that adapter trimming algorithm.

The steps for generating a `.bam` file from paired-end `.fastq` files:

1) The read quality is assessed with [`FastQC`](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/).
2) Adapter contamination and low quality bases are trimmed from reads.
3) Assess read quality post trimming.

### Assess read quality with `FastQC`

### Trimming adapters from reads using Trim-Galore!

We use [`Trim-Galore!`](https://github.com/FelixKrueger/TrimGalore) to trim adapters and low quality bases from the ends of reads. `Trim-Galore!` uses the popular [`Cutadapt`](https://cutadapt.readthedocs.io/en/stable/) algorithm with `FastQC` to apply adapter trimming.

We use the following command to trim adapters from reads:

```bash
trim_galore -q 30 -paired -j 4 ${Fastq1} ${Fastq2}
```

The `-q` flag keeps only reads with a [PHRED](https://en.wikipedia.org/wiki/Phred_quality_score) score 30 or greater. Most reads used for ATAC-seq are greater than 75 bp long so triming low quality bases from the ends will not effect the mappability as much as say a 35 bp read. If you are using ChIP-seq data the PHRED score should be lower, at around 20.

The `-paired` flag is used to specify that the data is from paired-end sequencing experiments.

The `-j 4` flag is used to specify that the jobs uses 4 threads, but at least 16 cores are needed. See [documentation](https://github.com/FelixKrueger/TrimGalore).

### Aligning reads with Bowtie2

___

## Quality Control of Read Alignment


```bash
|Flag|Description                              |
|--- |---                                      |
|1   |read is mapped                           |
|2   |read is mapped as part of a pair         |
|4   |read is unmapped                         |
|8   |mate is unmapped                         |
|16  |read reverse strand                      |
|32  |mate reverse strand                      |
|64  |first in pair                            |
|128 |second in pair                           |
|256 |not primary alignment                    |
|512 |read fails platform/vendor quality checks|
|1024|read is PCR or optical duplicate         |
```

### Multi-mapped reads

We currently do not have a method for dealing with multi-mapped reads.

### Deduplication

We want to remove reads that are the product of PCR duplicates. These are reads that have the exact same mapping position and barcode. This helps reduce the library specific bias caused by PCR amplification of random sequences. To do this we use `samtools` to sort and then fixmate to fix named pairs. We then use `samtools markdup` to remove the duplicated read names. 

```bash
echo "Filter Files with Samtools: In Progress"

# Align and filter file by quality then sort by NAME
samtools sort -@ {cores} -n -o {name_sort} {file}

# Fixmate and sort by POSITION then index
samtools fixmate -@ {cores} -m {name_sort} - | \
samtools sort -@ {cores} -o {fix_mate} -

samtools index -@ {cores} {fix_mate}

rm {name_sort}

# Mark duplicates, remove, sort, index
samtools markdup -@ {cores} -r -s {fix_mate} - | \
samtools sort -@ {cores} -o {deduped} -
```

### Removing Specific Chromosomes and Singletons

The mitochondrial genome is abundant in every cell and in Standard ATAC-seq experiments there is a lot of mitochondrial contamination. We remove all reads associated with the mitochondrial genome.

### Properly paired and oriented reads without singletons removal with STAR specific samflags

During the filtering process we want to double check that no singleton reads are stored in the BAM file. This is because bedtools will output all reads in a BAM file. The pre-filtering ensures you only have the paired reads left and convert those to a BED file. We use samtools to do this filtering for us. We specify the -f 3 flag to filter for [properly paired and oriented reads](https://broadinstitute.github.io/picard/explain-flags.html).

This is an example code:

```bash
samtools view -@ ${cores} -f 3 -b -q 255 ${deduped} chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr1 chr20 chr21 chr22 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chrX chrY | \
samtools sort -@ ${cores} -o ${final_bam} -
```

## Calling regions of open chromatin: BAM to BED

### Tn5 Bias Correction and Inferring Tn5 binding sites

The Tn5 transposase has a bias in how far it inserts the sequencing adapter compared to where it cut the DNA strand. This bias has been shown to result in a 4 bp difference on the (+) strand and a 5 bp difference on the (-) strand at the 5' position. I take the BAM file and convert each read to an interval in a BED file. I then use awk to shift the reads the appropriate distance based on the strand. Another step is to take the Tn5 bias corrected reads and then find the insertion site and then center the signal over the insertion site. The signal should be centered over the 5' end of the read. In [BED intervals](https://angus.readthedocs.io/en/2013/_static/interval-datatypes.pdf) the 5' of the (+) strand is found as the chromosome start position (column 2) and the (-) strand is found as the chromosome end position (column 3). We also center the signal in between 20 bp regions that represent the width of the Tn5 transposase based on x-ray crystallography. This will provide us with regions of the genome that are occupied by Tn5 which are regions that are representative of open chromatin.

I used the following example code to generate the Tn5 binding sites:

```bash
bedtools bamtobed -i {Input_BAM} > ATAC_reads.bed
```

This is an example of raw reads converted to BED:

```bash
chr1|9988|10063|SRR5427886.6419238/1|255|+
chr1|9989|10064|SRR5427886.21797648/1|255|+
chr1|9989|10047|SRR5427886.23684048/2|255|+
chr1|9992|10068|SRR5427886.18590314/1|255|+
chr1|10039|10112|SRR5427886.8368275/1|255|+
chr1|10039|10115|SRR5427886.14859423/1|255|+
chr1|10039|10113|SRR5427886.30170568/1|255|+
chr1|10039|10113|SRR5427886.30170568/2|255|-
chr1|10044|10118|SRR5427886.3858810/1|255|+
chr1|10051|10124|SRR5427886.16783385/2|255|+
```

We then shift the reads by +4 or -5 to get the bias corrected read location:


```bash
awk 'BEGIN {OFS = "\t"} ; {if ($6 == "+") print $1, $2 + 4, $3 + 4, $4, $5, $6; else print $1, $2 - 5, $3 - 5, $4, $5, $6}' ATAC_reads.bed > ATAC_reads_BiasCorrected.bed
```

This is an example of reads shifted by +4 or -5:

```bash
chr1|100000023|100000063|SRR5427887.27593609/2|255|+
chr1|100000066|100000106|SRR5427886.8310791/1|255|-
chr1|100000068|100000108|SRR5427887.838685/2|255|-
chr1|100000077|100000117|SRR5427886.37495580/1|255|-
chr1|100000077|100000117|SRR5427886.37503415/1|255|-
chr1|100000077|100000117|SRR5427886.37503417/1|255|-
chr1|1000001|1000041|SRR5427887.27980767/2|255|+
chr1|10000013|10000053|SRR5427887.23286270/2|255|+
chr1|100000148|100000188|SRR5427887.18134527/2|255|-
chr1|100000157|100000197|SRR5427887.18134527/1|255|+
```

The final step is to center the signal over the 5' end of the read that represents the Tn5 transposase binding event. You can use different window sizes depending on your needs. The Tn5 transposase is ~40 bp wide so I used a 40 bp width in the example below. The original Miraldi lab protocol was to use a 50bp window over the insertion size. Other groups have also used larger window sizes or only a single base pair. The window around the Tn5 cut size helps to smooth the signal out. It also provides biological insight into what is bound as the site.


```bash
awk 'BEGIN {OFS = "\t"} ; {if ($6 == "+") print $1, $2 - 20, $2 + 20, $4, $5, $6; else print $1, $3 - 20, $3 + 20, $4, $5, $6}' ATAC_reads_BiasCorrected.bed > Tn5BindingSites.bed
```


This is an example of inferring Tn5 binding sizes from bias corrected reads:

<pre>
chr1	9986	10026	J00118:569:HGKLCBBXY:6:1125:30847:1244/1	255	+
chr1	9986	10026	J00118:569:HGKLCBBXY:6:2114:14813:44042/1	255	+
chr1	9987	10027	J00118:569:HGKLCBBXY:6:1104:14570:44711/1	255	+
chr1	9987	10027	J00118:569:HGKLCBBXY:6:1103:14702:36816/1	255	+
chr1	9987	10027	J00118:569:HGKLCBBXY:6:1109:26971:13060/2	255	+
chr1	9987	10027	J00118:569:HGKLCBBXY:6:1109:27539:27971/2	255	+
chr1	9987	10027	J00118:569:HGKLCBBXY:6:1111:27082:45361/2	255	+
chr1	9987	10027	J00118:569:HGKLCBBXY:6:1116:19126:8154/1	255	+
chr1	9987	10027	J00118:569:HGKLCBBXY:6:1115:16457:35251/2	255	+
chr1	9987	10027	J00118:569:HGKLCBBXY:6:1116:15493:33545/1	255	+
</pre>

The problem with the above approach is that the chromosome sizes are ignored and you have a chance of getting entries that are beyond the chromosome position. So you can use slop in place of awk to get Tn5 sites centered around the 5' end.

```bash
bedtools bamtobed -i {Input_BAM} | \
awk 'BEGIN {OFS = "\t"} ; {if ($6 == "+") print $1, $2 + 4, $2 + 4, $4, $5, $6; else print $1, $3 - 5, $3 - 5, $4, $5, $6}' | \
bedtools slop -i - -g hg38.chrom.sizes -b 20 | \
sort -k 1,1 > ${Tn5_binding_sites_bed_filename}
```

This is an example of using the one line code with the above data. The results are the same as going through each step.

<pre>
chr1	9986	10026	J00118:569:HGKLCBBXY:6:1125:30847:1244/1	255	+
chr1	9986	10026	J00118:569:HGKLCBBXY:6:2114:14813:44042/1	255	+
chr1	9987	10027	J00118:569:HGKLCBBXY:6:1104:14570:44711/1	255	+
chr1	9987	10027	J00118:569:HGKLCBBXY:6:1103:14702:36816/1	255	+
chr1	9987	10027	J00118:569:HGKLCBBXY:6:1109:26971:13060/2	255	+
chr1	9987	10027	J00118:569:HGKLCBBXY:6:1109:27539:27971/2	255	+
chr1	9987	10027	J00118:569:HGKLCBBXY:6:1111:27082:45361/2	255	+
chr1	9987	10027	J00118:569:HGKLCBBXY:6:1116:19126:8154/1	255	+
chr1	9987	10027	J00118:569:HGKLCBBXY:6:1115:16457:35251/2	255	+
chr1	9987	10027	J00118:569:HGKLCBBXY:6:1116:15493:33545/1	255	+
</pre>

### Generating bigwig files based on read normalized Tn5 tag counts

I used bedtools genomecov with the -bg flag. I performed the Tn5 BED to BEDgraph conversion for each replicate. The results should be a 4 column file that count in the 4th column representing the Tn5 count in that interval. I used the original BAM to get the mapped read count from the header.

This is an example workflow for read normalizing your inferred Tn5 bed files. This code will take the inferred Tn5 sites and build the genome wide coverage track using information in the bam header:

```bash
#!/bin/bash

########### RPM_normalize_Tn5_counts.sh ###########
# This script will take a BAM file and a BED file of insertion sites to create a bigwig file. 

# This script requires that bedtools be installed and bedGraphToBigWig from UCSC

# INPUT1: BAM
# INPUT2: chromosome sizes file (hg38.chromsizes.txt)
# INPUT3: Millions factor (1000000 or 20000000)
# INPUT4: Name
# INPUT5: BED of Tn5 Sites

# OUTPUT: Sequencing depth normalized bigwig file scaled by # of reads of interest

# Set up Names
bedgraph=${4}.bg
bigwig=${4}.bw

mapped_reads=$(samtools view -c -F 260 ${1})
reads_factor=$(bc -l <<< "1/${mapped_reads}")
rpm_factor=$(bc -l <<< "${reads_factor} * ${3}")
echo "Scale factor: " ${rpm_factor}

# Use bedtools to obtain genome coverage
echo "Using Bedtools to convert BAM to bedgraph"
bedtools genomecov -i ${5} -g ${2} -bg -scale ${rpm_factor} | LC_COLLATE=C sort -k1,1 -k2,2n > ${bedgraph}

# Use bedGraphToBigWig to convert bedgraph to bigwig
echo "Using bedGraphToBigWig to convert bedgraph to bigwig"
bedGraphToBigWig ${bedgraph} ${2} ${bigwig}

rm ${bedgraph}
```