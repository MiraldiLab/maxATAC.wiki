# ATAC-seq Data Processing

## Paired-End Sequencing vs Single-End Sequencing for ATAC-seq

When I am working with ATAC-seq data, I only consider paired-end (PE) experiments. The Illumina PE technology allows the sequencing of both DNA strands enabling placement of reads more accurately. This approach uses the same amount of DNA, but sequence both ends of the DNA fragment. PE sequencing is currently the standard for ATAC-seq and is the data type that this write-up focuses on.

### Paired-end sequencing increases the mapping rate for the same amount of input

ATAC-seq data analysis benefits from PE sequencing because open regions of chromatin can fall in repetitive regions or regions with structural variations. Using SE reads would increase the total sequencing depth required to achieve the same coverage as PE sequencing. One major contributor to this problem is that SE reads (35-100 bp) are harder to place with modern aligners, especially in regions containing repetitive and structural variants (Figure 1). PE sequencing helps in these cases by providing information about fragment size that can help alignment algorithms more accurately place the reads.

![PE](./figures/Paired_end_sequencing.png)

<figcaption align = "center"><i>Fig.1 - Paired-end sequencing can resolve multi-mapped reads due to repeat elements in the genome. <b>(Top)</b> Single-end reads only sequence one end (red squares) of the DNA fragment (dashed yellow line). This ~35-100 bp sequence can map multiple locations if they fall within repeat elements. <b>(Bottom)</b> Paired-end sequencing sequences both ends of the DNA fragment(red and blue squares). The size of the fragment (solid yellow line) can help alignment algorithms resolve hard to place reads.</i></figcaption>

</p>

### Paired-end sequencing can be used to identify nucleosome positions

Additionally, PE data provides us information about sequencing fragment size distributions that can be used to infer nucleosome positioning[@Buenrostro2013]. The method for performing this type of analysis is covered later in [assess fragment length distribution](#quality-control-of-read-alignment)

___

## From `.sra` to `.fastq`: Retrieving Public ATAC-seq Data

Millions of next generation experiments have been performed across the world and deposited in public databases for free use by other scientists. Often, you will find yourself wanting to retrieve experimental data that might have been performed by another group to compare or supplement your own work. The quick access to sequencing data for use across the world is a hallmark of the National Center for Biotechnology Information ([NCBI](https://www.ncbi.nlm.nih.gov/)) databases such the short read archive ([SRA](https://www.ncbi.nlm.nih.gov/sra)) and gene expression omnibus ([GEO](https://www.ncbi.nlm.nih.gov/geo/)) [@Wheeler2008].

In this section, we will identify a maxATAC model that we are interested in that has at least 3 cell types for training. We will then use GEO to find the publicly available OMNI ATAC-seq data for download. Finally, we will download the sequencing data in `.sra` format from the SRA database and convert the reads to a `.fastq` file. A `.sra` file is an archival format of next generation sequencing data used by NCBI to store the output of sequencing machines.

### Curating ATAC-seq data to train a maxATAC model

We have curated the cell types with ATAC-seq and ChIP-seq (as of July 2021) and this data is available in [supplementary table 1](https://www.biorxiv.org/content/10.1101/2022.01.28.478235v2.supplementary-material#:~:text=%5Bsupplements/478235_file02.xlsx%5D) of the maxATAC publication. For this publication we will use the GATA3 TF model.

For the GATA3 model, we have 4 total cell types available. We will be able to train on 3 of the cell types and evaluate the model performance in an independently held out cell type. The data for the GATA3 model comes from multiple sources (like most maxATAC models). The data is derived from both the GEO database and from the ENCODE database.

The following table has the meta data for experiments used to build the GATA3 model:

| EXP_ID        | CELL_TYPE | REPLICATE_ID                       | SOURCE |
|---------------|-----------|------------------------------------|--------|
| SRX5608483    | Jurkat    | SRR8820028, SRR8820029, SRR8820030 | SRA    |
| SRX9633376    | Jurkat    | SRR13199795, SRR13199794           | SRA    |
| SRX9633375    | Jurkat    | SRR13199792, SRR13199793           | SRA    |
| ENCSR422SUG_1 | MCF-7     | ENCBS105SMU                        | ENCODE |
| ENCSR422SUG_2 | MCF-7     | ENCBS352FBE                        | ENCODE |
| SRX9633382    | MCF-7     | SRR13199806, SRR13199807           | SRA    |
| SRX9633381    | MCF-7     | SRR13199804, SRR13199805           | SRA    |
| ENCSR032RGS_1 | A549      | ENCBS024PJA                        | ENCODE |
| ENCSR032RGS_2 | A549      | ENCBS049MEE                        | ENCODE |
| ENCSR032RGS_3 | A549      | ENCBS003HWJ                        | ENCODE |
| ENCSR587TRP_1 | SK-N-SH   | ENCBS612PAQ                        | ENCODE |
| ENCSR587TRP_2 | SK-N-SH   | ENCBS037ALL                        | ENCODE |
| ENCSR587TRP_3 | SK-N-SH   | ENCBS460YKE                        | ENCODE |
|               |           |                                    |        |

### Retreiving experimental data using SRA

GEO is a database that catalogues experimental data such as sequencing data, data analysis, and expression data related to the study of gene expression grouped by project[@Wheeler2008]. The GEO database helps organize sequencing data into coherent experiments and projects that are labeled by an accession that starts with the prefix `GSM` or `GSE`. Sometimes the experimental data is not included in GEO. Such an example is the sequencing data from the OMNI ATAC-seq publication, which only had data available through SRA. The ENCODE database houses data and annotations for NGS experimental data such as ChIP-seq and ATAC-seq. These data are QC'd, annotated, and reproducibility processed compared to data randomly generated and dumped in GEO. There is also overlap between the two databases, but sometimes there is a lag in deposits and annotations.

### Download `.sra` files and convert them to `.fastq` files with SRA Prefetch and Fasterq-dump

NCBI has developed a toolkit, [SRAtoolkit](https://github.com/ncbi/sra-tools), for interacting with genomics data in their databases. This toolkit has commands like `prefetch` and `fastq-dump` that can be used to retrieve publicly available sequencing data. We use SRA `prefetch` to pre-download the SRA file to our system. Then we use `fasterq-dump` to convert the SRA file to fastq format. The `prefetch` to `fastq-dump` workflow allows for pre-downloading SRA files and converting those files locally as needed.

## Read Alignment and Quality Control: Fastq to BAM

### Trimming Adapters from Reads using Trim-Galore!

Reads produced from sequencing experiments use adapters to help index, prime, and keep track of reads in an experiment. [These sequencing primers need to be removed before downstream data analysis](https://support.illumina.com/bulletins/2016/04/adapter-trimming-why-are-adapter-sequences-trimmed-from-only-the--ends-of-reads.html).

The adapters contain the sequencing primer binding sites, the index sequences, and the sites that allow library fragments to attach to the flow cell lawn. Libraries prepared with Illumina library prep kits require adapter trimming only on the 3’ ends of reads, because adapter sequences are not found on the 5’ ends.

Most of our experiments use paired-end Illumina sequencing technology, so we must process the fastq file that is downloaded with that adapter trimming algorithm. We use [Trim-Galore!](https://github.com/FelixKrueger/TrimGalore) for this purpose. Trim-Galore! uses the popular Cutadapt algorithm with FastQC to apply adapter trimming.

We use the following command to trim adapters from reads:

```bash
trim_galore -q 30 -paired -j 4 ${Fastq1} ${Fastq2}
```

The `-q` flag is saying to keep only reads with a [PHRED](https://en.wikipedia.org/wiki/Phred_quality_score) score 30 or greater.

The `-paired` flag is used to specify that the data is from paired-end sequencing experiments.

The `-j 4` flag is used to specify that the jobs 4 batches, but at least 16 cores are needed. See documentation

### Using STAR vs Bowtie vs BWA-MEM

Our original pipeline used Bowtie2 to align reads to a reference genome. Bowtie2 takes several hours to align reads. Since we are developing workflows meant for high-throughput analysis we wanted to use a faster aligner like STAR. STAR is typically used for aligning reads to a reference transcriptome, but it can be used to align reads to a reference genome with modification. The alignment takes less than an hour per sample. We reference the following project for detailed explanations of quality statistics [HPC guide to STAR](https://github.com/hbctraining/Intro-to-rnaseq-hpc-O2/tree/master/lessons). Another alternative we have tested is using BWA-MEM. We have found that bowtie2 and STAR produce very high signal regions along the genome. These regions are non-unique mapping regions near telomeres and centromeres.

#### Bowtie2

#### STAR

We used the following code for our ATAC-seq alignment with STAR:

```bash
STAR --genomeDir STAR_index
--runThreadN 16
--readFilesIn {fq1} {fq2}
--outFileNamePrefix {Filename}_
--outSAMtype BAM SortedByCoordinate
--outSAMattributes Standard --alignIntronMax 1 --alignMatesGapMax 2000 --alignEndsType EndToEnd
```

#### BWA-MEM

We tried using BWA-MEM for ATAC-seq alignment.

We started by building the reference genome index with the command:

```bash
module load bwa/0.7.17

bwa index Homo_sapiens.GRCh38.fa
```

## Quality Control of Read Alignment

### PHRED Scores and STAR default output

We used STAR so the quality scores are different than those produced by Bowtie2. We can see this when looking at the `bedtools bamtobed` output:

```bash
# The fifth column is the quality score
chr1|9988|10063|SRR5427886.6419238/1|255|+
chr1|9989|10064|SRR5427886.21797648/1|255|+
chr1|9989|10047|SRR5427886.23684048/2|255|+
chr1|9992|10068|SRR5427886.18590314/1|255|+
chr1|10039|10112|SRR5427886.8368275/1|255|+
```

A score of 255 is for unique mapping reads. [STAR Manual](https://physiology.med.cornell.edu/faculty/skrabanek/lab/angsd/lecture_notes/STARmanual.pdf)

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

For now, we will focus on unique mapping reads only.

### Multi-mapped reads

We currently do not have a method for dealing with multi-mapped reads. We will eventually works towards implementing a method similar to [Basenji](https://genome.cshlp.org/content/28/5/739.full.html).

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