# Applying different normalizations to `.bigwig` signal tracks

![maxatac normalize schematic](figures/maxatac_normalize_schematic.png)

## Overview

The `maxatac normalize` function was developed to help users normalize `.bigwig` files using the different approaches available in the literature. There are currently 4 different methods of normalization available:

* `min-max`: Find the genomic min and max values, then scale them between [0,1] or some user-defined range. The max value can be calculated as (1) the absolute max value across the genome (traditional definition of min-max) or (2) you can set a percentile cutoff to use as the max value. Option 2 improved robustness to outlying high ATAC-seq signal and maxATAC prediction accuracy. Specifically, we use the 99th-percentile max value instead of the absolute max value, and, given important performance ramifications, is the default.
* `zscore`: Set the mean value to 0 with a standard deviation of 1.
* `arcsinh`: Transform the values using an inverse hyperbolic sin transformation (arcsinh)

The current default for `maxatac normalize` is the `min-max` normalization approach using the 99th percentile as the maximum value.

### Required flags

* `-i`: The input `.bigwig` file
* `-n`: The string to use for the filename. A `.bw` will be appended to this string.

### Optional flags

Optional flags are geared towards using other normalization methods besides `min-max` normalization. The optional flags such as `--max`, `--min`, and `--max-percentile` allow you to tune the default `min-max` normalization. See the [`maxatac normalize` readme](https://github.com/MiraldiLab/maxATAC/blob/main/docs/readme/normalize.md#Normalize) for more details. Some optional flags will be used in the tutorial section.

## Tutorial

These instructions assume you are using the hg38 genome.

We will use the same example data file ` ` from the [average tutorial](average.md#tutorial).

### How to `min-max` normalize ATAC-seq signal tracks for use with maxATAC

In order to use your own input data with maxATAC you must perform several signal conversion steps as described in the [wiki page for ATAC-seq data processing](ATAC-seq-Data-Processing.md). The last step is using `maxatac normalize` to min-max normalize all values between 0 and 1 based on the 99th percentile max value. This tutorial only describes the min-max normalization step.

1) [Shift reads and find cut sites](ATAC-seq-Data-Processing.md#shift-read-positions-and-find-cut-sites)
2) [Window Tn5 cut sites](ATAC-seq-Data-Processing.md#smooth-signal-using-known-tn5-dimer-width)
3) [Generate Tn5 counts normalized by sequencing depth](ATAC-seq-Data-Processing.md#generating-genome-wide-signal-tracks-of-tn5-counts)
4) Min-max normalize the signal tracks between 0 and 1 using the 99th percentile as the max value.

Command:

```bash
maxatac normalize -i IMR-90_all_chrom.bw -n IMR-90_minmax01_percentile99
```

Output:

```pre
                             _______       _____ 
                          /\|__   __|/\   / ____|
 _ __ ___   __ ___  __   /  \  | |  /  \ | |     
| '_ ` _ \ / _` \ \/ /  / /\ \ | | / /\ \| |     
| | | | | | (_| |>  <  / ____ \| |/ ____ \ |____ 
|_| |_| |_|\__,_/_/\_\/_/    \_\_/_/    \_\_____|
                                                 
                                                 

[2022-08-03 20:20:24,435]
Normalization
  Input bigwig file: IMR-90_all_chrom.bw
  Output filename: IMR-90_minmax01_percentile99.bw
  Output directory: /normalize_output/
  Using min-max normalization
[2022-08-03 20:20:24,438]
Calculating stats per chromosome
[2022-08-03 20:20:24,438]
Calculating statistics for chr1
[2022-08-03 20:20:47,539]
Calculating statistics for chr2
[2022-08-03 20:21:10,937]

...

Calculating statistics for chr22
[2022-08-03 20:28:29,610]
Calculating genome-wide statistics.
[2022-08-03 20:31:19,319]
Sample Statistics
  Genomic minimum value: 0.0
  Genomic max value: 8.459489822387695
  Genomic median (non-zero): 0.231856
  Genomic mean: 0.69545513
  Genomic standard deviation: 2.2569547
[2022-08-03 20:31:19,321]
Normalize and Write BigWig file
[2022-08-03 20:49:22,092]
Total averaging time: 0:28:57.

[2022-08-03 20:49:22,093]
Results saved to: /normalize_output
```

#### Analyzing the results

The output of the `maxatac normalize` function is:

1) The normalized `.bw` file
2) A file of chromosome level statistics
3) A file of genome-wide statistics

### How to `arcsinh` normalize ChIP-seq enrichment signal tracks

## Tests

