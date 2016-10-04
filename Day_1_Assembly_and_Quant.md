# NGS read quality assessment, Transcriptome assembly, and reads mapping

The following details the steps involved in:

*   Read quality assessment, quality trimming, and in silico normalization
*   Generating a Trinity de novo RNA-Seq assembly
*   Evaluating the quality of the Trinity assembly
*   Quantifying transcript expression levels


## Data Overview

For this course we will be using the data from this paper : [“Defining the transcriptomic landscape of Candida glabrata by RNA-Seq”.  Linde et al. Nucleic Acids Res. 2015](http://www.ncbi.nlm.nih.gov/pubmed/?term=25586221)

The data exist on this directory:

    % ls ~/shared_ro/rnaseq_data/

    GSNO_rep1_1.fastq  ph8_rep1_1.fastq  wt37_rep1_1.fastq
    GSNO_rep1_2.fastq  ph8_rep1_2.fastq  wt37_rep1_2.fastq
    GSNO_rep2_1.fastq  ph8_rep2_1.fastq  wt37_rep2_1.fastq
    GSNO_rep2_2.fastq  ph8_rep2_2.fastq  wt37_rep2_2.fastq
    GSNO_rep3_1.fastq  ph8_rep3_1.fastq  wt37_rep3_1.fastq
    GSNO_rep3_2.fastq  ph8_rep3_2.fastq  wt37_rep3_2.fast

These are paired-end rna-seq data corresponding to 3 conditions for growing Candida glabrata:  Wildtype (wt), alkaline conditions (ph8) and nitrosative challenge (GSNO).  2M reads were sampled from the original data sets (containing >20M PE reads each).  Each of the three samples has three biological replicates. 

## Setting up your workspace

Before we begin any data processing, create a 'workspace' directory in your home area, and change to that directory like so:

    % mkdir workspace
    % cd workspace

Next, create shortcuts (symbolic links) to these fastq files for the sake of convenience:

    % ln -s ~/shared_ro/rnaseq_data/*fastq .

You can verify that the shortcuts were made by listing the files in long-mode:

    % ls -l 

.

    lrwxrwxrwx 1 training training 54 Oct  3 16:13 GSNO_rep1_1.fastq -> /home/training/shared_ro/rnaseq_data/GSNO_rep1_1.fastq
    lrwxrwxrwx 1 training training 54 Oct  3 16:13 GSNO_rep1_2.fastq -> /home/training/shared_ro/rnaseq_data/GSNO_rep1_2.fastq
    lrwxrwxrwx 1 training training 54 Oct  3 16:13 GSNO_rep2_1.fastq -> /home/training/shared_ro/rnaseq_data/GSNO_rep2_1.fastq
    lrwxrwxrwx 1 training training 54 Oct  3 16:13 GSNO_rep2_2.fastq -> /home/training/shared_ro/rnaseq_data/GSNO_rep2_2.fastq
    lrwxrwxrwx 1 training training 54 Oct  3 16:13 GSNO_rep3_1.fastq -> /home/training/shared_ro/rnaseq_data/GSNO_rep3_1.fastq
    lrwxrwxrwx 1 training training 54 Oct  3 16:13 GSNO_rep3_2.fastq -> /home/training/shared_ro/rnaseq_data/GSNO_rep3_2.fastq
    lrwxrwxrwx 1 training training 53 Oct  3 16:13 ph8_rep1_1.fastq -> /home/training/shared_ro/rnaseq_data/ph8_rep1_1.fastq
    lrwxrwxrwx 1 training training 53 Oct  3 16:13 ph8_rep1_2.fastq -> /home/training/shared_ro/rnaseq_data/ph8_rep1_2.fastq
    lrwxrwxrwx 1 training training 53 Oct  3 16:13 ph8_rep2_1.fastq -> /home/training/shared_ro/rnaseq_data/ph8_rep2_1.fastq 
    lrwxrwxrwx 1 training training 53 Oct  3 16:13 ph8_rep2_2.fastq -> /home/training/shared_ro/rnaseq_data/ph8_rep2_2.fastq
    lrwxrwxrwx 1 training training 53 Oct  3 16:13 ph8_rep3_1.fastq -> /home/training/shared_ro/rnaseq_data/ph8_rep3_1.fastq
    lrwxrwxrwx 1 training training 53 Oct  3 16:13 ph8_rep3_2.fastq -> /home/training/shared_ro/rnaseq_data/ph8_rep3_2.fastq
    lrwxrwxrwx 1 training training 54 Oct  3 16:13 wt37_rep1_1.fastq -> /home/training/shared_ro/rnaseq_data/wt37_rep1_1.fastq
    lrwxrwxrwx 1 training training 54 Oct  3 16:13 wt37_rep1_2.fastq -> /home/training/shared_ro/rnaseq_data/wt37_rep1_2.fastq
    lrwxrwxrwx 1 training training 54 Oct  3 16:13 wt37_rep2_1.fastq -> /home/training/shared_ro/rnaseq_data/wt37_rep2_1.fastq
    lrwxrwxrwx 1 training training 54 Oct  3 16:13 wt37_rep2_2.fastq -> /home/training/shared_ro/rnaseq_data/wt37_rep2_2.fastq
    lrwxrwxrwx 1 training training 54 Oct  3 16:13 wt37_rep3_1.fastq -> /home/training/shared_ro/rnaseq_data/wt37_rep3_1.fastq
    lrwxrwxrwx 1 training training 54 Oct  3 16:13 wt37_rep3_2.fastq -> /home/training/shared_ro/rnaseq_data/wt37_rep3_2.fastq

For most of the workshop, we will be using these fastq files.


## Environment Setup

For convenience, we'll use the TRINITY_HOME environmental variable that points to the directory where Trinity is installed: 

    %  export TRINITY_HOME=/usr/local/src/trinityrnaseq-2.2.0

and now verify that the setting took hold:

    % echo $TRINITY_HOME

.

    /usr/local/src/trinityrnaseq-2.2.0




## Read Quality Assessment

Running FASTQC on the raw reads

    %  /usr/local/bin/fastqc  wt37_rep1_1.fastq

You can see the files generated as output like so, which lists the files according to their time stamps, and newest files will show up at the bottom of the list:

    % ls -ltr

.

    ...
    -rw-r--r-- 1 brian brian 405767 May 31 20:25 wt37_rep1_1_fastqc.zip
    -rw-r--r-- 1 brian brian 343555 May 31 20:25 wt37_rep1_1_fastqc.html

This generates an html file containing views into the quality of the reads.  From your apache browser link, visit your workspace/ directory and view the above html file that was generated.

You should see a report like so:  

<img src="https://raw.githubusercontent.com/wiki/trinityrnaseq/BernWorkshop2016/images/fastqc_report.png" width=600 />


## Quality trimming

In the event that quality trimming is required, we recommend using the Trimmomatic software. According to MacManes (2014), light trimming of reads at or below Phred=5 scores can improve upon the final transcriptome assembly.  For example purposes, simply to demonstrate the effects of trimming on this high quality data set, we'll restrict it to the high value of 36, which should remove those initial bases with quality values < 36 and we should see the results of this in a subsequent run of fastqc on the trimmed reads.

Just to get some experience in running Trimmomatic, try executing it on our sample data as follows:

      % java -jar $TRINITY_HOME/trinity-plugins/Trimmomatic/trimmomatic.jar \
          PE -phred33 wt37_rep1_1.fastq wt37_rep1_2.fastq  \
          wt37_1.P.qtrim wt37_1.U.qtrim \
          wt37_2.P.qtrim  wt37_2.U.qtrim \
          SLIDINGWINDOW:4:5 LEADING:36 TRAILING:36 MINLEN:25

.

    TrimmomaticPE: Started with arguments: -phred33 wt37_rep1_1.fastq wt37_rep1_2.fastq wt37_1.P.qtrim wt37_1.U.qtrim wt37_2.P.qtrim wt37_2.U.qtrim SLIDINGWINDOW:4:5 LEADING:36 TRAILING:36 MINLEN:25
    Multiple cores found: Using 16 threads
    Input Read Pairs: 2000000 Both Surviving: 1879345 (93.97%) Forward Only Surviving: 94153 (4.71%) Reverse Only Surviving:     18098 (0.90%) Dropped: 8404 (0.42%)
    TrimmomaticPE: Completed successfully


Running FASTQC on the quality-trimmed reads
Normally, after quality trimming, you would confirm the improved read quality statistics by running FASTQC on the quality-trimmed reads.  For example:

    % /usr/local/bin/fastqc wt37_1.P.qtrim


<img src="https://raw.githubusercontent.com/wiki/trinityrnaseq/BernWorkshop2016/images/fastqc_report_postTrimming.png" width=600 />


Note, in the context of running Trinity, it is not necessary that you manually run quality trimming on all of your reads.  Instead, there are options available in Trinity to include automated trimmomatic trimming as shown above (Trinity parameter --trimmomatic).



Resources to examine: 
●	FASTQC website: http://www.bioinformatics.babraham.ac.uk/projects/fastqc/  and manual
●	Trimmomatic website: http://www.usadellab.org/cms/?page=trimmomatic and manual.
●	MacManes (2014) “On the optimal trimming of high-throughput mRNA sequence data.”
○	http://www.ncbi.nlm.nih.gov/pubmed/?term=24567737
○	pdf provided


##  In silico read normalization

Large rna-seq data sets will have a large excess of reads corresponding to moderately and highly expressed transcripts, and these are far more than what are needed for their assembly.  By removing the excess reads, we can lower memory consumption and speed up the assembly process. In silico normalization is an effective way of identifying and removing those excess reads. (link to diginorm).  We have a process integrated into Trinity to perform in silico normalization.  Try running it like so, just for example purposes.  

    % $TRINITY_HOME/util/insilico_read_normalization.pl \
       --seqType fq --JM 1G --max_cov 50 --left wt37_1.P.qtrim --right wt37_2.P.qtrim \
       --pairs_together --output insil_norm_ex

.

    1189570 / 1879312 = 63.30% reads selected during normalization.
    1094 / 1879312 = 0.06% reads discarded as likely aberrant based on coverage profiles.
    
    Normalization complete. See outputs: 
	/home/training/workspace/insil_norm_ex/wt37_1.P.qtrim.normalized_K25_C50_pctSD200.fq
	/home/training/workspace/insil_norm_ex/wt37_2.P.qtrim.normalized_K25_C50_pctSD200.fq

Even with this small 2M set of paired reads, ~40% of the reads were removed as 'excess'.  Note, this process only impacts the moderately and highly expressed transcripts. Any reads corresponding to lowly expressed transcripts should continue to exist in the normalized read sets.

Also note that normalization, like quality trimming, is - for the sake of convenience - integrated into Trinity itself, so you can just use the '--normalize_reads' parameter to include read normalization as part of the Trinity assembly pipeline.


## Running Trinity

When running Trinity on a set of RNA-Seq data involving multiple samples and replicates per sample, we aim to build a single assembly containing all reads.  Because Trinity requires a lot of RAM and can take hours to days to run on large data sets, we're only going to run Trinity here on a small set of data as a way of getting the 'Trinity experience'.  For downstream analysis (further below), you'll use a Trinity assembly provided to you that is based on having assembled all the reads and took 2 hours to complete.  Your assembly will take ~10 minutes or so.


Try assembling a small subset of 100k reads from the in silico normalized and quality-trimmed reads like so.

First, take the top 100k reads from each of the paired-ends of one of the samples. Note, since in fastq file format there are 4 lines / sequence record, we'll want to take the top 400k lines of each file to obtain the top 100k reads.

    % head -n400000 insil_norm_ex/wt37_1.P.qtrim.normalized_K25_C50_pctSD200.fq > left.100k.fastq
    % head -n400000 insil_norm_ex/wt37_2.P.qtrim.normalized_K25_C50_pctSD200.fq > right.100k.fastq

Now run Trinity to assemble those reads:

    % $TRINITY_HOME/Trinity --left left.100k.fastq --right right.100k.fastq \
       --CPU 2 --max_memory 1G --seqType fq --output test_trinity_outdir

Running Trinity on this data set may take ~10 minutes.  You'll see it progress through the various stages, starting with Jellyfish to generate the k-mer catalog, then followed by Inchworm to assemble 'draft' contigs, Chrysalis to cluster the contigs and build de Bruijn graphs, and finally Butterfly for tracing paths through the graphs and reconstructing the final isoform sequences. 

Running a typical Trinity job requires ~1 hour and ~1G RAM per ~1 million PE reads. You'd normally run it on a high-memory machine and let it churn for hours or days.

The assembled transcripts will be found at 'trinity_out_dir/Trinity.fasta'.

Just to look at the top few lines of the assembled transcript fasta file, you can run:

    % head test_trinity_outdir/Trinity.fasta 

and you can see the Fasta-formatted Trinity output:

    >TRINITY_DN889_c0_g1_i1 len=259 path=[473:0-258] [-1, 473, -2]
    GAACAATGTCTACACTGTCTTCAACTTGGATGACAAGGAACTTTCATTGGCTCAAGCTAA
    CTACAATTCATCTCTGAAACCAGATATTGAAGAAATCAAGGATACTGTCCCTAGCGCTGT
    GCTGGCTCCACAATACTACAACACATTCTCAGCTGACCCAACTGCCACTGCAGTCACTGG
    TAACATCTTTGCACCAGAGGCCACTATGTCCATGGCTGCTCCAGCTAATGCTTCTAGAAA
    CTCTTCATTAAACTCTCCT
    >TRINITY_DN810_c0_g1_i1 len=226 path=[407:0-225] [-1, 407, -2]
    GATGATATCAACAATGAGACTTGTGAACCAGGTGAAGAAAACTCTTTCTTTGTATGCGAC
    CTAGGTGAAATTGAAAGATTGTACGCTAACTGGTGGAAAGAACTACCAAGAGTTCAGCCA
    TTTTACGCTGTCAAGTGTAACCCAGATTTGAAGATAATAAGAAAATTGGCTGACCTCGGA

>Note, the sequences you see will likely be different, as the order of sequences in the output is not deterministic.

The FASTA sequence header for each of the transcripts contains the identifier for the transcript (eg. 'TRINITY_DN889_c0_g1_i1'), the length of the transcript, and then some information about how the path was reconstructed by the software by traversing nodes within the graph. 
 

It is often the case that multiple isoforms will be reconstructed for the same 'gene'.  Here, the 'gene' identifier corresponds to the prefix of the transcript identifier, such as 'TRINITY_DN506_c0_g1', and the different isoforms for that 'gene' will contain different isoform numbers in the suffix of the identifier (eg. TRINITY_DN506_c0_g1_i1 and TRINITY_DN506_c0_g1_i2 would be two different isoform sequences reconstructed for the single gene TRINITY_DN506_c0_g1).  It is useful to perform certain downstream analyses, such as differential expression, at both the 'gene' and at the 'isoform' level.


####  Switch to using a more complete assembly (provided)

Now that you've gotten the 'Trinity assembly experience', let's switch to using a more complete assembly that was generated using 18M total PE reads (2M per replicate * 3 samples * 3 replicates per sample).  

First, to avoid confusion, delete your 'test_trinity_outdir/' directory, recursively.

    % rm -rf test_trinity_outdir/

Then, copy over the following Trinity assembly to your workspace:

    % cp ~/shared_ro/Trinity.fasta .

We'll use this Trinity.fasta file for all further studies below.


## Evaluating the assembly

There are several ways to quantitatively as well as qualitatively assess the overall quality of the assembly, and we outline many of these methods at our [Trinity wiki](https://github.com/trinityrnaseq/trinityrnaseq/wiki/Transcriptome-Assembly-Quality-Assessment).  


### Assembly Statistics that are *NOT* very useful

You can count the number of assembled transcripts by using 'grep' to retrieve only the FASTA header lines and piping that output into 'wc' (word count utility) with the '-l' parameter to just count the number of lines.

    % grep '>' Trinity.fasta | wc -l

>How many were assembled?

It's useful to know how many transcript contigs were assembled, but it's not very informative.  The deeper you sequence, the more transcript contigs you will be able to reconstruct.  It's not unusual to assemble over a million transcript contigs with very deep data sets and complex transcriptomes, but as you'll see below (in the section containing the more informative guide to assembly assessment) a fraction of the transcripts generally best represent the input RNA-Seq reads.


#### Examine assembly stats

Capture some basic statistics about the Trinity assembly:

     % $TRINITY_HOME/util/TrinityStats.pl Trinity.fasta

.

    ################################
    ## Counts of transcripts, etc.
    ################################
    Total trinity 'genes':	7648
    Total trinity transcripts:	7719
    Percent GC: 38.88
    
    ########################################
    Stats based on ALL transcript contigs:
    ########################################

	Contig N10: 4318
	Contig N20: 3395
	Contig N30: 2863
	Contig N40: 2466
	Contig N50: 2065
    
	Median contig length: 1038
	Average contig: 1354.26
	Total assembled bases: 10453524
    
    
    #####################################################
    ## Stats based on ONLY LONGEST ISOFORM per 'GENE':
    #####################################################
    
	Contig N10: 4317
	Contig N20: 3375
	Contig N30: 2850
	Contig N40: 2458
	Contig N50: 2060
    
	Median contig length: 1044
	Average contig: 1354.49
	Total assembled bases: 10359175


The total number of reconstructed transcripts should match up identically to what we counted earlier with our simple 'grep | wc' command.  The total number of 'genes' is also reported - and simply involves counting up the number of unique transcript identifier prefixes (without the _i isoform numbers).  When the 'gene' and 'transcript' identifiers differ, it's due to transcripts being reported as alternative isoforms for the same gene.  In our tiny example data set, we unfortunately do not reconstruct any alternative isoforms, and note that alternative splicing in this yeast species may be fairly rare. Tackling an insect or mammal transcriptome would be expected to yield many alternative isoforms.

You'll also see 'Contig N50' values reported.  You'll remmeber from the earlier lectures on genome assembly that the 'N50 statistic indica
tes that at least half of the assembled bases are in contigs of at least that contig length'.  We extend the N50 statistic to provide N40,
 N30, etc. statistics with similar meaning. As the N-value is decreased, the corresponding length will increase.  

Most of this is not quantitatively useful, and the values are only reported for historical reasons - it's simply what everyone used to do in the early days of transcriptome assembly. The N50 statistic in RNA-Seq assembly can be easily biased in the following ways:

* Overzealous reconstruction of long alternatively spliced isoforms: If an assembler tends to generate many different 'versions' of splicing for a gene, such as in a combinatorial way, and those isoforms tend to have long sequence lengths, the N50 value will be skewed towards a higher value.

* Highly sensitive reconstruction of lowly expressed isoforms:  If an assembler is able to reconstruct transcript contigs for those transcirpts that are very lowly expressed, these contigs will tend to be short and numerous, biasing the N50 value towards lower values.  As one sequences deeper, there will be more evidence (reads) available to enable reconstruction of these short lowly expressed transcripts, and so deeper sequencing can also provide a downward skew of the N50 value.


### Assembly statistics that are *MORE* useful

We now move into the section containing more meaningful metrics for evaluating your transcriptome assembly.


#### Representation of reads

A high quality transcriptome assembly is expected to have strong representation of the reads input to the assembler.  By aligning the RNA-Seq reads back to the transcriptome assembly, we can quantify read representation.  In Trinity, we have a script that will count the number of reads that are found as properly paired alignments in addition to those that align to separate contigs (improperly paired), in addition to those cases where only one of the paired reads (the left or the right read of the pair) aligns to a contig.  Run the following, first using bowtie2 to generate alignments and then counting the number of reads according to alignment configurations:

>Note, for the sake of time and compute resources, we'll run this on the small set of reads we extracted earlier, but normally you would run this on each of your sets of reads.


First build a bowtie2 index for the Trinity assembly:

    % bowtie2-build Trinity.fasta Trinity.fasta


Next align the reads to the Trinity assembly and generate a readname-sorted bam file:

    % bowtie2 --local --no-unal -x Trinity.fasta -q -1 left.100k.fastq -2 right.100k.fastq \
            | samtools view -Sb - | samtools sort -no - - > bowtie2.nameSorted.bam

.

    [samopen] SAM header is present: 7719 sequences.
    100000 reads; of these:
     100000 (100.00%) were paired; of these:
       1396 (1.40%) aligned concordantly 0 times
      92183 (92.18%) aligned concordantly exactly 1 time
      6421 (6.42%) aligned concordantly >1 times
      ----
      1396 pairs aligned concordantly 0 times; of these:
       372 (26.65%) aligned discordantly 1 time
      ----
      1024 pairs aligned 0 times concordantly or discordantly; of these:
      2048 mates make up the pairs; of these:
        1483 (72.41%) aligned 0 times
        314 (15.33%) aligned exactly 1 time
        251 (12.26%) aligned >1 times
    99.26% overall alignment rate



The output file generated above will be a single bam file 'bowtie2.nameSorted.bam', which has the reads sorted according to the read name.  Using this file and another script in the Trinity software suite, we can count the number of reads that correspond to the different alignment categories.

  $TRINITY_HOME/util/SAM_nameSorted_to_uniq_count_stats.pl bowtie2.nameSorted.bam 

.

    #read_type	count	pct
    proper_pairs	98800	99.39
    improper_pairs	311	0.31
    left_only	187	0.19
    right_only	108	0.11
    
    Total aligned rnaseq fragments: 99406

>Note, if your numbers are not exactly identical to the above, they should be very close. No worries.

Generally, in a high quality assembly, you would expect to see at least ~70% and at least ~70% of the reads to exist as proper pairs. If you find a large number of 'improper_pairs', it generally indicates that both paired reads align to the assembly, but they align to different transcript contigs - which is usually the sign of a fractured assembly. In that case, deeper sequencing and assembly of more reads would be expected to lead to major improvements here.


#### Assess number of full-length coding transcripts

Another very useful metric in evaluating your assembly is to assess the number of fully reconstructed coding transcripts.  This can be done by performing a BLASTX search of your assembled transcript sequences to a high quality database of protein sequences, such as provided by [SWISSPROT](http://www.uniprot.org/).  Searching a large protein database using BLASTX can take a while - longer than we want during this workshop, so instead, we'll search the mini-version of SWISSPROT that comes installed in our data/ directory:


    % blastx -query Trinity.fasta \
             -db ~/shared_ro/dbs/sprot.mini.pep -out blastx.outfmt6 \
             -evalue 1e-20 -num_threads 2 -max_target_seqs 1 -outfmt 6


The above blastx command will have generated an output file 'blastx.outfmt6', storing only the single best matching protein given the E-value threshold of 1e-20.  By running another script in the Trinity suite, we can compute the length representation of best matching SWISSPROT matches like so:

    % $TRINITY_HOME/util/analyze_blastPlus_topHit_coverage.pl \
                 blastx.outfmt6 Trinity.fasta \
                 ~/shared_ro/dbs/sprot.mini.pep | column -t

.

    #hit_pct_cov_bin  count_in_bin  >bin_below
    100               2460          2460
    90                369           2829
    80                224           3053
    70                203           3256
    60                194           3450
    50                149           3599
    40                121           3720
    30                95            3815
    20                81            3896
    10                16            3912


The above table lists bins of percent length coverage of the best matching protein sequence along with counts of proteins found within that bin.  For example, 2460 proteins are matched by more than 90% of their length up to 100% of their length.  There are 369 matched by more than 80% and up to 90% of their length.  The third column provides a running total, indicating that 2829 transcripts match more than 80% of their length, and 3053 transcripts match more than 70% of their length, etc.

The count of full-length transcripts is going to be dependent on how good the assembly is in addition to the depth of sequencing, but should saturate at higher levels of sequencing.  Performing this full-length transcript analysis using assemblies at different read depths and plotting the number of full-length transcripts as a function of sequencing depth will give you an idea of whether or not you've sequenced deeply enough or you should consider doing more RNA-Seq to capture more transcripts and obtain a better (more complete) assembly.


We'll explore some additional metrics that are useful in assessing the assembly quality below, but they require that we estimate expression values for our transcripts, so we'll tackle that first.


## Transcript expression quantitation

To estimate the expression levels of the Trinity-reconstructed transcripts, we use the strategy supported by the RSEM software involving read alignment followed by expectation maximization to assign reads according to maximum likelihood estimates. In essence, we first align the original rna-seq reads back against the Trinity transcripts, then run RSEM to estimate the number of rna-seq fragments that map to each contig.  Because the abundance of individual transcripts may significantly differ between samples, the reads from each sample (and each biological replicate) must be examined separately, obtaining sample-specific abundance values.

### Abundance estimation using RSEM

We include a script to facilitate running of RSEM on Trinity transcript assemblies.  The script we execute below will run the Bowtie aligner to align reads to the Trinity transcripts, and RSEM will then evaluate those alignments to estimate expression values.  Again, we need to run this separately for each sample and biological replicate (ie. each pair of fastq files).

Let's start with one of the wt37 fastq pairs like so:

     %  $TRINITY_HOME/util/align_and_estimate_abundance.pl --seqType fq \
             --left wt37_rep1_1.fastq  \
             --right wt37_rep1_2.fastq  \
             --transcripts Trinity.fasta  \
             --output_prefix wt37_rep1 \
             --est_method RSEM  --aln_method bowtie \
             --trinity_mode --coordsort_bam \
             --output_dir wt37_rep1_rsem \
             --prep_reference

The outputs generated from running the command above will exist in the wt37_rep1_rsem/ directory, as we indicate with the --output_dir parameter above.   Since this is the first time we're running RSEM, we need to prepare the Trinity.fasta file for alignment with the bowtie software, and so we'll simply include the --prep_reference parameter to invoke that functionality.

The primary output generated by RSEM is the file containing the expression values for each of the transcripts.  Examine this file like so:

     % head wt37_rep1_rsem/wt37_rep1.isoforms.results | column -t

and you should see the top of a tab-delimited file:

    transcript_id            gene_id               length  effective_length  expected_count  TPM     FPKM    IsoPct
    TRINITY_DN0_c0_g1_i1     TRINITY_DN0_c0_g1     2010    1881.38           225.00          72.01   65.65   100.00
    TRINITY_DN0_c0_g2_i1     TRINITY_DN0_c0_g2     2011    1882.38           0.00            0.00    0.00    100.00
    TRINITY_DN1000_c0_g1_i1  TRINITY_DN1000_c0_g1  1664    1535.38           208.00          81.57   74.37   100.00
    TRINITY_DN1001_c0_g1_i1  TRINITY_DN1001_c0_g1  2948    2819.38           8.00            1.71    1.56    100.00
    TRINITY_DN1002_c0_g1_i1  TRINITY_DN1002_c0_g1  351     222.54            1.00            2.71    2.47    100.00
    TRINITY_DN1003_c0_g1_i1  TRINITY_DN1003_c0_g1  1913    1784.38           91.00           30.71   28.00   100.00
    TRINITY_DN1004_c0_g1_i1  TRINITY_DN1004_c0_g1  2395    2266.38           167.00          44.37   40.45   100.00
    TRINITY_DN1005_c0_g1_i1  TRINITY_DN1005_c0_g1  3076    2947.38           425.00          86.82   79.16   100.00
    TRINITY_DN1006_c0_g1_i1  TRINITY_DN1006_c0_g1  1141    1012.38           253.00          150.47  137.19  100.00

The key columns in the above RSEM output are the transcript identifier, the 'expected_count' corresponding to the number of RNA-Seq fragments predicted to be derived from that transcript, and the 'TPM' or 'FPKM' columns, which provide normalized expression values for the expression of that transcript in the sample.  

The FPKM expression measurement normalizes read counts according to the length of transcripts from which they are derived (as longer transcripts generate more reads at the same expression level), and normalized according to sequencing depth.  The FPKM acronym stand for 'fragments per kilobase of cDNA per million fragments mapped'. 

TPM 'transcripts per million' is generally the favored metric, as all TPM values should sum to 1 million, and TPM nicely reflects the relative molar concentration of that transcript in the sample. FPKM values, on the other hand, do not always sum to the same value, and do not have the similar property of inherrently representing a proportion within a sample, making comparisons between samples less straightforward.  TPM values can be easily computed from FPKM values like so:  TPMi = FPKMi / (sum all FPKM values) * 1 million.

Note, a similar RSEM outputted gene expression file exists for the 'gene' level expression data. For example:

    %  head wt37_rep1_rsem/wt37_rep1.genes.results | column -t 

.


    gene_id               transcript_id(s)         length   effective_length  expected_count  TPM     FPKM
    TRINITY_DN0_c0_g1     TRINITY_DN0_c0_g1_i1     2010.00  1881.38           225.00          72.01   65.65
    TRINITY_DN0_c0_g2     TRINITY_DN0_c0_g2_i1     2011.00  1882.38           0.00            0.00    0.00
    TRINITY_DN1000_c0_g1  TRINITY_DN1000_c0_g1_i1  1664.00  1535.38           208.00          81.57   74.37
    TRINITY_DN1001_c0_g1  TRINITY_DN1001_c0_g1_i1  2948.00  2819.38           8.00            1.71    1.56
    TRINITY_DN1002_c0_g1  TRINITY_DN1002_c0_g1_i1  351.00   222.54            1.00            2.71    2.47
    TRINITY_DN1003_c0_g1  TRINITY_DN1003_c0_g1_i1  1913.00  1784.38           91.00           30.71   28.00
    TRINITY_DN1004_c0_g1  TRINITY_DN1004_c0_g1_i1  2395.00  2266.38           167.00          44.37   40.45
    TRINITY_DN1005_c0_g1  TRINITY_DN1005_c0_g1_i1  3076.00  2947.38           425.00          86.82   79.16


### Transcript expression quantitation using Kallisto

Kallisto is a newly developed tool for doing rna-seq based quantitation of transcript expression. It is both very accurate and very fast.  Try running kallisto on this same set of reads for the sake of comparison.

     %  $TRINITY_HOME/util/align_and_estimate_abundance.pl --seqType fq \
             --left wt37_rep1_1.fastq  \
             --right wt37_rep1_2.fastq  \
             --transcripts Trinity.fasta  \
             --output_prefix wt37_rep1 \
             --est_method kallisto \
             --trinity_mode  \
             --output_dir wt37_rep1_kallisto \
             --prep_reference

In the case of kallisto, you'll find the transcript expression results in the file 'wt37_rep1_kallisto/abundance.tsv'.  View it like so:

    % head wt37_rep1_kallisto/abundance.tsv | column -t

.

    target_id               length  eff_length  est_counts   tpm
    TRINITY_DN144_c0_g1_i1  4833    4703.42     138          16.266
    TRINITY_DN144_c0_g2_i1  2228    2098.42     0.000103136  2.72479e-05
    TRINITY_DN179_c0_g1_i1  1524    1394.42     227          90.2502
    TRINITY_DN159_c0_g1_i1  659     529.534     7.75713      8.12123
    TRINITY_DN159_c0_g2_i1  247     119.949     0.24287      1.12251
    TRINITY_DN153_c0_g1_i1  2378    2248.42     16           3.9451
    TRINITY_DN130_c0_g1_i1  215     89.2898     776          4818.09
    TRINITY_DN130_c1_g1_i1  295     166.986     216          717.115
    TRINITY_DN106_c0_g1_i1  4442    4312.42     390          50.137

and similarly, we have a file containing the 'gene' level expression estimates:

    % head wt37_rep1_kallisto/abundance.tsv.genes | column -t

.


    target_id             length   eff_length  est_counts  tpm
    TRINITY_DN2774_c0_g1  2926.00  2796.42     31.00       6.15
    TRINITY_DN5482_c0_g1  3064.00  2934.42     344.00      64.99
    TRINITY_DN6803_c0_g1  1439.00  1309.42     1379.00     583.85
    TRINITY_DN386_c0_g2   4279.00  4149.42     3.23        0.43
    TRINITY_DN23_c0_g2    632.00   502.53      9.99        11.02
    TRINITY_DN5348_c0_g1  2091.00  1961.42     264.00      74.62
    TRINITY_DN5222_c0_g1  2416.00  2286.42     148.00      35.89
    TRINITY_DN4680_c0_g1  1420.00  1290.42     167.00      71.75
    TRINITY_DN2900_c0_g1  283.00   155.12      1.00        3.57

#### Run kallisto on each of the remaining pairs of samples.

Running this on all the samples can be monotonous, and with many more samples, advanced users would generally write a short script to fully automate this process.  We won't be scripting here, but instead just directly execute abundance estimation just as we did above but on the other five pairs of fastq files.  We'll examine the outputs of each in turn, as a sanity check and also just for fun.

Abundance estimates for wt37_rep2:

      %  $TRINITY_HOME/util/align_and_estimate_abundance.pl --seqType fq \
             --left wt37_rep2_1.fastq  \
             --right wt37_rep2_2.fastq  \
             --transcripts Trinity.fasta  \
             --output_prefix wt37_rep2 \
             --est_method kallisto \
             --trinity_mode  \
             --output_dir wt37_rep2_kallisto
       

Abundance estimates for wt37_rep3:

     %  $TRINITY_HOME/util/align_and_estimate_abundance.pl --seqType fq \
             --left wt37_rep3_1.fastq  \
             --right wt37_rep3_2.fastq  \
             --transcripts Trinity.fasta  \
             --output_prefix wt37_rep3 \
             --est_method kallisto \
             --trinity_mode  \
             --output_dir wt37_rep3_kallisto 

Now we're done with processing the wt37 biological replicates, and we'll proceed to now run abundance estimations for the **GSNO** samples.

Abundance estimates for GSNO_rep1:

    %  $TRINITY_HOME/util/align_and_estimate_abundance.pl --seqType fq \
             --left GSNO_rep1_1.fastq  \
             --right GSNO_rep1_2.fastq  \
             --transcripts Trinity.fasta  \
             --output_prefix GSNO_rep1 \
             --est_method kallisto \
             --trinity_mode  \
             --output_dir GSNO_rep1_kallisto 


Abundance estimates for GSNO_rep2:

    %  $TRINITY_HOME/util/align_and_estimate_abundance.pl --seqType fq \
             --left GSNO_rep2_1.fastq  \
             --right GSNO_rep2_2.fastq  \
             --transcripts Trinity.fasta  \
             --output_prefix GSNO_rep2 \
             --est_method kallisto \
             --trinity_mode  \
             --output_dir GSNO_rep2_kallisto 


Abundance estimates for GSNO_rep3:

    %  $TRINITY_HOME/util/align_and_estimate_abundance.pl --seqType fq \
             --left GSNO_rep3_1.fastq  \
             --right GSNO_rep3_2.fastq  \
             --transcripts Trinity.fasta  \
             --output_prefix GSNO_rep3 \
             --est_method kallisto \
             --trinity_mode  \
             --output_dir GSNO_rep3_kallisto 


And now let's tackle abundance estimation for each of the **ph8** sample replicates.

Abundance estimates for ph8_rep1:

    %  $TRINITY_HOME/util/align_and_estimate_abundance.pl --seqType fq \
             --left ph8_rep1_1.fastq  \
             --right ph8_rep1_2.fastq  \
             --transcripts Trinity.fasta  \
             --output_prefix ph8_rep1 \
             --est_method kallisto \
             --trinity_mode  \
             --output_dir ph8_rep1_kallisto


Abundance estimates for ph8_rep2:

    %  $TRINITY_HOME/util/align_and_estimate_abundance.pl --seqType fq \
             --left ph8_rep2_1.fastq  \
             --right ph8_rep2_2.fastq  \
             --transcripts Trinity.fasta  \
             --output_prefix ph8_rep2 \
             --est_method kallisto \
             --trinity_mode  \
             --output_dir ph8_rep2_kallisto

Abundance estimates for ph8_rep3:

    %  $TRINITY_HOME/util/align_and_estimate_abundance.pl --seqType fq \
             --left ph8_rep3_1.fastq  \
             --right ph8_rep3_2.fastq  \
             --transcripts Trinity.fasta  \
             --output_prefix ph8_rep3 \
             --est_method kallisto \
             --trinity_mode  \
             --output_dir ph8_rep3_kallisto


For each of these abundance estimation runs, you should find the corresponding output directories and abundance estimation tables within them.

## Construct an expression matrix

Now, given the expression estimates for each of the transcripts in each of the samples, we're going to pull together expression values into matrices containing transcript IDs in the rows, and sample replicate names in the columns.  We'll make two matrices, one containing the estimated counts, and another containing the TPM expression values that are cross-sample normalized using the TMM method.  This is all done for you by the following script in Trinity, indicating the method we used for expression estimation and providing the list of individual sample abundance estimate files:

    % $TRINITY_HOME/util/abundance_estimates_to_matrix.pl \
        --est_method kallisto  --out_prefix Trinity_trans \
        --name_sample_by_basedir \
        wt37_rep1_kallisto/abundance.tsv \
        wt37_rep2_kallisto/abundance.tsv \
        wt37_rep3_kallisto/abundance.tsv \
        GSNO_rep1_kallisto/abundance.tsv \
        GSNO_rep2_kallisto/abundance.tsv \
        GSNO_rep3_kallisto/abundance.tsv \
        ph8_rep1_kallisto/abundance.tsv \
        ph8_rep2_kallisto/abundance.tsv \
        ph8_rep3_kallisto/abundance.tsv


You should find a matrix file called 'Trinity_trans.counts.matrix', which contains the counts of RNA-Seq fragments mapped to each transcript. Examine the first few lines of the counts matrix:

    % head -n20 Trinity_trans.counts.matrix | column -t

.

                      wt37_rep1_kallisto       wt37_rep2_kallisto  wt37_rep3_kallisto  GSNO_rep1_kallisto  GSNO_rep2_kallisto  GSNO_rep3_kallisto  ph8_rep1_kallisto  ph8_rep2_kallisto  ph8_rep3_kallisto
    TRINITY_DN323_c0_g1_i1   846                 782                 792                 1403                1397                1062               1296               1291               1382
    TRINITY_DN2438_c0_g1_i1  418                 364                 353                 13                  10                  11                 72                 74                 58
    TRINITY_DN4819_c0_g1_i1  136                 128                 165                 58                  64                  52                 84                 94                 66
    TRINITY_DN1223_c0_g1_i1  7                   4                   6                   6                   9                   2                  1                  1                  3 
    TRINITY_DN1807_c0_g1_i1  632                 677                 579                 164                 156                 135                117                69                 82
    TRINITY_DN3825_c0_g1_i1  270                 242                 291                 105                 123                 81                 178                178                163
    TRINITY_DN669_c0_g4_i1   0.00139273          0                   0                   0.0122585           0                   22                 0.00611495         0.000680272        0.009266
    TRINITY_DN3817_c0_g1_i1  104                 130                 157                 344                 361                 250                1051               1065               1126
    TRINITY_DN4696_c0_g1_i1  13                  5                   4                   27                  31                  27                 41                 25                 26
    TRINITY_DN5720_c0_g1_i1  395                 428                 464                 699                 737                 607                347                382                382
    TRINITY_DN246_c0_g2_i1   22.0612             0                   0                   0                   9.98855             0                  0                  0                  0
    TRINITY_DN2531_c0_g1_i1  0                   1                   0                   13                  17                  11                 2                  4                  3
    TRINITY_DN7039_c0_g1_i1  6                   4                   7                   6                   4                   6                  6                  6                  3
    TRINITY_DN1166_c0_g1_i1  30                  37                  23                  8                   9                   17                 13                 16                 12
    TRINITY_DN5294_c0_g1_i1  96                  70                  125                 243                 244                 186                627                537                560
    TRINITY_DN2674_c0_g1_i1  3                   1                   6                   4                   3                   3                  3                  0                  0
    TRINITY_DN707_c0_g1_i1   191                 190                 193                 62                  74                  55                 193                181                154
    TRINITY_DN4048_c0_g1_i1  1418                1173                1292                8430                8173                7243               3845               4091               4051
    TRINITY_DN513_c0_g1_i1   90                  57                  87                  191                 209                 161                162                136                147

You'll see that the above matrix has integer values representing the number of RNA-Seq paired-end fragments that are estimated to have been derived from that corresponding transcript in each of the samples.  Don't be surprised if you see some values that are not exact integers but rather fractional read counts. This happens if there are multiply-mapped reads (such as to common sequence regions of different isoforms), in which case the multiply-mapped reads are fractionally assigned to the corresponding transcripts according to their maximum likelihood.

The counts matrix will be used by edgeR (or other tools in Bioconductor, eg. DESeq2) for statistical analysis and identifying significantly differentially expressed transcripts.


Now take a look at the first few lines of the normalized expression matrix:

    %  head -n20 Trinity_trans.TMM.EXPR.matrix | column -t

.

                       wt37_rep1_kallisto       wt37_rep2_kallisto  wt37_rep3_kallisto  GSNO_rep1_kallisto  GSNO_rep2_kallisto  GSNO_rep3_kallisto  ph8_rep1_kallisto  ph8_rep2_kallisto  ph8_rep3_kallisto
     TRINITY_DN323_c0_g1_i1   48.683              46.605              41.263              86.390              84.111              80.252             61.934             65.842             70.628
    TRINITY_DN2438_c0_g1_i1  171.798             155.077             134.165             5.737               4.305               5.934              25.409             27.508             21.668
    TRINITY_DN4819_c0_g1_i1  174.458             170.392             206.578             80.622              86.288              87.534             100.517            114.944            81.709
    TRINITY_DN1223_c0_g1_i1  9.443               5.597               7.932               8.778               12.765              3.540              1.265              1.291              3.924
    TRINITY_DN1807_c0_g1_i1  460.899             512.190             398.106             128.816             119.278             129.182            75.552             46.366             55.530
    TRINITY_DN3825_c0_g1_i1  55.670              51.695              54.804              23.199              26.546              21.927             30.905             32.804             30.138
    TRINITY_DN669_c0_g4_i1   0.003               0.000               0.000               0.030               0.000               63.483             0.013              0.002              0.021
    TRINITY_DN3817_c0_g1_i1  64.563              83.701              91.291              229.767             234.888             203.669            571.770            605.334            644.361
    TRINITY_DN4696_c0_g1_i1  8.421               3.359               2.431               18.823              21.049              22.951             23.334             14.851             15.554
    TRINITY_DN5720_c0_g1_i1  379.156             426.502             426.032             724.456             742.406             764.476            301.634            342.615            345.989
    TRINITY_DN246_c0_g2_i1   6.725               0.000               0.000               0.000               3.188               0.000              0.000              0.000              0.000
    TRINITY_DN2531_c0_g1_i1  0.000               5.021               0.000               72.715              90.670              71.765             10.387             21.234             16.164
    TRINITY_DN7039_c0_g1_i1  13.139              9.054               15.705              14.395              9.252               17.241             13.042             13.197             6.704
    TRINITY_DN1166_c0_g1_i1  18.340              23.459              13.162              5.262               5.767               13.639             6.958              8.951              6.758
    TRINITY_DN5294_c0_g1_i1  42.611              32.210              51.411              115.848             113.451             108.366            239.727            215.991            226.430
    TRINITY_DN2674_c0_g1_i1  8.249               2.830               17.239              12.135              8.750               10.830             8.399              0.000              0.000
    TRINITY_DN707_c0_g1_i1   55.410              57.119              51.400              19.290              22.477              20.947             47.524             47.161             40.285
    TRINITY_DN4048_c0_g1_i1  1623.714            1394.333            1431.606            10443.192           9829.451            10882.371          4056.834           4427.397           4434.405
    TRINITY_DN513_c0_g1_i1   17.091              11.214              15.076              38.860              41.542              40.142             25.866             23.063             25.006
               

These are the normalized expression values, which have been further cross-sample normalized using TMM normalization to adjust for any differences in sample composition.  TMM normalization assumes that most transcripts are not differentially expressed, and linearly scales the expression values of samples to better enforce this property.  TMM normalization is described in [A scaling normalization method for differential expression analysis of RNA-Seq data, Robinson and Oshlack, Genome Biology 2010](http://www.genomebiology.com/2010/11/3/R25).

We use the TMM-normalized expression matrix when plotting expression values in heatmaps and other expression analyses.



In addition to the transcript count matrix we created earlier, let's now create a 'gene' level counts matrix like so:

 % $TRINITY_HOME/util/abundance_estimates_to_matrix.pl \
        --est_method kallisto  --out_prefix Trinity_genes \
        --name_sample_by_basedir \
        wt37_rep1_kallisto/abundance.tsv.genes \
        wt37_rep2_kallisto/abundance.tsv.genes \
        wt37_rep3_kallisto/abundance.tsv.genes \
        GSNO_rep1_kallisto/abundance.tsv.genes \
        GSNO_rep2_kallisto/abundance.tsv.genes \
        GSNO_rep3_kallisto/abundance.tsv.genes \
        ph8_rep1_kallisto/abundance.tsv.genes \
        ph8_rep2_kallisto/abundance.tsv.genes \
        ph8_rep3_kallisto/abundance.tsv.genes

You should now find files 'Trinity_genes.counts.matrix' and 'Trinity_genes.TMM.EXPR.matrix' in your workspace area.  We'll use these later when we perform differential expression analysis at both the transcript and at the gene levels separately.



### Another look at assembly quality statistics: ExN50

Although we outline above several of the reasons for why the contig N50 statistic is not a useful metric of assembly quality, below we describe the use of an alternative statistic - the ExN50 value, which we assert is more useful in assessing the quality of the transcriptome assembly. The ExN50 indicates the N50 contig statistic (as earlier) but restricted to the top most highly expressed transcripts.  Compute it like so:

    % $TRINITY_HOME/util/misc/contig_ExN50_statistic.pl Trinity_trans.TMM.EXPR.matrix \
            Trinity.fasta > ExN50.stats



View the contents of the above output file:

    % cat ExN50.stats  | column -t

.

    #E    min_expr    E-N50  num_transcripts
    E3    320852.974  290    1
    E5    20156.591   290    2
    E6    20156.591   290    3
    E7    20156.591   415    4
    E8    20156.591   427    5
    E9    14609.172   610    6
    E10   9892.739    801    7
    ...
    E79   151.033     1716   1030
    E80   149.749     1757   1107
    E81   139.449     1780   1189
    E82   133.932     1801   1278
    E83   118.854     1819   1375
    E84   101.459     1848   1481
    E85   93.910      1860   1596
    E86   87.649      1897   1722
    E87   80.252      1920   1860
    E88   72.408      1939   2011
    E89   65.075      1984   2178
    E90   57.569      2008   2361
    E91   51.728      2022   2565
    E92   47.303      2043   2794
    E93   41.027      2091   3053
    E94   35.334      2132   3350
    E95   30.830      2166   3695
    E96   25.734      2220   4107
    E97   20.764      2245   4613
    E98   14.500      2234   5273
    E99   12.416      2152   6181
    E100  0.037       2066   7704


The N50 based on all expressed transcript contigs (E100) is 2066, but we find the peak N50 at E97 of 2245.  The peak ExN50 can vary considerably depending on the assembly, and it can often be an indicator of the quality of the assembly.


Try plotting the ExN50 statistics:

    % $TRINITY_HOME/util/misc/plot_ExN50_statistic.Rscript ExN50.stats
    
The above command will generate a pdf file 'ExN50.stats.plot.pdf' containing the plot of N50 contig length vs. percent of expression data. View the pdf file within your browser via the apache link.

<img src="https://raw.githubusercontent.com/wiki/trinityrnaseq/BernWorkshop2016/images/ExN50_plot.png" width=600 />


As you can see, the N50 value will tend to peak at a value higher than that computed using the entire data set.  With a high quality transcriptome assembly, the N50 value tends to peak at ~90% or higher amount of the expression data for a high quality assembly. Reporting the ExN50 contig length and corresponding Ex transcript count are more meaningful than reporting statistics based on the entire set of assembled transcripts.

Other examples of ExN50 plots based on assemblies varying the number of input reads are available here:

<https://github.com/trinityrnaseq/trinityrnaseq/wiki/Transcriptome%20Contig%20Nx%20and%20ExN50%20stats>

You can see that as you sequence deeper, you'll end up with an assembly that has an ExN50 peak that approaches the use of ~90% or more of the expression data.


### Using IGV to examine read support for assembled transcripts

Every assembled transcript is only as valid as the reads that support it.  If you ever want to examine the read support for one of your favorite transcripts, you could do this using the IGV browser.  

Try setting up IGV on your machine by visiting [the IGV website](http://software.broadinstitute.org/software/igv/download) and clicking on oen of the Java Web Start icons in the middle of the page.  For most of you, the 'Launch with 2GB' webstart button should be appropriate.

Let's aim to view the earlier bowtie2-aligned reads to our Trinity assembly within IGV. IGV (like most other tools that view or otherwise analyze bam files) require a coordinate-sorted bam file (as opposed to the earlier name-sorted version).  Make a coordinate-sorted version like so:

    %  samtools sort bowtie2.nameSorted.bam bowtie2.coordSorted

and then index the bam file (generating a corresponding .bai file):

    %  samtools index  bowtie2.coordSorted.bam

also index the fasta file (generating a corresponding .fai file) using a different command:

   % samtools faidx Trinity.fasta

Download the following data files from your apache link for viewing locally in IGV:

*  Trinity.fasta
*  Trinity.fasta.fai
*  bowtie2.coordSorted.bam
*  bowtie2.coordSorted.bam.bai

>Note, if you do not find each of the files listed in your apache browser, try refreshing the page to get a fresh view.  Right-click each of the files and 'save as' to download them to your computer.
        
Load in the 'Trinity.fasta' file as a 'genome' via the IGV 'Genomes'->'Load Genome from File' menu.

Load in the 'bowtie2.coordSorted.bam' file via the IGV 'File'->'Load from File' menu. (Again, be sure this is the coordinate-sorted version and NOT the name-sorted version.)


Take some time to familiarize yourself with IGV. Look at a few transcripts and consider the read support. View the reads as pairs to examine the paired-read linkages. 

From your earlier expression data (counts matrix), try finding a highly expressed transcript and view alignments to it within IGV.

<img src="https://raw.githubusercontent.com/wiki/trinityrnaseq/BernWorkshop2016/images/IGV_view.png" width=600 />
