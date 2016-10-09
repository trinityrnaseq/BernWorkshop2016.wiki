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

    %  $TRINITY_HOME/util/SAM_nameSorted_to_uniq_count_stats.pl bowtie2.nameSorted.bam 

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


