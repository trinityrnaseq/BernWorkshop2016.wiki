# Functional annotation of transcripts and identified coding regions using Trinotate and TransDecoder

Now we have a bunch of transcript sequences and have identified some subset of them that appear to be biologically interesting in that they're differentially expressed between our two conditions - but we don't really know what they are or what biological functions they might represent.  We can explore their potential functions by functionally annotating them using our Trinotate software and analysis protocol.  To learn more about Trinotate, you can visit the [Trinotate website](http://trinotate.github.io/).

Let's make sure that we're back in our 'workspace' directory:

    % cd ~/workspace
    % pwd

.

    /home/training/workspace



Now, create a Trinotate/ directory and relocate to it. We'll use this as our Trinotate computation workspace.

    % mkdir Trinotate

    % cd Trinotate

Make a shortcut to your Trinity.fasta file in this Trinotate directory, for sake of convenience:

    %  ln -s ../Trinity.fasta

## Bioinformatics analyses to gather evidence for potential biological functions

Below, we're going to run a number of different tools to capture information about our transcript sequences.


### Identification of likely protein-coding regions in transcripts

[TransDecoder](http://transdecoder.github.io/) is a tool we built to identify likely coding regions within transcript sequences.  It identifies long open reading frames (ORFs) within transcripts and scores them according to their sequence composition.  Those ORFs that encode sequences with compositional properties (codon frequencies) consistent with coding transcripts are reported.

Running TransDecoder is a two-step process.  First run the TransDecoder step that identifies all long ORFs.

    % /usr/local/src/TransDecoder/TransDecoder.LongOrfs -t Trinity.fasta -m 800

>Note, we're setting '-m 800' here only to focus workshop activities on a small set of longest orfs that encode at least 800 amino acids in length.  If you were to run this on your own personal data, you would leave the default setting and not specify -m.

Now, run the step that predicts which ORFs are likely to be coding.

    % /usr/local/src/TransDecoder/TransDecoder.Predict -t Trinity.fasta 

You'll now find a number of output files containing 'transdecoder' in their name:

    %  ls -1 |grep transdecoder
.

    Trinity.fasta.transdecoder.bed
    Trinity.fasta.transdecoder.cds
    Trinity.fasta.transdecoder.gff3
    Trinity.fasta.transdecoder.pep    
    Trinity.fasta.transdecoder_dir/


The file we care about the most here is the 'Trinity.fasta.transdecoder.pep' file, which contains the protein sequences corresponding to the predicted coding regions within the transcripts.

Go ahead and take a look at this file:

    %   less Trinity.fasta.transdecoder.pep

.

    >TRINITY_DN1001_c0_g1::TRINITY_DN1001_c0_g1_i1::g.297::m.297 TRINITY_DN1001_c0_g1::TRINITY_DN1001_c0_g1_i1::g.297  ORF type:complete len:912 (+) TRINITY_DN1001_c0_g1_i1:93-2828(+)
    MKSDFKFSNLLGTVYRQGNVQFSHDGNMLLSPVGNRISVFDLVNNKSFTFAYEHRKNIAT
    FDVNKQGTLLLSVDTDGRAILVNFKTRNVLHHFNFKDKCYSVKFSPDGRYFALAVGRFLQ
    IWKTPDVSQDRQFAPFVRYRVHAGHFQDITSFTWSHDSRFLLTTSKDLTSRVWSINSEDK
    ELVATTLAGHRDYVLGAYFNSTQEKIYTISKDGAVFTWEYISKAQKEGLDEEDLEDEDLS
    KLSWRITKKNFFYANQAKVKCCTFHINSNLLIVGFSNGEFRLYEMPEFVMVQQLSMGQNP
    VNTVSVNNSGEWLAFGSSKLGQLLVYEWQSESYILKQQGHFDATNSLTYSPDGSRVVTAA
    EDGKIKVWDVASGFCLATFEEHTSAVTAVQFAKKGQVLFSASLDGTVRAWDLIRYRNFRV
    FTATERVQFTCLAVEPSGEVVSAGSTDSFDVFVWSVQTGQLLDTLSGHEGPVSCLAFSME
    NAVLASASWDKTIRIWSIFGRSQQVEPLEVFADILAITITPDGKHVAVSTLKGQLTIFDI
    ASGKQIGNIDCRKDIISGRFLQDRFTSKNSERSKYFTTINYSFDGKSIIAGGNNNSICLY
    DVPNEVLLKRFIVSRNMNLNGTLEFLNSSRMTEAGSLDLIDSSGEYSDLEDRIDGSLPGS
    HRGGDMSTRSSRPEIRVTSVQFSPTANAFAAASTEGLLIYSIDETLIFDPFDLDIDITPQ
    ATLEVLAEKDYLTALVMAFRLNEEYLINKVYENVPVTQINSVCNQLPVVYVSRLLTFIGN
    FATTSQHIEFNLLWLKALLIAHGSFMKQHEHMFSSATRAVRRFIGRIAEDVTFLSATNKY
    AYRFLTSTSGKGADSSEEEIQNISDSSSSDEDDVVMQSDDDEDGEWIGFQEKKQQLALSE
    DDSESEDELLQ*
    >TRINITY_DN1005_c0_g1::TRINITY_DN1005_c0_g1_i1::g.298::m.298 TRINITY_DN1005_c0_g1::TRINITY_DN1005_c0_g1_i1::g.298  ORF type:complete len:814 (+) TRINITY_DN1005_c0_g1_i1:165-2606(+)
    MVANSMNLADILKDEVSLERVKELKDQLLKEKSTIDYQLSKESNKNYEAVQESIKLLNIS
    QKDVIEVKDQLSKVKTLSDESKSSISRYDIIFDATRMYEKVDMTSEIYDKIVAFSDTVEQ
    VNRMLDTELAQDGLETGCPYLIQIHYLLTTIRNFQDQMTIMANVSTDDVQRTCQKLFSKV
    SGLVDKFDQLLESLIYDIVEMIRAENYSLVVRLFKIIDFEEREDLRIEAIRNIIKKKEIE
    AEKSTFKKLPSSKNIGRLELESNSKALEYPTDQGLYQEIINGTITTRVQSRGYKNLLYNK
    IKQSIQEMFIEVRKEYDGDKKFDVLNNLDWVFNELLVVKDYVSKYSPPYWNIFDKYYQFY
    YDELHILINELVDAEPETIIILDIIDFDKTFQNTLVKDFGFKRKETKTVIGDTQKETLFK
    DYLNLIVIKMTEWLGNLQKTEFKTFKDRSIPPQSDAENLLLLEGTKTCFQMFSQQVEVAA
    GSSQAKILVGVIEKFSELIENRLSNWISVVDEEVRRLMKYNELYDLDPNAIAPENEVPGG
    LLEYVIALANDQMRAADYAMAIGSKYGAMVTKAYEKEIQTNIDNILDRFADVSQVCISAL
    LTIIFDDLKKPYSEIFSKTWYKGSQAQQISDTISEYLEDIKVLMNPVLYGLFMERLIENT
    ILGYIGALKYEHSIKNKNNKFLESVKRDFEIFYKLFATYIGSSDETIEIVKEKFEVMDYF
    MDLCCEPIDSVMGIWDNFLQRYPDVPVVILEFVLKSRKDIDRSRRKKLVQRAIDLSLRPE
    HLAFISSEEYEPSYLSNFTIKSAKKSEDVGDDY*
    ...


There are a few items to take notice of in the above peptide file. The header lines includes the protein identifier composed of the original transcripts along with 'm.(number)'.  The 'type' attribute indicates whether the protein is 'complete', containing a start and a stop codon; '5prime_partial', meaning it's missing a start codon and presumably part of the N-terminus; '3prime_partial', meaning it's missing the stop codon and presumably part of the C-terminus; or 'internal', meaning it's both 5prime-partial and 3prime-partial. You'll also see an indicator (+) or (-) to indicate which strand the coding region is found on, along with the coordinates of the ORF in that transcript sequence.

This .pep file will be used for various sequence homology and other bioinformatics analyses below.


### Sequence homology searches

Earlier, we ran blastx against our mini SWISSPROT datbase to identify likely full-length transcripts.  Let's run blastx again to capture likely homolog information, and we'll lower our E-value threshold to 1e-5 to be less stringent than earlier.

    % blastx -db ~/shared_ro/dbs/sprot.mini.pep \
             -query Trinity.fasta -num_threads 2 \
             -max_target_seqs 1 -outfmt 6 -evalue 1e-5 \
              > swissprot.blastx.outfmt6

>Note, blastx might take ~10 minutes to complete for this assembly.  Also, you would normally search the full swissprot database. Here we're searching a small relevant subset of Swissprot just to speed up the search in this workshop setting.

Now, let's look for sequence homologies by just searching our predicted protein sequences rather than using the entire transcript as a target:

    % blastp -query Trinity.fasta.transdecoder.pep \
             -db ~/shared_ro/dbs/sprot.mini.pep -num_threads 2 \
             -max_target_seqs 1 -outfmt 6 -evalue 1e-5 \
              > swissprot.blastp.outfmt6

Using our predicted protein sequences, let's also run a HMMER search against the Pfam database, and identify conserved domains that might be indicative or suggestive of function:

    % hmmscan --cpu 2 --domtblout TrinotatePFAM.out \
              ~/shared_ro/dbs/Pfam-A.hmm \
              Trinity.fasta.transdecoder.pep > pfam.log

>Note, hmmscan might also take about 5 to 10 minutes to complete.

### Computational prediction of sequence features

The signalP and tmhmm software tools are very useful for predicting signal peptides (secretion signals) and transmembrane domains, respectively.

To predict signal peptides, run signalP like so:

    %  /usr/local/bin/signalp-4.1/signalp \
       -f short -n signalp.out Trinity.fasta.transdecoder.pep > sigP.log

Take a look at the output file:

    %  less signalp.out

.
 
    ##gff-version 2
    ##sequence-name source  feature start   end     score   N/A ?
    ## -----------------------------------------------------------
    TRINITY_DN31_c0_g1::TRINITY_DN31_c0_g1_i1::g.552::m.552 SignalP-4.1     SIGNAL  1       17      0.713   .       .       YES
    TRINITY_DN339_c0_g1::TRINITY_DN339_c0_g1_i1::g.63::m.63 SignalP-4.1     SIGNAL  1       19      0.874   .       .       YES

>How many of your proteins are predicted to encode signal peptides?


To predict transmembrane domain predictions, run tmhmm like so:

    %  /usr/local/bin/tmhmm-2.0c/bin/tmhmm \
          --short < Trinity.fasta.transdecoder.pep > tmhmm.out

Take a look at the output:

    % less tmhmm.out

.

    TRINITY_DN56_c0_g1_i1|m.126     len=303 ExpAA=126.72    First60=16.21   PredHel=6       Topology=o44-66i100-119o129-148i155-177o187-209i222-241o
    TRINITY_DN56_c0_g2_i1|m.127     len=262 ExpAA=126.02    First60=23.86   PredHel=6       Topology=o5-24i59-78o88-107i114-136o146-168i181-200o


Those entries that have results contain output like so 'Topology=o5-24i59-78o88-107i114-136o146-168i181-200o' are the predicted transmembrane proteins. The number of helices in the transmembrane domain is listed under PredHel=(number) and the topology indicates the region within the protein sequence that spans the membrane from (i) inside to (o) outside the cell.

## Preparing and Generating a Trinotate Annotation Report

Generating a Trinotate annotation report involves first loading all of our bioinformatics computational results into a Trinotate SQLite database. The Trinotate software provides a boilerplate SQLite database called 'Trinotate.sqlite' that comes pre-populated with a lot of generic data about SWISSPROT records and Pfam domains.  Below, we'll populate this database with all of our bioinformatics computes and our expression data.  

### Preparing Trinotate (loading the database)

As a sanity check, be sure you're currently located in your 'Trinotate/' working directory.

    % pwd
.

    /home/training/workspace/Trinotate

Trinotate stores data into an SQLite relational database. A 'boilerplate' database is available that comes preloaded with functional data from swissprot, pfam, and other data sources.  

Copy the boilerplate database over to your Trinotate/ area:

    %  cp ~/shared_ro/Trinotate_v3.sqlite Trinotate.sqlite

Next, load your Trinotate.sqlite database with your Trinity transcripts and predicted protein sequences:
    
    %  /usr/local/src/Trinotate/Trinotate Trinotate.sqlite init \
       --gene_trans_map ../Trinity.fasta.gene_trans_map \
       --transcript_fasta ../Trinity.fasta \
       --transdecoder_pep Trinity.fasta.transdecoder.pep

Load in the various outputs generated earlier:

    %  /usr/local/src/Trinotate/Trinotate Trinotate.sqlite \
           LOAD_swissprot_blastx swissprot.blastx.outfmt6

    %  /usr/local/src/Trinotate/Trinotate Trinotate.sqlite \
           LOAD_swissprot_blastp swissprot.blastp.outfmt6

    %  /usr/local/src/Trinotate/Trinotate Trinotate.sqlite LOAD_pfam TrinotatePFAM.out

    %  /usr/local/src/Trinotate/Trinotate Trinotate.sqlite LOAD_tmhmm tmhmm.out

    %  /usr/local/src/Trinotate/Trinotate Trinotate.sqlite LOAD_signalp signalp.out

### Generate the Trinotate Annotation Report

    % /usr/local/src/Trinotate/Trinotate Trinotate.sqlite report > Trinotate.xls

View the report

    % less Trinotate.xls

.

    #gene_id        transcript_id   sprot_Top_BLASTX_hit    RNAMMER prot_id prot_coords     sprot_Top_BLASTP_hit    Pfam    SignalP TmHMM   eggnog  Kegg    gene_ontology_blast     gene_ontology_pfam      transcript      peptide
    TRINITY_DN144_c0_g1     TRINITY_DN144_c0_g1_i1  MYO2_YEAST^MYO2_YEAST^Q:4762-107,H:1-1561^76.835%ID^E:0^RecName: Full=Myosin-2;^Eukaryota; Fungi; Dikarya; Ascomycota; Saccharomycotina; Saccharomycetes; Saccharomycetales; Saccharomycetaceae; Saccharomyces  .       TRINITY_DN144_c0_g1::TRINITY_DN144_c0_g1_i1::g.1::m.1   62-4831[-]      MYO2_YEAST^MYO2_YEAST^Q:24-1583,H:1-1569^77.016%ID^E:0^RecName: Full=Myosin-2;^Eukaryota; Fungi; Dikarya; Ascomycota; Saccharomycotina; Saccharomycetes; Saccharomycetales; Saccharomycetaceae; Saccharomyces   PF02736.16^Myosin_N^Myosin N-terminal SH3-like domain^29-69^E:0.00035`PF00063.18^Myosin_head^Myosin head (motor domain)^95-791^E:2.5e-283`PF01843.16^DIL^DIL domain^1399-1498^E:7e-26   .       .       .       KEGG:sce:YOR326W`KO:K10357      GO:0032432^cellular_component^actin filament bundle`GO:0005935^cellular_component^cellular bud neck`GO:0005934^cellular_component^cellular bud tip`GO:0031941^cellular_component^filamentous actin`GO:0000131^cellular_component^incipient cellular bud site`GO:0043332^cellular_component^mating projection tip`GO:0071563^cellular_component^Myo2p-Vac17p-Vac8p transport complex`GO:0016459^cellular_component^myosin complex`GO:0030133^cellular_component^transport vesicle`GO:0031982^cellular_component^vesicle`GO:0051015^molecular_function^actin filament binding`GO:0005524^molecular_function^ATP binding`GO:0005516^molecular_function^calmodulin binding`GO:0000146^molecular_function^microfilament motor activity`GO:0007118^biological_process^budding cell apical bud growth`GO:0000132^biological_process^establishment of mitotic spindle orientation`GO:0048313^biological_process^Golgi inheritance`GO:0007107^biological_process^membrane addition at site of cytokinesis`GO:0000001^biological_process^mitochondrion inheritance`GO:0045033^biological_process^peroxisome inheritance`GO:0015031^biological_process^protein transport`GO:0009826^biological_process^unidimensional cell growth`GO:0000011^biological_process^vacuole inheritance`GO:0030050^biological_process^vesicle transport along actin filament`GO:0016192^biological_process^vesicle-mediated transport  GO:0003774^molecular_function^motor activity`GO:0005524^molecular_function^ATP binding`GO:0016459^cellular_component^myosin complex     .       .
    TRINITY_DN144_c0_g2     TRINITY_DN144_c0_g2_i1  MYO2_YEAST^MYO2_YEAST^Q:2218-107,H:850-1561^69.638%ID^E:0^RecName: Full=Myosin-2;^Eukaryota; Fungi; Dikarya; Ascomycota; Saccharomycotina; Saccharomycetes; Saccharomycetales; Saccharomycetaceae; Saccharomyces        .       .       .       .       .       .       .       .    KEGG:sce:YOR326W`KO:K10357      GO:0032432^cellular_component^actin filament bundle`GO:0005935^cellular_component^cellular bud neck`GO:0005934^cellular_component^cellular bud tip`GO:0031941^cellular_component^filamentous actin`GO:0000131^cellular_component^incipient cellular bud site`GO:0043332^cellular_component^mating projection tip`GO:0071563^cellular_component^Myo2p-Vac17p-Vac8p transport complex`GO:0016459^cellular_component^myosin complex`GO:0030133^cellular_component^transport vesicle`GO:0031982^cellular_component^vesicle`GO:0051015^molecular_function^actin filament binding`GO:0005524^molecular_function^ATP binding`GO:0005516^molecular_function^calmodulin binding`GO:0000146^molecular_function^microfilament motor activity`GO:0007118^biological_process^budding cell apical bud growth`GO:0000132^biological_process^establishment of mitotic spindle orientation`GO:0048313^biological_process^Golgi inheritance`GO:0007107^biological_process^membrane addition at site of cytokinesis`GO:0000001^biological_process^mitochondrion inheritance`GO:0045033^biological_process^peroxisome inheritance`GO:0015031^biological_process^protein transport`GO:0009826^biological_process^unidimensional cell growth`GO:0000011^biological_process^vacuole inheritance`GO:0030050^biological_process^vesicle transport along actin filament`GO:0016192^biological_process^vesicle-mediated transport  .       .       .
    TRINITY_DN179_c0_g1     TRINITY_DN179_c0_g1_i1  SNF6_YEAST^SNF6_YEAST^Q:352-843,H:79-229^32.927%ID^E:4.87e-16^RecName: Full=Transcription regulatory protein SNF6;^Eukaryota; Fungi; Dikarya; Ascomycota; Saccharomycotina; Saccharomycetes; Saccharomycetales; Saccharomycetaceae; Saccharomyces`SNF6_YEAST^SNF6_YEAST^Q:1252-1338,H:304-332^72.414%ID^E:2.29e-08^RecName: Full=Transcription regulatory protein SNF6;^Eukaryota; Fungi; Dikarya; Ascomycota; Saccharomycotina; Saccharomycetes; Saccharomycetales; Saccharomycetaceae; Saccharomyces  .       .       .       .       .       .       .       .       KEGG:sce:YHL025W`KO:K11773      GO:0005829^cellular_component^cytosol`GO:0005634^cellular_component^nucleus`GO:0016514^cellular_component^SWI/SNF complex`GO:0006338^biological_process^chromatin remodeling`GO:0006289^biological_process^nucleotide-excision repair`GO:0045944^biological_process^positive regulation of transcription from RNA polymerase II promoter`GO:0005987^biological_process^sucrose catabolic process`GO:0006351^biological_process^transcription, DNA-templated     .       .       .
    TRINITY_DN159_c0_g1     TRINITY_DN159_c0_g1_i1  YL419_YEAST^YL419_YEAST^Q:488-3,H:39-202^68.902%ID^E:5.15e-75^RecName: Full=Putative ATP-dependent RNA helicase YLR419W;^Eukaryota; Fungi; Dikarya; Ascomycota; Saccharomycotina; Saccharomycetes; Saccharomycetales; Saccharomycetaceae; Saccharomyces .       .       .       .       .       .       .       .       KEGG:sce:YLR419W        GO:0005737^cellular_component^cytoplasm`GO:0005524^molecular_function^ATP binding`GO:0004004^molecular_function^ATP-dependent RNA helicase activity`GO:0003676^molecular_function^nucleic acid binding`GO:0006396^biological_process^RNA processing     .       .      .
    TRINITY_DN159_c0_g2     TRINITY_DN159_c0_g2_i1  YL419_YEAST^YL419_YEAST^Q:76-2,H:39-63^72%ID^E:1.98e-06^RecName: Full=Putative ATP-dependent RNA helicase YLR419W;^Eukaryota; Fungi; Dikarya; Ascomycota; Saccharomycotina; Saccharomycetes; Saccharomycetales; Saccharomycetaceae; Saccharomyces       .       .       .       .        .       .       .       .       KEGG:sce:YLR419W        GO:0005737^cellular_component^cytoplasm`GO:0005524^molecular_function^ATP binding`GO:0004004^molecular_function^ATP-dependent RNA helicase activity`GO:0003676^molecular_function^nucleic acid binding`GO:0006396^biological_process^RNA processing     .       .     .
    TRINITY_DN153_c0_g1     TRINITY_DN153_c0_g1_i1  SDA1_YEAST^SDA1_YEAST^Q:2334-100,H:1-767^76.295%ID^E:0^RecName: Full=Protein SDA1;^Eukaryota; Fungi; Dikarya; Ascomycota; Saccharomycotina; Saccharomycetes; Saccharomycetales; Saccharomycetaceae; Saccharomyces       .       .       .       .       .       .       .       .    KEGG:sce:YGR245C`KO:K14856      GO:0005730^cellular_component^nucleolus`GO:0005634^cellular_component^nucleus`GO:0030036^biological_process^actin cytoskeleton organization`GO:0007049^biological_process^cell cycle`GO:0015031^biological_process^protein transport`GO:0042273^biological_process^ribosomal large subunit biogenesis`GO:0000055^biological_process^ribosomal large subunit export from nucleus`GO:0007089^biological_process^traversing start control point of mitotic cell cycle      .       .       .
    TRINITY_DN130_c0_g1     TRINITY_DN130_c0_g1_i1  HS150_YEAS6^HS150_YEAS6^Q:213-1,H:26-108^63.855%ID^E:3.71e-23^RecName: Full=Cell wall mannoprotein HSP150;^Eukaryota; Fungi; Dikarya; Ascomycota; Saccharomycotina; Saccharomycetes; Saccharomycetales; Saccharomycetaceae; Saccharomyces       .       .       .       .       .     .       .       .       .       GO:0005618^cellular_component^cell wall`GO:0005576^cellular_component^extracellular region`GO:0005199^molecular_function^structural constituent of cell wall`GO:0071555^biological_process^cell wall organization       .       .       .


The above file can be very large.  It's often useful to load it into a spreadsheet software tools such as MS-Excel.  If you have a transcript identifier of interest, you can always just 'grep' to pull out the annotation for that transcript from this report.  We'll use TrinotateWeb to interactively explore these data in a web browser below.



Let's use the annotation attributes for the transcripts here as 'names' for the transcripts in the Trinotate database.  This will be useful later when using the TrinotateWeb framework.

    %  /usr/local/src/Trinotate/util/annotation_importer/import_transcript_names.pl \
          Trinotate.sqlite Trinotate.xls

Nothing exciting to see in running the above command, but know that it's helpful for later on.


## Interactively Explore Expression and Annotations in TrinotateWeb

Earlier, we generated large sets of tab-delimited files containg lots of data - annotations for transcripts, matrices of expression values, lists of differentially expressed transcripts, etc.  We also generated a number of plots in PDF format.  These are all useful, but they're not interactive and it's often difficult and cumbersome to extract information of interest during a study.  We're developing TrinotateWeb as a web-based interactive system to solve some of these challenges.  TrinotateWeb provides heatmaps and various plots of expression data, and includes search functions to quickly access information of interest.  Below, we will populate some of the additional information that we need into our Trinotate database, and then run TrinotateWeb and start exploring our data in a web browser.

### Populate the expression data into the Trinotate database

We should still be in our 'workspace/Trinotate' directory for the following.

Load in the transcript and gene-level expression data stored in the matrices we built earlier:

    # load transcript expression data
    %  /usr/local/src/Trinotate/util/transcript_expression/import_expression_and_DE_results.pl \
            --sqlite Trinotate.sqlite \
            --transcript_mode \
            --samples_file ../samples.txt \
            --count_matrix ../Trinity_trans.counts.matrix \
            --fpkm_matrix ../Trinity_trans.TMM.EXPR.matrix

    # load gene expression data
    %  /usr/local/src/Trinotate/util/transcript_expression/import_expression_and_DE_results.pl \
            --sqlite Trinotate.sqlite \
            --gene_mode \
            --samples_file ../samples.txt \
            --count_matrix ../Trinity_genes.counts.matrix \
            --fpkm_matrix ../Trinity_genes.TMM.EXPR.matrix

Import the DE results from our edgeR result directories:

    # load transcript DE data:
    %  /usr/local/src/Trinotate/util/transcript_expression/import_expression_and_DE_results.pl \
           --sqlite Trinotate.sqlite \
           --transcript_mode \
           --samples_file ../samples.txt \
           --DE_dir ../edgeR_trans

    # load gene DE data:
    %  /usr/local/src/Trinotate/util/transcript_expression/import_expression_and_DE_results.pl \
           --sqlite Trinotate.sqlite \
           --gene_mode \
           --samples_file ../samples.txt \
           --DE_dir ../edgeR_genes

At this point, the Trinotate database should be fully populated and ready to be used by TrinotateWeb.

### Launch and Surf TrinotateWeb

TrinotateWeb is web-based software and runs locally on the same hardware we've been running all our computes (as opposed to your typical websites that you visit regularly, such as Facebook).  

Visit your TrinotateWeb portal from your existing apache connection like so:

    http://http://binfservapp05.unibe.ch:${YOUR_PORT_NUMBER}/cgi-bin/index.cgi

    

You should see a web form like so:

<img src="https://raw.githubusercontent.com/wiki/trinityrnaseq/BernWorkshop2016/images/trinotateWeb_entrypoint.png" width=450 />

In the text box, put the path to your Trinotate.sqlite database, as shown above ("/home/training/workspace/Trinotate/Trinotate.sqlite").  Click 'Submit'.

You should now have TrinotateWeb running and serving the content in your Trinotate database:

<img src="https://raw.githubusercontent.com/wiki/trinityrnaseq/BernWorkshop2016/images/trinotateWeb_homepage.png" width=450 />

Take some time to click the various tabs and explore what's available.

eg. Under 'Annotation Keyword Search', search for 'transporter'


eg. Under 'Differential Expression', examine your earlier-defined transcript clusters.  Also, launch MA or Volcano plots to explore the DE data.

We will explore TrinotateWeb functionality together as a group.



## Extract transcript clusters by expression profile by cutting the dendrogram

Let's revisit the edgeR_trans/ directory and further explore the patterns of differentially expressed transcripts.

    % cd ~/workspace/edgeR_trans

And take another look at the heatmap of clustered transcript expression profiles from within your browser (view file: "diffExpr.P1e-3_C2.matrix.log2.centered.dat.genes_vs_samples_heatmap.pdf")

<img src="https://raw.githubusercontent.com/wiki/trinityrnaseq/BernWorkshop2016/images/DE_edgeR_trans_heatmap_brightened.png" width=450 />
 
The transcript expression profile clustering on the left side of the heatmap defines several large clusters of transcripts that have similar expression patterns across the different samples.

Extract clusters of transcripts with similar expression profiles by cutting the transcript cluster dendrogram at a given percent of its height (ex. 60%), like so:

    # first, let's again make sure the TRINITY_HOME env var is set to the installation path.
    %  export TRINITY_HOME=/usr/local/src/trinityrnaseq-2.2.0/

    # and now cut the tree into clusters:
    % $TRINITY_HOME/Analysis/DifferentialExpression/define_clusters_by_cutting_tree.pl \
           --Ptree 60 -R diffExpr.P1e-3_C2.matrix.RData

This creates a directory containing the individual transcript clusters, including a pdf file that summarizes expression values for each cluster according to individual charts.  From within your browser, visit the new subdirectory "diffExpr.P1e-3_C2.matrix.RData.clusters_fixed_P_60" and view the file "my_cluster_plots.pdf".

<img src="https://raw.githubusercontent.com/wiki/trinityrnaseq/BernWorkshop2016/images/expression_clusters.part1.png" width=450 />

<img src="https://raw.githubusercontent.com/wiki/trinityrnaseq/BernWorkshop2016/images/expression_clusters.part2.png" width=225 />

## Navigating expression clusters in TrinotateWeb

Import these clusters of transcripts into the Trinotate database like so:

    %  /usr/local/src/Trinotate/util/transcript_expression/import_transcript_clusters.pl \
          --sqlite ../Trinotate/Trinotate.sqlite \
          --group_name DE_all_vs_all \
          --analysis_name diffExpr.P1e-3_C2.matrix.RData.clusters_fixed_P_60 diffExpr.P1e-3_C2.matrix.RData.clusters_fixed_P_60/*matrix


Now, if you revisit your TrinotateWeb portal, you should find an entry for this set of clusters having been loaded and available for inspection.

<img src="https://raw.githubusercontent.com/wiki/trinityrnaseq/BernWorkshop2016/images/trinotate_expression_cluster_interface.png" width=600 />

## GOseq to Compute Functional Enrichment of Gene Ontology Categories

The Trinotate report above contains Gene Ontology identifiers mapped to transcripts. These are derived from SWISSPROT records of matching proteins as well as assigned according to Pfam domain content.  The Gene Ontology structured classifications will allow us to explore whether we have statistically significant functional enrichment based on gene sets - such as for those genes that were identified to be differentially expressed.

While still in the edgeR_trans/ directory (verify this by 'pwd'), do the following.

Generate a listing of all GO identifiers assigned to each transcript like so:

    % /usr/local/src/Trinotate/util/extract_GO_assignments_from_Trinotate_xls.pl \
       --Trinotate_xls ../Trinotate/Trinotate.xls -T -I > Trinotate.xls.gene_ontology

>If you see warning messages 'cannot parse parent info', simply ignore them.

and take a look at the output file:

    % less Trinotate.xls.gene_ontology

.

    TRINITY_DN101_c0_g1_i1  GO:0003674,GO:0003824,GO:0005488,GO:0005506,GO:0005575,GO:0005759,GO:0005829,GO:0006810,GO:0006950,GO:0006979,GO:0008150,GO:0008941,GO:0009636,GO:0009987,GO:0015669,GO:0015671,GO:0016491,GO:0016661,GO:0016662,GO:0016705,GO:0016708,GO:0016966,GO:0019825,GO:0020037,GO:0031974,GO:0033554,GO:0034599,GO:0042221,GO:0043167,GO:0043169,GO:0043233,GO:0044422,GO:0044424,GO:0044429,GO:0044444,GO:0044446,GO:0044464,GO:0044699,GO:0044765,GO:0046872,GO:0046906,GO:0046914,GO:0050896,GO:0051179,GO:0051213,GO:0051234,GO:0051716,GO:0070013,GO:0070887,GO:0097159,GO:1901363,GO:1902578
    TRINITY_DN102_c0_g1_i1  GO:0002181,GO:0003674,GO:0003735,GO:0005198,GO:0005575,GO:0005840,GO:0006412,GO:0008150,GO:0008152,GO:0009058,GO:0009059,GO:0009987,GO:0015934,GO:0019538,GO:0022625,GO:0030529,GO:0032991,GO:0034645,GO:0043170,GO:0043226,GO:0043228,GO:0043229,GO:0043232,GO:0044237,GO:0044238,GO:0044249,GO:0044260,GO:0044267,GO:0044391,GO:0044422,GO:0044424,GO:0044444,GO:0044445,GO:0044446,GO:0044464,GO:0071704,GO:1901576
    TRINITY_DN103_c0_g1_i1  GO:0003674,GO:0003824,GO:0004130,GO:0004601,GO:0005488,GO:0005575,GO:0005759,GO:0005829,GO:0006950,GO:0006979,GO:0008150,GO:0016209,GO:0016491,GO:0016684,GO:0020037,GO:0031974,GO:0043167,GO:0043169,GO:0043233,GO:0044422,GO:0044424,GO:0044429,GO:0044444,GO:0044446,GO:0044464,GO:0046872,GO:0046906,GO:0050896,GO:0070013,GO:0097159,GO:1901363
    ...


Now that we have our list of transcript-to-GO assignment mappings, let's now explore functional enrichments of our DE transcripts.

We'll use the GOseq software to test for GO enrichment.  One of the key merits of GOseq is that it takes into account biases in transcript feature lengths according to functional categories (some functional categories have many long or short proteins, which biases their representation as detected in DE data).  Generate a file containing the lengths of each of our assembled transcripts like so:

    % $TRINITY_HOME/util/misc/fasta_seq_length.pl \
         ../Trinity.fasta > Trinity.seqLengths


Take a glance at the file we just generated:

    % less Trinity.seqLengths

.

    fasta_entry             length
    TRINITY_DN144_c0_g1_i1  199
    TRINITY_DN179_c0_g1_i1  169
    TRINITY_DN159_c0_g1_i1  524
    TRINITY_DN153_c0_g1_i1  182
    TRINITY_DN130_c0_g1_i1  254


Now, run GOseq on those transcripts that were defined as differentially expressed according to our earlier thresholds

    %  $TRINITY_HOME/Analysis/DifferentialExpression/analyze_diff_expr.pl \
          --matrix ../Trinity_trans.TMM.EXPR.matrix \
          --samples ../samples.txt \
          -P 1e-3 -C 2 \
          --examine_GO_enrichment \
          --GO_annots Trinotate.xls.gene_ontology --gene_lengths Trinity.seqLengths


See which files were just generated as a result:

    % ls -ltr

You should see GOseq.enriched and GOseq.depleted files for each of the sets of significantly upregulated transcripts.  If the set of upregulated transcripts is functionally enriched for certain Gene Ontology terms, they'll be reported in the .enriched file with significant enrichment FDR values.  If that same set of upregulated transcripts happens to be significantly depleted for certain functions, these functions will be identified in the corresponding .depleted file. 

In the [Linde et al. "Defining the transcriptomic landscape of Candida glabrata by RNA-Seq" paper](http://nar.oxfordjournals.org/content/43/3/1392.long) they mention "Within the GO category ‘heme binding’, 11 of 20 genes are DEGs (adjusted P-value = 6.19 × 10−3) indicating that C. glabrata cells reorder their iron homoeostasis in response to pH changes."  

>Examining the various comparisons generating the "*UP.subset.GOseq.enriched" files, do you find 'heme' to be a category enriched?  Is the 'heme' category up-regulated or down-regulated in the ph8 condition?

Also, in the paper they mention "During nitrosative stress ... One of the most significantly enriched molecular functions is ‘RNA polymerase III activity’ ... which indicates that fungal cells strongly and quickly adapt to the new environment."

>Did you observe similar findings?

## Epilogue

If you've gotten this far, hurray!!! Congratulations!!!  You've now experienced the full tour of Trinity and TrinotateWeb.  Visit our web documentation at <http://trinityrnaseq.github.io>, and join our Google group to become part of the ever-growing Trinity user community.



