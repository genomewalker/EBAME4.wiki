In this tutorial we will pick a random metagenome from [**MGnify**](https://www.ebi.ac.uk/metagenomics) and we will explore the functional fraction that has not been annotated.

-   [Refining the unknown](#refining-the-unknown)
-   [Exploring the non-annotated of the unannotated fraction](#exploring-the-non-annotated-of-the-unannotated-fraction)
-   [Exploring for remote homologies](#exploring-for-remote-homologies)
    -   [First unannotated sequence](#first-unannotated-sequence)
    -   [Second unannotated sequence](#second-unannotated-sequence)
    -   [Third unannotated sequence](#third-unannotated-sequence)
-   [Adding contextual data to the unknowns](#adding-contextual-data-to-the-unknowns)
-   [How to do it properly](#how-to-do-it-properly)

Let's go to [**MGnify**](https://www.ebi.ac.uk/metagenomics) and have a look at the study **[MGYS00002304](https://www.ebi.ac.uk/metagenomics/studies/MGYS00002304)** and the sample **[ERS614327](https://www.ebi.ac.uk/metagenomics/samples/ERS614327)**

> This projects explores the functional diversity and activity of rocky subseafloor microbial communities in hydrothermal vent systems. Samples were collected in 2013 from a number of low temperature diffuse fluid vents at Axial seamount, located in the northeast Pacific Ocean. Shotgun metagenomics and metatranscriptomics were performed on four diffuse vent samples. Previous work at this site determined the taxonomic structure and distribution of microbial communities in venting fluids, but the contribution and mechanisms of the different redox driven metabolisms and the impact these reactions have on vent chemical signatures have not been fully characterized. This study helps to determine the genetic potential and expression patterns of the largely uncharacterized subseafloor microbial community and shows how these patterns change across the complicated biogeochemical gradients of hydrothermal vent systems.
>
> **NOTE**: Here is the original publication \[[**link**](https://onlinelibrary.wiley.com/doi/abs/10.1111/1462-2920.14011)]

This sample was assembled and analysed with the **[MGnify pipeline](https://www.ebi.ac.uk/metagenomics/pipelines/4.1)** (4.1). Let's have  look at the **[functional fraction](https://www.ebi.ac.uk/metagenomics/analyses/MGYA00153302#functional)** of the MGnify pipeline:

In total the pipeline identified 207,375 CDS and was able to assign a function to 122,456. The MGnify pipeline did a good job assigning a function to a 59% of the predicted CDS. What ca we do with the remaining 40%, this is a quite chunk of sequences that in most of the cases will be discarded. Let's see what we can do with those uncharacterised sequences.

> Use the Appliance [**Marine Microbiome**](https://biosphere.france-bioinformatique.fr/catalogue/appliance/163/), and load the cloud flavour **ifb.m4.2xlarge** in ifb-core-cloud

We will create a new folder for the tutorial where we will run all the analyses:

```bash
$ cd ~/data/mydatalocal
$ mkdir EBAME4_unknowns
$ cd EBAME4_unknowns
```

Time to get the [**ORFs**](https://www.ebi.ac.uk/metagenomics/analyses/MGYA00153302#download) that couldn't be annotated by MGnify

```bash
$ wget https://www.ebi.ac.uk/metagenomics/api/v1/analyses/MGYA00153302/file/OCRB01_FASTA_CDS_unannotated.faa.gz
```

We will retrieve the [**consensus**](https://en.wikipedia.org/wiki/Consensus_sequence) sequences of the approach we showed during the lectures to tackle the unknown:

```bash
$ wget http://ebame4.metagenomics.eu/data/cluster_consensus.fasta.gz
```

## Refining the unknown

MMseqs2 needs to convert the amino acid FASTA file to their DB format \[[**+info**](https://github.com/soedinglab/MMseqs2/wiki#mmseqs2-database-format)]

```bash
$ mmseqs createdb OCRB01_FASTA_CDS_unannotated.faa.gz OCRB01_FASTA_CDS_unannotated_db
$ mmseqs createdb cluster_consensus.fasta.gz cluster_cons_db
```

Once the database is created, we will perform an iterative search, similar to a PSI-BLAST search using MMseqs2 with two iterations and an e-value cutoff of 1e-05:

```bash
$ mmseqs search OCRB01_FASTA_CDS_unannotated_db cluster_cons_db results_db tmp -e 1e-05 --num-iterations 2
```

> This would take around 8 minutes  
> **NOTE:** In a real-world example we would use a more stringent threshold to assign a hit. We would use a combination of coverage and bitscore/e-value. The bitscore per column is a good alternative to evaluate the homology observed

Let's see how many hits we get:

```bash
$ wc -l results_db
1291571
```

MMseqs2 has a way to identify the best hit using an iteration within different sensitivity levels \[[**+info**](https://github.com/soedinglab/MMseqs2/wiki#how-to-find-the-best-hit-the-fastest-way)]. This takes a little longer and for the sake of time we will take a shortcut and get the first hit (ordered by e-value and bit score):

```bash
$ mmseqs filterdb results_db firsthits_db --extract-lines 1
```

> **DISCLAIMER: NOT A GOOD PRACTICE**

Next step is to export the results in a BLAST-like tabular format with **[convertalis](https://github.com/soedinglab/MMseqs2/wiki#alignment-format)**:

```bash
$ mmseqs convertalis OCRB01_FASTA_CDS_unannotated_db cluster_cons_db firsthits_db firsthits.tsv --format-mode 2
$ head firsthits.tsv
ENA-OCRB01100001-OCRB01100001.1-metagenome-genome-assembly--contig:-NODE-100001-length-262-cov-1.21739_1        4804894;gu;gu_c_166;gu_sc_1      0.471   53      28      0       5       57      38      90      8.96E-07        49      65      104
ENA-OCRB01100144-OCRB01100144.1-metagenome-genome-assembly--contig:-NODE-100144-length-262-cov-1.02415_1        8740046;k;PHP;NA 0.434   99      40      2       4       86      178     276     1.76E-18        84      87      463
ENA-OCRB01100336-OCRB01100336.1-metagenome-genome-assembly--contig:-NODE-100336-length-262-cov-1.01932_1        30495245;kwp;kwp_c_286682;kwp_sc_1       0.470   85      45      0       1       85      16      100     5.07E-16        77      86       144
ENA-OCRB01100407-OCRB01100407.1-metagenome-genome-assembly--contig:-NODE-100407-length-262-cov-0.990338_1       29966279;kwp;kwp_c_147210;kwp_sc_1       0.528   53      23      1       2       52      274     326     3.52E-12        64      52       340
ENA-OCRB01100549-OCRB01100549.1-metagenome-genome-assembly--contig:-NODE-100549-length-262-cov-0.917874_1       9906884;gu;gu_c_111879;gu_sc_1   0.666   30      10      0       1       30      2       31      2.55E-06        46      30      78
ENA-OCRB01112510-OCRB01112510.1-metagenome-genome-assembly--contig:-NODE-112510-length-251-cov-1.56633_1        5093387;gu;gu_c_604;gu_sc_1      0.815   65      5       1       2       59      13      77      2.60E-20        87      59      169
ENA-OCRB01112675-OCRB01112675.1-metagenome-genome-assembly--contig:-NODE-112675-length-251-cov-1.25_1   67404;gu;gu_c_42885;gu_sc_1      0.784   88      14      1       1       83      238     325     5.27E-37        137     83      396
ENA-OCRB01112892-OCRB01112892.1-metagenome-genome-assembly--contig:-NODE-112892-length-251-cov-1.08163_1        6599762;kwp;kwp_c_196728;kwp_sc_1        0.465   88      42      2       1       83      392     479     1.70E-16        78      83       520
ENA-OCRB01112961-OCRB01112961.1-metagenome-genome-assembly--contig:-NODE-112961-length-251-cov-1.08163_1        21017928;kwp;kwp_c_2675;kwp_sc_1 0.576   78      33      0       1       78      22      99      1.48E-22        95      83      185
ENA-OCRB01113171-OCRB01113171.1-metagenome-genome-assembly--contig:-NODE-113171-length-251-cov-1_1      24038371;k;DHH;N0.769    78      18      0       3       80      252     329     1.33E-32        124     83      367
```

Let's count how many unannotated ORFs have a hit to our database:

```bash
$ wc -l firsthits.tsv
39376 firsthits.tsv
```

As you can see 46% (39,376) of the ORFs that couldn't be annotated (84,919) have a hit in our database. Let's see the distribution between the different categories:

```bash
$ cut -f2 -d ';' firsthits.tsv | sort | uniq -c
  669 eu
14851 gu
12394 k
11462 kwp
```

Let's extract the clusters that had a match:

```bash
$ awk '!seen[$2]++{gsub(";","\t",$2); print $2}' firsthits.tsv  > matching_clusters.tsv
$ wc -l matching_clusters.tsv
31833 matching_clusters.tsv
```

We will use this file to explore the environmental context of these clusters (specifically GUs and EUs) in R, but first, let's see what is in the ORFs we were not able to assign in one of our clusters.

## Exploring the non-annotated of the unannotated fraction

We still have 54% of the unannotated ORFs that didn't have a hit in our DB, let's have a look at what's going on...

First we are going to get the sequences that didn't have a hit:

```bash
$ awk '$3==1 {print $1}' results_db.index >  noHitSeqList
$ wc -l  noHitSeqList
45543 noHitSeqList
```

In total we have 45,543 ORFs without a hit, let's create a database that only contains these ORFs with the **createsubdb** command and a little bit of bash magic:

```bash
$ mmseqs createsubdb noHitSeqList OCRB01_FASTA_CDS_unannotated_db test_noHit
```

Now that we have our _subdb_ we can cascade cluster it at 30% and explore the newly created clusters

```bash
$ mmseqs cluster test_noHit test_noHit_clu tmp -c 0.8 --cov-mode 0 --min-seq-id 0.3 -s 5
```
First we will export the cluster results:
```
$ mmseqs createtsv test_noHit test_noHit test_noHit_clu test_noHit_clu.tsv
```

> This is would the step where you would update our clusters with the new sequences using **[clusterupdate](https://github.com/soedinglab/MMseqs2/wiki#updating-a-database-clustering-using-mmseqs-clusterupdate)** and running our curation/annotation workflow

Let's see how many clusters we have and the size:

```bash
$ cut -f1 test_noHit_clu.tsv | sort | uniq -c | awk '{print $2"\t"$1}' > test_noHit_clu.sizes
$ wc -l test_noHit_clu.sizes
44266 test_noHit_clu.sizes
```

Wow, after clustering down to 30% of similarity we still have **44,266** clusters... Let's check the cluster size distribution:

```bash
$ cut -f2 test_noHit_clu.sizes | sort -n | uniq -c
  43338 1
    778 2
    100 3
     23 4
      8 5
      4 6
      1 7
      2 8
      2 9
      1 10
      1 13
      1 18
      1 44
      1 67
```

As you can see most of the clusters we were not able to annotate using our database are **singletons**. As we are only analyzing one sample (and we don't have any abundance information) is difficult to assess if they are real or just artifacts (we can look at the protein disorder, amino acid distribution).

The next step is to dig into the clusters we were not able to find any homology with the profile search.

We will create consensus sequences and representative sequences for each cluster.

```bash
$ mmseqs result2profile test_noHit test_noHit test_noHit_clu test_noHit_profiles
$ mmseqs profile2consensus test_noHit_profiles test_noHit_profile_consensus
$ mmseqs result2flat test_noHit test_noHit test_noHit_profile_consensus test_noHit_cons.fasta

$ mmseqs result2repseq test_noHit test_noHit_clu test_noHit_clu_rep
$ mmseqs result2flat test_noHit test_noHit test_noHit_clu_rep test_noHit_rep.fasta
```

> In this case, we will use the representative sequences because the clusters are very tiny. In a real-world example with multiple samples and larger clusters one would prefer to use the consensus sequences

## Exploring for remote homologies

In order to dig deeper on those ORFs that we cannot annotate we will use [**JackHMMER**](https://bmcbioinformatics.biomedcentral.com/articles/10.1186/1471-2105-11-431) and [**HHBLITS**](https://www.nature.com/articles/nmeth.1818) to look for remote homologies. Although both methods are slightly different

> Rob Finn has a very nice blog post explaining the utility of Jackhmmer on **[Cryptogenomicon](https://cryptogenomicon.org/2012/04/16/interactive-iterative-searches-using-jackhmmer/)**

First we will identify some ORF clusters that have a certain size in contigs with a length larger than 300bp:

```bash
$ awk '$2>=4{split($1,a,"-"); if (a[12] >= 300){print $0}}' test_noHit_clu.sizes | sort -k2,2rn

ENA-OCRB01017322-OCRB01017322.1-metagenome-genome-assembly--contig:-NODE-17322-length-513-cov-3.52402_1 9
ENA-OCRB01012573-OCRB01012573.1-metagenome-genome-assembly--contig:-NODE-12573-length-594-cov-2.09833_1 7
ENA-OCRB01014802-OCRB01014802.1-metagenome-genome-assembly--contig:-NODE-14802-length-552-cov-0.995976_2        6
ENA-OCRB01046301-OCRB01046301.1-metagenome-genome-assembly--contig:-NODE-46301-length-338-cov-12.371_1  6
ENA-OCRB01004241-OCRB01004241.1-metagenome-genome-assembly--contig:-NODE-4241-length-973-cov-9.49782_1  5
ENA-OCRB01026078-OCRB01026078.1-metagenome-genome-assembly--contig:-NODE-26078-length-428-cov-5.05094_1 5
ENA-OCRB01000053-OCRB01000053.1-metagenome-genome-assembly--contig:-NODE-53-length-7735-cov-64.9694_2   4
ENA-OCRB01000391-OCRB01000391.1-metagenome-genome-assembly--contig:-NODE-391-length-2423-cov-12.8792_1  4
ENA-OCRB01001758-OCRB01001758.1-metagenome-genome-assembly--contig:-NODE-1758-length-1405-cov-1.67407_2 4
ENA-OCRB01003706-OCRB01003706.1-metagenome-genome-assembly--contig:-NODE-3706-length-1031-cov-6.43648_2 4
ENA-OCRB01006694-OCRB01006694.1-metagenome-genome-assembly--contig:-NODE-6694-length-795-cov-1.73919_2  4
ENA-OCRB01009106-OCRB01009106.1-metagenome-genome-assembly--contig:-NODE-9106-length-688-cov-1.57504_2  4
ENA-OCRB01022547-OCRB01022547.1-metagenome-genome-assembly--contig:-NODE-22547-length-456-cov-2.61845_1 4
ENA-OCRB01030937-OCRB01030937.1-metagenome-genome-assembly--contig:-NODE-30937-length-399-cov-1.4564_1  4
ENA-OCRB01036439-OCRB01036439.1-metagenome-genome-assembly--contig:-NODE-36439-length-373-cov-1.94969_1 4
ENA-OCRB01046983-OCRB01046983.1-metagenome-genome-assembly--contig:-NODE-46983-length-336-cov-27.8221_1 4
ENA-OCRB01050814-OCRB01050814.1-metagenome-genome-assembly--contig:-NODE-50814-length-326-cov-1.18819_1 4
ENA-OCRB01053066-OCRB01053066.1-metagenome-genome-assembly--contig:-NODE-53066-length-320-cov-6.59623_1 4
```

We will select a few of the sequences to explore the limitations of our database and approach. The main limiting factor is the coverage that we have in terms of different environments, if you remember, this metagenome comes from **hydrothermal vent systems**.

```
$ grep -A1 -w -f <(awk '$2>=4{split($1,a,"-"); if (a[12] >= 300){print $0}}' test_noHit_clu.sizes | sort -k2,2rn | cut -f1) test_noHit_rep.fasta

>ENA-OCRB01030937-OCRB01030937.1-metagenome-genome-assembly--contig:-NODE-30937-length-399-cov-1.4564_1
QSLIKVTKTLTSPITGEVTITEQYLMANFKTTAREFHQKILQHWRVETYHYHLDMLTEEDNHIAYKEPFSIAILRSFTVNLYQLFLNANKDKKVLPTGKTIMADIKRACHYRDDFSAELFEIEYAS
--
>ENA-OCRB01009106-OCRB01009106.1-metagenome-genome-assembly--contig:-NODE-9106-length-688-cov-1.57504_2
MYSVKVEKECGCFKRSGMKVQQSFNNKEEALIEAKEMAEEMNEAFCKKHNFNVAENGNEMLIQVTANKQ
--
>ENA-OCRB01036439-OCRB01036439.1-metagenome-genome-assembly--contig:-NODE-36439-length-373-cov-1.94969_1
RYDRKELEHDLQQGVGYWITQITESEATLKMPVGSVAGFDPFSIPVAPPAEGGSTRWNMLGHPLEASVKFSDYRIKTSSGGCIGQGCDPTKAEEETVLHNEIWRYKDGVYQKVFGDTLLSPWDG
--
>ENA-OCRB01026078-OCRB01026078.1-metagenome-genome-assembly--contig:-NODE-26078-length-428-cov-5.05094_1
GVKRQGELTKYLIKNQLIESSISIDKAVDLLNTVTRDRDRHKVINELTKGNRLPKMSTAKQVTDLLHTQGEQKWYQSEYLGAIRALVAKDLIPNNLTTDEVLSIVHSLSDYELRGEFPKNWRENAIRSLINAKNPVIKTPIN
--
>ENA-OCRB01046983-OCRB01046983.1-metagenome-genome-assembly--contig:-NODE-46983-length-336-cov-27.8221_1
LEGMMVDFDEIDTESGYGFIFMNPNDPSYEPPEESEAPSKS
--
>ENA-OCRB01050814-OCRB01050814.1-metagenome-genome-assembly--contig:-NODE-50814-length-326-cov-1.18819_1
MMLTHFLNNTLMELKNIIKLTNDDIYDIKHAQHEAQFERSATKVECITKFEHNKSILD
--
>ENA-OCRB01022547-OCRB01022547.1-metagenome-genome-assembly--contig:-NODE-22547-length-456-cov-2.61845_1
MADSLILLPDIAIDQFLPIFVESTLVLVFGVGYAAVITLAKMGYLSKKWIPVGYLFWALQTYFLYDFAMLIQSNNFTLKVLMVTMVAYLFIPHLYFH
--
>ENA-OCRB01046301-OCRB01046301.1-metagenome-genome-assembly--contig:-NODE-46301-length-338-cov-12.371_1
MNNFASKYAAFVVANRKVILALMAAFTLFMGYFVQFLDIRNDPDTLLPESNRYVATNAYGEQKFGFGNIMVV
--
>ENA-OCRB01006694-OCRB01006694.1-metagenome-genome-assembly--contig:-NODE-6694-length-795-cov-1.73919_2
MKYCKNFYQIKSNSEIFERLKAEREKVGYYNLPYQETAEIKDYAKS
--
>ENA-OCRB01004241-OCRB01004241.1-metagenome-genome-assembly--contig:-NODE-4241-length-973-cov-9.49782_1
TYASDIDLKIVGKAGATSATVDLEFLTTGEGTATVVDASDTNAVSVTTVGSNSNFVKNAYISTNIAGANIKVGDWYGSDSLLGNGTNDNTEGLSVDYTMSGVKVQYEAQGASDSVTVSGTVGGVAISHEIFDDSTDTKFSGSAAGVAITYRKMDNDTDSKDASSLEVSTAVSGVTVSYAKVDRNAAGNSDAFFGEFAGDTKFTDATGFALSTSVAGNKVTFKSLDIDNVDTNKVIVSRPLAGGTFEATFADKDGAASSVDLELKVSF
--
>ENA-OCRB01000053-OCRB01000053.1-metagenome-genome-assembly--contig:-NODE-53-length-7735-cov-64.9694_2
MKTLVQAVAIATVVAATSASAFFGNNNNGWGGNNSNWGPFNGGNNMGPFGGGSNMGPFNGGSNAGPFSGGNNFGPFGGGSNMGPMNGAQNWGPFQGGNNWMNNTDFGLKFDTKNSTDTNASGAADGSASGTGDANASGTADAYAKGVADATAKGQADAYAKGYADAMASATGSNAPAAAK
--
>ENA-OCRB01053066-OCRB01053066.1-metagenome-genome-assembly--contig:-NODE-53066-length-320-cov-6.59623_1
MNNFASKYAAFVVANRKVILALMAAFTLFMGY
--
>ENA-OCRB01003706-OCRB01003706.1-metagenome-genome-assembly--contig:-NODE-3706-length-1031-cov-6.43648_2
MFEPFTDVVPSFFGWLNQGPMTLTIFLHTVIVLPMFWIYKQEKARLESEA
--
>ENA-OCRB01001758-OCRB01001758.1-metagenome-genome-assembly--contig:-NODE-1758-length-1405-cov-1.67407_2
NFSPVTNIGEASGINYTDLDIASLTNVQSSGVSL
--
>ENA-OCRB01014802-OCRB01014802.1-metagenome-genome-assembly--contig:-NODE-14802-length-552-cov-0.995976_2
PIATYIGEFDHYTHTSSLEVGEINPDIKDAKNLICCFGKVLPKPEILAVRPRAIGVAEMENSFVVSFLEAPNPDANAAMEKWAKGIVS
--
>ENA-OCRB01012573-OCRB01012573.1-metagenome-genome-assembly--contig:-NODE-12573-length-594-cov-2.09833_1
MPLYKYLLSSLLFLTSSVVFAAGYSLPNNQWRIISLPANPGASNTVEAIFGNEPLKPQQYKTHWIIYTYHPESKGYDAPLELNSTLKQG
--
>ENA-OCRB01000391-OCRB01000391.1-metagenome-genome-assembly--contig:-NODE-391-length-2423-cov-12.8792_1
MTDQINKTRTLFAVFIMVLLMIATRGHTN
--
>ENA-OCRB01017322-OCRB01017322.1-metagenome-genome-assembly--contig:-NODE-17322-length-513-cov-3.52402_1
TMSKLMIKDLNEAQSMDHAAMSAVRGGLTVGAMTFAADQSQTIGGPGSANVGNTTAVNAATFAPSTSLTEVSPISYTEMDMATLTNVANTGVSFA
```

Let's take a look at a few of the unannotated ORFs. Here are the parameters to use in HHblits and Jackhmmer:

-   **HHblits** will run with 3 iterations and using the [**Uniclust**](https://uniclust.mmseqs.com/) database
-   **Jackhmmer** will run with 3 iterations and using the [**UniprotKB**](https://www.uniprot.org/help/uniprotkb) database

A reminder from the HHblits manual for understanding the results and select the potential remote hits:

> Check probability and E-value: HHsearch and HHblits can detect homologous relationships far beyond the twilight zone, i.e., below 20% sequence identity. Sequence identity is therefore not an appropriate measure of relatedness anymore. The estimated probability of the template to be (at least partly) homologous to your query sequence is the most important criterion to decide whether a template HMM is actually homologous or just a high-scoring chance hit. When it is larger than 95%, say, the homology is nearly certain. Roughly speaking, one should give a hit serious consideration (i.e., check the other points in this list) whenever (1) the hit has > 50% probability, or (2) it has > 30% probability and is among the top three hits. The E-value is an alternative measure of statistical significance. It tells you how many chances hits with a score better than this would be expected if the database contained only hits unrelated to the query. At E-values below one, matches start to get marginally significant. Contrary to the probability, when calculating the E-value HHsearch and HHblits do not take into account the secondary structure similarity. Therefore, the probability is a more sensitive measure than the E-value.

Any interesting findings?

## Adding contextual data to the unknowns

For this part, we will use the contextual data and taxonomy to get some context of the clusters we have a hit.

For this part we will use the code found here: \[[**R code**](https://raw.githubusercontent.com/genomewalker/EBAME4/master/r_tutorial/ebame4_r_tutorial.R)]\[[**Notebook**](https://htmlpreview.github.io/?https://raw.githubusercontent.com/genomewalker/EBAME4/master/r_tutorial/ebame4_r_tutorial.html)]

## How to do it properly

This is an example of how you would start a search using a single sequence and you would create a profile to increase the sensitivity of the search.

First we build the profiles searching against our collection of sequences:

```bash
$ mmseqs createdb cluster_consensus.fasta.gz cluster_cons_db
$ mmseqs search  cluster_cons_db cluster_cons_db cluster_cons_db_aln tmp -e 1e-05 --num-iterations 3
```

The next command will take the results file and build profiles for each of our queries:

```bash
$ mmseqs result2profile  cluster_cons_db cluster_cons_db cluster_cons_db_aln cluster_cons_db_prof
```

Then we will search the profiles against the unannotated ORFs:

```bash
$ mmseqs search  cluster_cons_db_prof OCRB01_FASTA_CDS_unannotated_db OCRB01_FASTA_CDS_unannotated_db_aln tmp -e 1e-05 --num-iterations 2 --max-seqs 10000
$ mmseqs swapresult  cluster_cons_db_prof OCRB01_FASTA_CDS_unannotated_db OCRB01_FASTA_CDS_unannotated_db_aln OCRB01_FASTA_CDS_unannotated_db_aln_swaped -e 1e-05
```

> These are suggestions of Martin Steinegger
