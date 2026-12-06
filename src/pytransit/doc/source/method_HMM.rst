.. _HMM:

HMM
===

The HMM method can be used to determine the essentiality of the entire genome, as opposed to gene-level analysis of the other methods. It is capable of identifying regions that have unusually high or unusually low read counts (i.e. growth advantage or growth defect regions), in addition to the more common categories of essential and non-essential.

.. NOTE::
   Intended only for **Himar1** datasets.

|

How does it work?
-----------------

| For a formal description of how this method works, see our paper [DeJesus2013HMM]_:
|
|  DeJesus, M.A., Ioerger, T.R. `A Hidden Markov Model for identifying essential and growth-defect regions in bacterial genomes from transposon insertion sequencing data. <http://www.ncbi.nlm.nih.gov/pubmed/24103077>`_ *BMC Bioinformatics.* 2013. 14:303

|


Usage
-----

::


  > python3 transit.py hmm <comma-separated .wig files> <annotation .prot_table or GFF3> <output_BASE_filename>
        (will create 2 output files: BASE.sites.txt and BASE.genes.txt)

        Optional Arguments:
            -r <string>     :=  How to handle replicates. Sum, Mean. Default: -r Mean
            -l              :=  Perform LOESS Correction; Helps remove possible genomic position bias. Default: Off.
            -iN <float>     :=  Ignore TAs occuring at given percentage (as integer) of the N terminus. Default: -iN 0
            -iC <float>     :=  Ignore TAs occuring at given percentage (as integer) of the C terminus. Default: -iC 0


Parameters
----------

The HMM method automatically estimates the necessary statistical
parameters from the datasets. You can change how the method handles
replicate datasets:

-  **Replicates:** Determines how the HMM deals with replicate datasets
   by either averaging the read-counts or summing read counts across
   datasets. For regular datasets (i.e. mean-read count > 100) the
   recommended setting is to average read-counts together. For sparse
   datasets, it summing read-counts may produce more accurate results.

|

Output and Diagnostics
----------------------

| The HMM method outputs two files. The first file (**BASE.sites.txt**) provides the most
  likely assignment of states for all the TA sites in the genome. Sites
  can belong to one of the following states: "E" (Essential), "GD"
  (Growth-Defect), "NE" (Non-Essential), or "GA" (Growth-Advantage). In
  addition, the output includes the probability of the particular site
  belonging to the given state. The columns of this file are defined as
  follows:

+------------+-----------------------------------------------------------------------------------------------------+
| Column #   | Column Definition                                                                                   |
+============+=====================================================================================================+
| 1          | Coordinate of TA site                                                                               |
+------------+-----------------------------------------------------------------------------------------------------+
| 2          | Observed Read Counts                                                                                |
+------------+-----------------------------------------------------------------------------------------------------+
| 3          | Probability for ES state                                                                            |
+------------+-----------------------------------------------------------------------------------------------------+
| 4          | Probability for GD state                                                                            |
+------------+-----------------------------------------------------------------------------------------------------+
| 5          | Probability for NE state                                                                            |
+------------+-----------------------------------------------------------------------------------------------------+
| 6          | Probability for GA state                                                                            |
+------------+-----------------------------------------------------------------------------------------------------+
| 7          | State Classification (ES = Essential, GD = Growth Defect, NE = Non-Essential, GA = Growth-Defect)   |
+------------+-----------------------------------------------------------------------------------------------------+
| 8          | Gene(s) that share(s) the TA site.                                                                  |
+------------+-----------------------------------------------------------------------------------------------------+

|
|  The second file (**BASE.genes.txt**) provides a gene-level classification for all the
  genes in the genome. Genes are classified as "E" (Essential), "GD"
  (Growth-Defect), "NE" (Non-Essential), or "GA" (Growth-Advantage)
  depending on the number of sites within the gene that belong to those
  states.

+-------------------+-----------------------------------------------------------------------------------------------------+
| Column Header     | Column Definition                                                                                   |
+===================+=====================================================================================================+
| Orf               | Gene ID                                                                                             |
+-------------------+-----------------------------------------------------------------------------------------------------+
| Name              | Gene Name                                                                                           |
+-------------------+-----------------------------------------------------------------------------------------------------+
| Desc              | Gene Description                                                                                    |
+-------------------+-----------------------------------------------------------------------------------------------------+
| N                 | Number of TA sites                                                                                  |
+-------------------+-----------------------------------------------------------------------------------------------------+
| n0                | Number of sites labeled ES (Essential)                                                              |
+-------------------+-----------------------------------------------------------------------------------------------------+
| n1                | Number of sites labeled GD (Growth-Defect)                                                          |
+-------------------+-----------------------------------------------------------------------------------------------------+
| n2                | Number of sites labeled NE (Non-Essential)                                                          |
+-------------------+-----------------------------------------------------------------------------------------------------+
| n3                | Number of sites labeled GA (Growth-Advantage)                                                       |
+-------------------+-----------------------------------------------------------------------------------------------------+
| Avg. Insertions   | Mean insertion rate within the gene                                                                 |
+-------------------+-----------------------------------------------------------------------------------------------------+
| Avg. Reads        | Mean read count within the gene                                                                     |
+-------------------+-----------------------------------------------------------------------------------------------------+
| State Call        | State Classification (ES = Essential, GD = Growth Defect, NE = Non-Essential, GA = Growth-Defect)   |
+-------------------+-----------------------------------------------------------------------------------------------------+

|
|  Note: Libraries that are too sparse (e.g. < 30%) or which contain
  very low read-counts may be problematic for the HMM method, causing it
  to label too many Growth-Defect genes.

|

Run-time
--------

| The HMM method takes less than 10 minutes to complete. The parameters
  of the method should not affect the running-time.

|

HMM Confidence Scores (updated Dec 2026, now based on LDA)
---------------------

One of the difficulties in assessing the certainties of the HMM calls
is that, while the formal state probabilities are calculated at
individual TA sites, the essentiality calls at the gene level are made
by taking a vote (the most frequent state among its TA sites), and
this does not lend itself to such formal certainty quantification.
However, we developed a novel
approach to evaluating the confidence of the HMM calls for genes.  
We have sometimes noticed that short genes are
susceptible to being influenced by the essentiality of an adjacent
region, which is evident by examining the insertion statistics
(saturation in gene, or percent of TA sites with insertion, and 
mean insertion count at those sites).  For
example, consider a hypothetical gene with just 2 TA sites that is
labeled as ES by the HMM but has insertions at both sites.  It might
be explained by proximity to a large essential gene or region, due to
the “smoothing” the HMM does across the sequence of TA sites.  Thus we
can sometimes recognize inaccurate calls by the HMM if the insertion
statistics of a gene are not consistent with the call
(i.e. a gene labeled as NE that has no insertions, or conversely,
a gene labeled ES that has many insertion).

In our paper on the HMM in Transit `(DeJesus et al, 2013)
<https://pubmed.ncbi.nlm.nih.gov/24103077/>`_, we showed a plot of
random samples from the joint posterior distribution of local
saturation and mean insertion counts (at non-zero sites) for the 4
essentiality states, which nicely demonstrates that that ES genes have
near-0 saturation and low counts at non-zero sites, NE genes have high
saturation and counts, GD genes fall in between, and GA genes are
almost fully saturated with excessively high counts.

.. image:: https://cdn.ncbi.nlm.nih.gov/pmc/blobs/90f7/3854130/17d94d72dbaf/1471-2105-14-303-5.jpg
   :width: 400
   :align: center

The mean count for
essential (ES) genes usually around 0, typically around 5-10 for
growth-defect (GD) genes, around 100 for non-essential (NE) genes, and
>300 for growth-advantaged (GA) genes (assuming TTR normalization, by
default).  There is a similar distribution for Saturation, where it
increases (on average) from ES to GD to NE to GA genes.

.. image:: _images/HMM_1D_distributions.png
   :width: 400
   :align: center

We can use these statistical trends to identify genes mis-labelled by
the HMM.  Previously (in our initial implementation of HMM_conf.py in
2023), we fit Gaussian distributions to each of the 4 essentiality
classes, and then used these to determine the class with the highest
probability for each gene based on its NZmean and Saturation.  In
2026, we switched to a new approach using **Linear Discriminant Analysis**
(LDA).  In this approach, we calculate the optimal class boundary (2D
hyperplane) for each pairwise comparison, ES-vs-GD, GD-vs-NE, NE-vs-GA
(based on the mean vectors and covariance matrices of each).  Then we
run the 3 pairwise tests on each gene and infer the most likely class
from the results (ES, GD, NE, or GA).  (This exploits the
sequentiality of the states.  For example, if the results of the 3
tests are >>>, i.e. p(ES)>p(GD), p(GD)>p(NE), p(NE)>p(GA), then the
gene is called ES; if they are <>>, it is called GD; if they are <<>,
it is called NE; and <<< implies GA.) In the output of HMM_conf.LDA.py,
this is referred to as 'call2'.  (In a few cases, the pairwise LDA
tests could be ambiguous, and so a few genes might have 'ambiguous' as
call2.)  Then genes for which the HMM call and the LDA call differ are
marked as inconsistent ('match?'=0).

The inconsistent genes identified require some interpretation, as there 
are several possible causes.  The most common situation
is where a gene is mis-labelled by the HMM because it is influenced
by the surrounding genes.  For example, if there is a small 
essential gene, say with 6 TA sites and no insertions in any of them,
but it embedded is in a larger locus domainated by non-essential genes, then
the HMM might label the essential as NE, because of how HMMs 
do local smoothing of posterior probability of states.  Small genes
(with <5 TA sites) are especially susceptible to this effect,
and many of the inconsistent genes identified by HMM_conf.LDA.py are
small genes.  (Genes with 1 TA site are an extreme case, for which it 
essentiality has high uncertainty based on any method.)
But there are other cases where genes might be mis-labelled
that are on the border between two states, or have divergent statistics,
such as high NZmean but low Saturation (like a gene with insertions
at only 1 TA site in the N- or C-terminus of an otherwise empty gene.)
The point of the LDA analysis is to generate a second call 
for each gene based on the essentiality state with which it is most consistent,
based on its insertion statistics.

To facilitate interpretation, we are including an R script (**HMM_conf_plots.R**,
described below) which can be used to generate some plots to visualize the
statistical distributions and essentality calls for the genes.  To illustrate,
the plots below show figures generated from HMM_conf analysis by the R script.

.. image:: _images/HMM_conf_fig1.png
   :width: 600
   :align: center

.. image:: _images/HMM_conf_fig2.png
   :width: 600
   :align: center

**Panel (a)** shows the distribution of genes on the 2 axes of: NZmean and
Saturation.  **Panel (b)** re-plots the data on log scale (log10(NZmean)
versus logit(Sat)=log(Sat/(1-Sat)), where '0' means 50% saturation) to make it
easier to see.  **Panel (c)** shows the original calls by the HMM, colored by
essentiality state (ES=red, GD=green, NE=blue, GA=orange).  Notice that there
is are clear trends toward increases in both NZmean and Sat, going in order
ES->GD->NE->ES.  However, there is also substantial overlap.  **Panel (d)**
shows the genes re-colored by the calls made by the LDA.  It has clearly
separated the genes into discrete regions (based on discriminant hyperplanes
derived between each successive pair of states).  Note that the black dots
represent genes with 'ambiguous' calls, where the results of LDA tests were
themselves inconsistent and did not indicate a clearly preferred state (These
happen to be a few genes with the highest NZmeans, but lower Saturation.)  It
is also notable that low Saturation drives the ES category (red), even though
some of these genes have moderately high insertion counts (NZmean).  These
could be genes with insertions at 1 or 2 TA sites in the N- or C-terminus, but
otherwise devoid of insertions at other sites.  **Panel (e)** repeats Panel (d)
adjacent to Panel (f) for convenience.  Finally, **Panel (f)** shows the genes
with 'inconsistent' calls.  These are indicated by 'X's that are colored by
their HMM call, but are located in other regions of the plot. In this dataset,
the majority of the mistakes are genes originally labelled as NE (blue X's,
but actually have insertions statistics placing them in the adjacent
categories, GD or GA.  There are also quite a few GD genes (green X's) that
probably should have been called Essential (based on low Sat) or Non-esential
(based on higher Sat).

This data was generated from running the HMM on 6 TnSeq samples from growing
Mtb H37Rv in-vitro on 7H10 medium (by Clare Smith in the Sassetti lab)
(the data is published in this paper: `(Subramaniam et al, 2019) <https://pmc.ncbi.nlm.nih.gov/articles/PMC6873424/>`_. 
After running the HMM in Transit on the data, we ran HMM_conf.LDA.py and then
HMM_conf_plots.R as follow:

::

  > python3 ../../transit/src/HMM_conf.LDA.py HMM_BL6.genes.txt > HMM_BL6.genes.conf.txt

  > Rscript ../../transit/src/HMM_conf_plots.R HMM_BL6.genes.conf.txt

The latter script generated Rplots.pdf with the 6 plots in it.
The former script outputs the following statistics for this dataset:

::

  state meanNZmean stdNZmean medNZmean iqrstdNZmean meanSat stdSat medSat iqrstdSat
  ES	58.7	121.91	1.5	43.74	0.059	0.077	0.038	0.067
  GD	30.4	54.91	11.3	15.76	0.279	0.206	0.25	0.236
  NE	186.5	129.76	164.2	119.26	0.764	0.2	0.8	0.173
  GA	486.8	392.78	422.4	127.76	0.901	0.092	0.9	0.106

  Confusion matrix:
  	ES	GD	NE	GA	ambig
  ES	580	46	0	0	11
  GD	62	109	16	0	0
  NE	58	294	1921	835	12
  GA	0	0	12	56	1
  genes with matching calls: 2666, inconsistent calls: 1347

One can see that the *median* NZmean and *median* Sat both increase for states in
the order ES->GD->NE->GA. There were 1347 genes with inconsistent calls.
The confusion matrix is especially helpful in interpreting the discrepancies
(with HMM calls as rows and LDA calls as columns).
In this case, the majority of inconsistencies come from genes
originally labelled NE but which are more consistent with GD or GA.


In genomes with thousands of genes, it is not uncommon for there to be a
few hundred genes with inconsistent calls between the HMM and LDA, depending on the
saturation of the input dataset (.wig file); less-saturated datasets
tend to have more low-confidence genes.

Limitations: It is important to note that this LDA method requires at
least some (at least 3?) genes in each of the 4 main essentiality categories
(ES, GD, NE, GA), in order to extract the mean and covariances of each
state.  Do not expect this method to work for datasets where there are
no genes labelled as GA by the HMM, for example.

We implemented this procedure as a stand-alone **post-processing script**
(called '**HMM_conf.LDA.py**' in the Transit src/ directory) which, 
when run on HMM output files,
calculates a second call for each gene based on the LDA,
and appends this information as extra columns to the HMM output file.

::

  usage: python3 HMM_conf.LDA.py <HMM_genes output file>
         Rscript HMM_conf_plot.R <HMM_conf output file>

  example: 

  > python transit/src/HMM_conf.LDA.py HMM_BL6_genes.txt > HMM_BL6_genes.conf.txt
  > Rscript transit/src/HMM_conf_plot.R HMM_BL6_genes.conf.txt
  (generates Rplots.pdf)


The script adds the following columns:

 * **consis** - consistency (proportion of TA sites representing the majority essentiality state)
  - If consistency<1.0, it means not all the TA sites in the gene agree with the essentiality call, which is made by majority vote. It is OK if a small fraction of TA sites in a gene are labeled otherwise. If it is a large fraction (consistency close to 50%), it might be a 'domain-essential' (multi-domain gene where one domain is ES and the other is NE). 
 * **ES->GD** - discriminant score for comparison of ES and GD states (positive score means GD is more probable than ES)
 * **GD->NE** - discriminant score for comparison of GD and NE states (positive score means NE is more probable than GD)
 * **NE->GA** - discriminant score for comparison of NE and GA states (positive score means GA is more probable than NE)
 * **call2** - the most probable state based on the Linear Discriminant Analysis
 * **match?** - 1 if the LDA call matches the HMM call, else 0

The discriminant score is actually the discriminant score for the gene minus
the discriminant threshold; hence '0' represents genes falling on the hyperplane
separating the two classes being compared.

Here is an example to show what the output of the HMM_cond.LDA.py script looks
like.  Some header lines and the last 6 columns are appended to the HMM
(genes) output file.  The statistics of the insertion counts for the 4
essentiality states can be seen in the header, along with the Confusion
matrix, showing a break-down of the inconsistent calls.  As a specific example, Rv0007
was called as NE by the HMM in this dataset.  It had an NZmean of 135 (around the
genome-wide average). However, it had a Saturation of 45% (lower than the mean Saturation
for NE genes at 76.4%), so it was re-classified as a GD gene by the LDA, and
hence is flagged as inconsistent (right-hand column: match? = 0).

::

  #HMM_Genes
  #yaml:
  #    date: 2024-12-19 08:16:26
  #    transit_version: v1.1.7
  #    app_or_command_line: command_line
  #    console_command: python3 '../../transit2/src/transit.py' 'hmm' 'IV_combined_wig_TTR.txt' 'IV_samples_metadata.txt' 'H37RvBD1.prot_table' 'in_vivo' 'HMM_BL6.txt'
  #    Summary Of Gene Calls:
  #       ES: 637
  #       GD: 187
  #       NE: 3120
  #       GA: 69
  #       N/A: 6
  #    Naming Reference:
  #       ES: essential
  #       GD: insertions cause growth-defect
  #       NE: non-essential
  #       GA: insertions confer growth-advantage
  #       N/A: not analyzed (genes with 0 TA sites)
  #
  ###### HMM confidence evaluation #####
  # avg gene-level consistency of HMM states: 0.9797
  # state statistics:
  #state	meanNZmean	stdNZmean	medNZmean	iqrstdNZmean	meanSat	stdSat	medSat	iqrstdSat
  #ES	58.7	121.91	1.5	43.74	0.059	0.077	0.038	0.067
  #GD	30.4	54.91	11.3	15.76	0.279	0.206	0.25	0.236
  #NE	186.5	129.76	164.2	119.26	0.764	0.2	0.8	0.173
  #GA	486.8	392.78	422.4	127.76	0.901	0.092	0.9	0.106
  #Confusion matrix:
  #	ES	GD	NE	GA	ambig
  #ES	580	46	0	0	11
  #GD	62	109	16	0	0
  #NE	58	294	1921	835	12
  #GA	0	0	12	56	1
  # genes with matching calls: 2666, inconsistent calls: 1347
  #ORF	Gene Name	Description	Total Sites	ES Count	GD Count	NE Count	GA Count	Saturation	NZmean	State Call	consis	ES->GD	GD->NE	NE->GA	call2	match?
  Rv0001	dnaA	Chromosomal replication initiator protein DnaA	32	32	0	0	0	0.0312	1.00	ES	1.0	-0.542	-3.174	-2.527	ES	1
  Rv0002	dnaN	DNA polymerase III (beta chain) DnaN (DNA nucleotidyltransferase)	31	31	0	0	0	0.0000	0.00	ES	1.0	-0.686	-3.344	-2.607	ES	1
  Rv0003	recF	DNA replication and repair protein RecF (single-strand DNA binding protein)	35	0	35	0	0	0.4857	13.59	GD	1.0	1.57	-0.706	-1.375	GD	1
  Rv0004	-	hypothetical protein	8	0	7	1	0	0.1250	181.00	GD	0.875	-0.545	-1.697	-2.009	ES	0
  Rv0005	gyrB	DNA gyrase (subunit B) GyrB (DNA topoisomerase (ATP-hydrolysing)) (DNA topoisomerase II) (type II DNA topoisomerase)	40	39	0	1	0	0.0250	9.00	ES	0.975	-0.591	-3.163	-2.53	ES	1
  Rv0006	gyrA	DNA gyrase (subunit A) GyrA (DNA topoisomerase (ATP-hydrolysing)) (DNA topoisomerase II) (type II DNA topoisomerase)	46	44	0	2	0	0.0870	62.25	ES	0.9565217391304348	-0.43	-2.545	-2.291	ES	1
  Rv0007	-	Possible conserved membrane protein	11	0	0	11	0	0.4545	135.40	NE	1.0	1.122	-0.206	-1.26	GD	0
  ...



.. rst-class:: transit_sectionend
----
