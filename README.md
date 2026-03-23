# Stx-Protein-Variant-Distribution---MicroBIGG-E

If used for publication, please cite:

Clarke et al., 2026 (UNDER REVIEW)

Additional information for source categorization can be found at:

Cooper, A. L., Wong, A., Tamber, S., Blais, B. W., & Carrillo, C. D. (2024). Analysis of Antimicrobial Resistance in Bacterial Pathogens Recovered from Food and Human Sources: Insights from 639,087 Bacterial Whole-Genome Sequences in the NCBI Pathogen Detection Database. Microorganisms, 12(4), 709. https://doi.org/10.3390/microorganisms12040709

\
\
Using information aggregated from the MicroBIGG-E dataset (available at: [https://www.ncbi.nlm.nih.gov/pathogens/](https://www.ncbi.nlm.nih.gov/pathogens/microbigge/)), and Stx-variant determination as described in Clarke et al., 2026,
this code counts the Stx-protein profiles and alleles by isolation source

\
\
**The following steps were taken to assign source information and detect Stx-alleles:**

**1. Isolation Source Determination**: The metadata tsv-file from the NCBI MicroBIGG-E dataset (accessed 2025-06-16) was downloaded, and the source_and_resistance categorizer [Cooper et al., 2024](https://github.com/OLC-Bioinformatics/source_and_resistance_categorizer) was used to assign source_type information for each sequence based on the sequence contributer's provided metadata (IFSAC and isolate source information). The datafile was then manually curated to fill-in any gaps and assign missing source-category information where possible.

**2. Stx-allele detection**: Raw sequences from the NCBI MicroBIGG-E dataset (accessed 2025-06-16) were downloaded. Stx-alleles were detected  using KMA-1.6.8 with the curated Stx-operon database (available at: INSERT LINK).

\
\
Results from Stx-allele detection with KMA and metadata source-assignment were aggregated using python and pandas.merge commands.

As the stx-allele detection produced a datafile with multiple rows for sequences where more than one stx-allele was present, the data table was then aggregated using python and the "groupby" function to produce a table with one row per unique sequence, and columns containing all stx-allele information for each sequence.

\
\
**Counts of Stx-allele by Isolation Source**

Counts of stx-alleles by isolation source were conducted using the [stx_gene_and_source_counter.py](stx_gene_and_source_counter.py) code with the [aggregated table](Extras/Data_files/aggregated_microbiggs_with_sourcedata.csv) (produced above) as input.
