# Stx-Protein-Variant-Distribution---MicroBIGG-E

If used for publication, please cite:

Clarke et al., 2026 (UNDER REVIEW)

and/or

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

<br>

## Counts of Stx-allele by Isolation Source

Counts of stx-alleles by isolation source were conducted using the [stx_gene_and_source_counter.py](stx_gene_and_source_counter.py) code with the [aggregated table](Extras/Data_files/aggregated_curated_data_w_source_and_location-261124.zip) (produced above) as input.

</br>

### Source Definitions
<br/>
For the purpose of this study, isolation source assignment was conducted using the following criteria:

\
**Human clinical -** all entries listed as clinical under "attribute_package" or "epi_type" that also specified human or "Homo sapiens". If human, Homo sapiens, or another host organism (e.g. "Bos taurus" listed as host, or "manure" under "isolation_source")  was not indicated the sequence was assigned to the Human clinical category.

**Animal -** any whole animal, biological tissue, or part of an animal including a wound sample from an animal. If a cut of meat was not specified, was placed in animal category. If a food animal and ‘carcass’ was listed, was considered meat. If "feces" was listed it was considered an animal, however if the source attributes were "feces with soil" or "farm manure" it was placed in the environmental category. Birds were also defined as animals. Fish, oysters, and seafood products commonly consumed by humans were placed in the "Food" category. Mastitis milk, abceses,  and other diseased/infected parts from animals were left in animal category. Flies or insects were not considered animals, and were placed in the "Other" category.

**Animal feed -** Any feed or food listed as an animal or pet food, including domestic or companion animal food, treats, silage, and livestock feed.

**Environmental -** anything listed as environment, and/or human restaurant and household environments. Also any outdoor environments, eg. yard, ground, water, wastewater, feces and soil, barn litter, including those with manure mixed with soil: manure and bedding, manure in pasture, etc.

**Food -** Any entry listed as food: vegetables, fruit, grains, dairy, fish/seafood products, and mixed food products. Also any animal part that is a meat product. Animal feed and raw companion animal feeds were assigned to the Animal Feed category.

**Not Provided -** Any entry that did not provide enough information to assign a category, or where "not provided" had been indicated.

**Other -** Laboratory strains, insects, and anything else that did not fit the above categories but had additional information which placed it outside of the "Not Provided" category.

<br>

## Counts of Stx-allele by Region
<br/>
Sequence region information was extracted from the "geo_loc_name" column of the dataset. Counts of stx-alleles by region were conducted using the [stx_gene_and_.py](stx_gene_and_source_counter.py) code with the [aggregated table](Extras/Data_files/aggregated_microbiggs_with_source_locationtime.zip) (produced above) as input.
