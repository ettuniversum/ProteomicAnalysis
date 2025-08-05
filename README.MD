## Installation and initial processing

### Research article and associated proteomic data from: *Quantitative serum proteomic analysis for biomarker discovery in post-COVID-19 postural orthostatic tachycardia syndrome (PC-POTS) patients*
https://pubmed.ncbi.nlm.nih.gov/40022872/

Download raw-file from: https://ftp.pride.ebi.ac.uk/pride/data/archive/2025/05/PXD052725/020224_biomarker_POT_TK_Judy_Chung_F01.raw

Process with MSConvert from ProteoWizard: https://proteowizard.sourceforge.io/

Convert the raw file to standard mzML file

*MzFile graphics from SeeMS*:

![Clickme](./HeatMap_Intensity_of_mass_charge.PNG)



Retrieve and unzip fasta database of known proteins: https://ftp.uniprot.org/pub/databases/uniprot/knowledgebase/complete/uniprot_sprot.fasta.gz

### Python dependencies

Install necessary python dependencies for processing of MzML file

> pip install requirements.txt

### Example output


-----------------------------------
#### Loading Mass Spectroscopy data

Loading mzML file: 020224_biomarker_POT_TK_Judy_Chung_F01.mzML...

Loaded 47272 spectra.

Loading FASTA file: uniprot_sprot.fasta

Loaded 573661 proteins from FASTA.

Performing peptide-spectrum matching with SimpleSearchEngine...

Proteins: 573661

Peptides: 17214309

Processed peptides: 17214309


-----------------------------------
#### Peptide identification engine: SIMPLESEARCHENGINE

Enzyme: Trypsin

Building trie ... done (0s)
Compressing trie to BFS format ...
 done (0s)
Mapping 36702 peptides to 573661 proteins.

Searching with up to 3 ambiguous amino acid(s) and 0 mismatch(es)!

Merge took: 0.00 s (wall), 0.00 s (CPU), 0.00 s (system), 0.00 s (user)

Memory usage (Aho-Corasick): 204 MB (working set delta), 0 MB (peak working set delta)


Aho-Corasick done:

  found 55489 hits for 36702 of 36702 peptides.

Peptide hits passing enzyme filter: 55489

rejected by enzyme filter: 1613


-----------------------------------
#### Peptide statistics

  unmatched                : 0 (0 %)
  target/decoy:
    match to target DB only: 36702 (100 %)
    match to decoy DB only : 0 (0 %)
    match to both          : 0 (0 %)

  mapping to proteins:
    no match (to 0 protein)         : 0
    unique match (to 1 protein)     : 30009
    non-unique match (to >1 protein): 6693


-----------------------------------
#### Protein statistics

  total proteins searched: 573661

  matched proteins       : 45921 (45921 new)

  matched target proteins: 45921 (100 %)

  matched decoy proteins : 0 (0 %)

  orphaned proteins      : 0 (all removed)


-----------------------------------
#### Peptide identifications (PSMs)

Found 36702 peptide identifications (PSMs).

Found 0 peptide identifications after 1% FDR filtering.

Storing identified peptides and proteins to ./identified_peptides_proteins.idXML

idXML file created successfully. This may take a couple minutes...


--- First few identified peptides (after filtering) ---
Peptide ID 1: RT=51.23, m/z=575.3108
  Sequence: AYDLQKFHK, Score: 0.07, Charge: 2
    Mapped to Protein: sp|B8DLM7|RPOB_NITV9

Peptide ID 2: RT=193.26, m/z=575.3110
  Sequence: GKVIADYEVR, Score: 0.07, Charge: 2
    Mapped to Protein: sp|A6WH92|SYGB_SHEB8

Peptide ID 3: RT=779.51, m/z=544.8474
  Sequence: HHAQILLKK, Score: 0.04, Charge: 2
    Mapped to Protein: sp|O13837|GABAT_SCHPO

Peptide ID 4: RT=1151.27, m/z=401.8493
  Sequence: MYHFTYWR, Score: 0.29, Charge: 3
    Mapped to Protein: sp|P40511|SPO22_YEAST

Peptide ID 5: RT=1217.16, m/z=401.8492
  Sequence: THNRVC(Carbamidomethyl)EC(Carbamidomethyl)K, Score: 0.69, Charge: 3
    Mapped to Protein: sp|O00300|TR11B_HUMAN