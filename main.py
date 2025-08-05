import pyopenms as oms
import os
from urllib.request import urlretrieve


# --- 1. Define input/output files and parameters ---
raw_file = "020224_biomarker_POT_TK_Judy_Chung_F01.raw"
mzml_file = "020224_biomarker_POT_TK_Judy_Chung_F01.mzML"  # Replace with your mzML file
fasta_file = "uniprot_sprot.fasta"  # Replace with your FASTA file
fasta_file_gz = "uniprot_sprot.fasta.gz"
output_idxml_file = "./identified_peptides_proteins.idXML"

# Create dummy mzML and FASTA for demonstration if they don't exist
if not os.path.exists(mzml_file):
    print(f"Creating a dummy mzML file: {mzml_file}")
    url = "https://ftp.pride.ebi.ac.uk/pride/data/archive/2025/05/PXD052725/020224_biomarker_POT_TK_Judy_Chung_F01.raw"
    urlretrieve(url, raw_file)
    # Utilize Open-Source MSConvert to convert to mzML

if not os.path.exists(fasta_file):
    print(f"Creating a dummy FASTA file: {fasta_file}")
    url = "https://ftp.uniprot.org/pub/databases/uniprot/knowledgebase/complete/uniprot_sprot.fasta.gz"
    urlretrieve(url, fasta_file_gz)

# Search parameters
precursor_mass_tolerance = 10.0 # ppm
fragment_mass_tolerance = 0.02 # Da
enzyme = "Trypsin" # Protease for digestion
missed_cleavages = 2
fixed_modifications = ["Carbamidomethyl (C)"]
variable_modifications = ["Oxidation (M)"]

# --- 2. Load mzML data ---
print(f"Loading mzML file: {mzml_file}")
exp = oms.MSExperiment()
oms.MzMLFile().load(mzml_file, exp)
print(f"Loaded {len(exp.getSpectra())} spectra.")

# --- 3. Load FASTA database and prepare for digestion ---
print(f"Loading FASTA file: {fasta_file}")
proteins = []
oms.FASTAFile().load(fasta_file, proteins)
print(f"Loaded {len(proteins)} proteins from FASTA.")

# Create a FASTA file for the search engine (this is redundant if you load directly into a list,
# but some search engines expect a path to a FASTA file)
# In this example, SimpleSearchEngine takes a path, so we'll ensure the fasta file exists.

# --- 4. Perform Peptide-Spectrum Matching (Database Search) ---
print("Performing peptide-spectrum matching with SimpleSearchEngine...")
# SimpleSearchEngineAlgorithm is for illustrative purposes.
# For real data, you'd typically use adapters for external search engines.
search_engine = oms.SimpleSearchEngineAlgorithm()
params = search_engine.getDefaults()

# Set search parameters
params.setValue("precursor:mass_tolerance", precursor_mass_tolerance)
params.setValue("precursor:mass_tolerance_unit", "ppm") # or "Da"
params.setValue("fragment:mass_tolerance", fragment_mass_tolerance)
params.setValue("fragment:mass_tolerance_unit", "Da")
params.setValue("enzyme", enzyme)

# Add modifications
fixed_mods_str = ",".join(fixed_modifications)
variable_mods_str = ",".join(variable_modifications)

search_engine.setParameters(params)

peptide_ids = []
protein_ids = []

# The search method directly takes the mzML path and FASTA path,
# and outputs lists of PeptideIdentification and ProteinIdentification objects.
search_engine.search(mzml_file, fasta_file, protein_ids, peptide_ids)

print(f"Found {len(peptide_ids)} peptide identifications (PSMs).")

# --- 5. Post-processing: Peptide Indexing and FDR Calculation ---
# This step is crucial for accurate protein inference and controlling false positives.

# PeptideIndexer: Maps identified peptides back to their protein origins in the database.
# This step is essential before protein inference and FDR calculation on the protein level.
#print("Running PeptideIndexer...")
# peptide_indexer = oms.PeptideIndexer()
# peptide_indexer.set_db_name(fasta_file) # Set the path to your FASTA database
# peptide_indexer.index(peptide_ids, protein_ids) # This modifies peptide_ids in place

# False Discovery Rate (FDR) calculation
# print("Calculating False Discovery Rate (FDR)...")
# fdr_filter = oms.FalseDiscoveryRate()
# Set target-decoy status in search engine or generate decoys in FASTA beforehand
# For SimpleSearchEngine, you might need to manually add target/decoy info if not handled internally
# For better FDR control, it's highly recommended to use a target-decoy database
# and a more robust search engine like Comet or MS-GF+ with their respective adapters.
# For this example, we'll assume SimpleSearchEngine provides a 'target_decoy' meta value.
# If not, you'd typically run a dedicated decoy generation tool like DecoyGenerator on your FASTA.

# Example of setting up FDR calculation (simplified for SimpleSearchEngine)
# In a real pipeline, the search engine would typically mark hits as 'target' or 'decoy'
# in the PeptideHit's meta values.
for pep_id in peptide_ids:
    for hit in pep_id.getHits():
        # SimpleSearchEngine might not set this by default.
        # If your search engine doesn't, you need to mark it based on your FASTA (e.g., if you appended "DECOY_" to decoy protein names)
        # For a full T/D approach, you'd typically pass a T/D database to the search engine.
        if "DECOY_" in hit.getPeptideEvidences()[0].getProteinAccession(): # Simplified check
             hit.setMetaValue("target_decoy", "decoy")
        else:
             hit.setMetaValue("target_decoy", "target")

# Filter by a q-value threshold (e.g., 1% FDR)
q_value_threshold = 0.01
filtered_peptide_ids = []
for pep_id in peptide_ids:
    valid_hits = []
    for hit in pep_id.getHits():
        # FalseDiscoveryRate adds a 'qvalue' meta value
        if hit.getMetaValue("qvalue") and hit.getMetaValue("target_decoy"):
            if hit.getMetaValue("qvalue") <= q_value_threshold and hit.getMetaValue("target_decoy") == b"target":
                valid_hits.append(hit)
    if valid_hits:
        pep_id.setHits(valid_hits)
        # Ensure the best hit is at rank 1 if you re-order/filter
        pep_id.sort() # Sorts hits by score (best score first)
        filtered_peptide_ids.append(pep_id)

print(f"Found {len(filtered_peptide_ids)} peptide identifications after {q_value_threshold*100:.0f}% FDR filtering.")

# --- 7. Store results in idXML ---
print(f"Storing identified peptides and proteins to {output_idxml_file}")
oms.IdXMLFile().store(output_idxml_file, protein_ids, peptide_ids)
print("idXML file created successfully. This may take a couple minutes")

# --- Optional: Inspect results ---
print("\n--- First few identified peptides (after filtering) ---")
for i, pep_id in enumerate(peptide_ids[:5]): # Print first 5
    print(f"Peptide ID {i+1}: RT={pep_id.getRT():.2f}, m/z={pep_id.getMZ():.4f}")
    for hit in pep_id.getHits()[:1]: # Only show top hit for brevity
        print(f"  Sequence: {hit.getSequence().toString()}, Score: {hit.getScore():.2f}, Charge: {hit.getCharge()}")
        for ev in hit.getPeptideEvidences():
            print(f"    Mapped to Protein: {ev.getProteinAccession()}")

print("\n--- First few identified proteins ---")
for i, prot_id in enumerate(protein_ids[:100]): # Print first 5
    print(f"Protein ID {i+1}: Identifier={prot_id.getIdentifier()}")
    for hit in prot_id.getHits()[:1]: # Only show top hit for brevity
        if hit.getSequence():
            print(f"  Accession: {hit.getAccession()}, Sequence: {hit.getSequence().toString()[:50]}...") # Truncate sequence