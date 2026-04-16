# Test Run on PacBio Metagenomic Reads

MetaPore was benchmarked on real sequencing data from the Sequence Read Archive, using accession SRR35812447. The dataset contains PacBio CCS reads from hot spring sediment microbial communities sampled from Culex Basin, Yellowstone National Park, Wyoming, USA.

The pipeline was run with 32 cores and `min_cluster_reads` set to 10. The full run completed successfully in approximately 2 hours.

## Results

The benchmark recovered many full-length ClpX hits, making ATP-dependent ClpX unfoldase the most frequently detected protein family in this sample. The annotated target hits are reported in `sample1.annotated_target_hits.csv`, and the recovered candidate sequences are provided in `sample1.candidate_proteins.faa`.

To verify the recovered assignments, assembled proteins were also checked with BLASTP against the target families. The comparison table is provided in `Alignment-HitTable.csv`.

Some weaker hits likely reflect model cutoff stringency and evolutionary divergence rather than unrelated proteins, since they still BLAST back to the expected families.
