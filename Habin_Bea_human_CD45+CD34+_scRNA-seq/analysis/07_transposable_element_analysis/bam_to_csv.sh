#!/bin/bash

# Run after the following commands:
# ml gcc/9.3.0
# ml anaconda3/2024.02-1
# ml samtools

# Transfer output files to ../../data/reference/scTE after running the script

# Define an array with all your sample IDs
samples=("HB07A" "HB10C" "HB22A" "HB23C" "HB26A" "HB27C")

# Define the path to the genome index and number of threads for both samtools and scTE
genome_index="../../data/reference/scTE/hg38.exclusive.idx"
threads=10
scTE_threads=10

# Define an associative array with the expected cell counts for each sample
declare -A expect_cells
expect_cells=(
  [HB07A]=10276
  [HB10C]=10881
  [HB22A]=11345
  [HB23C]=11763
  [HB26A]=5707
  [HB27C]=12778
)

# Loop through each sample
for sample in "${samples[@]}"
do
  # Step 1: Clean the BAM file with samtools and awk
  echo "Processing $sample with samtools..."
  samtools view -@ $threads ../../data/raw/${sample}/possorted_genome_bam.bam -h | \
  awk '/^@/ || /CB:/' | \
  samtools view -@ $threads -h -b > ../../data/processed/scTE/${sample}_possorted_genome_bam_cleaned.bam

  # Step 2: Run scTE on the cleaned BAM file
  echo "Running scTE on $sample with ${expect_cells[$sample]} cells..."
  scTE -i ../../data/processed/scTE/${sample}_possorted_genome_bam_cleaned.bam \
       -o $sample \
       -x $genome_index \
       --hdf5 False \
       -CB CB -UMI UB \
       -p $scTE_threads \
       --expect-cells ${expect_cells[$sample]} \
       --min_genes 0 \
       --min_counts 500 \

  echo "$sample processing completed."
done

echo "All samples processed."

