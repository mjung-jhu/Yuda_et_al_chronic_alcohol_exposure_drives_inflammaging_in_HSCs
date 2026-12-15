#!/bin/bash

# List of specific directories to compress
directories=(
    "./01_GSEA_Wilcox_053123"
    "./01_GSEA_Wilcox_072723"
    "./03_VlnPlot_053123"
    "./03_VlnPlot_072723"
)

# Loop through each directory and compress it in parallel
for dir in "${directories[@]}"; do
    folder_name=$(basename "$dir")  # Get the folder name without the path
    tar -czvf "$folder_name.tar.gz" "$dir" &
done

# Wait for all background jobs to complete
wait

echo "All compression tasks are complete."

