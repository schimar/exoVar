#!/bin/bash

# Ensure at least two arguments (output file + at least one input file)
if [ "$#" -lt 2 ]; then
  echo "Usage: $0 output_file file1 file2 ... fileN"
  exit 1
fi

# The first argument is the output file
output_file="$1"
shift  # Remove the first argument from the list

# Write the header to the output file (adding "Sample" as the first column)
echo -e "Sample\tTotal_number_of_sites\tNumber_of_unstable_sites\tMSI_score" > "$output_file"

# Loop through the remaining arguments (input files)
for file in "$@"; do
  # Extract sample name from the filename (text before the first underscore)
  sample_name=$(basename "$file" | cut -d'.' -f1 | cut -d'_' -f1,2)

  # Append the file content with sample name as the first column
  tail -n +2 "$file" | awk -v sample="$sample_name" '{print sample "\t" $0}' >> "$output_file"
done

#echo "Files have been merged into $output_file"

