#!/bin/bash

# Extract Olink Protein Data from UK Biobank on RAP
# This script uses the DNAnexus CLI (dx-toolkit) to extract Olink protein data.
# It assumes you have a dataset object (e.g., app*.dataset) in your project.

# Usage: ./extract_olink.sh <dataset_record_id> <output_filename>

DATASET_RECORD_ID=$1
OUTPUT_FILENAME=$2

if [ -z "$DATASET_RECORD_ID" ] || [ -z "$OUTPUT_FILENAME" ]; then
    echo "Usage: $0 <dataset_record_id> <output_filename>"
    echo "Example: $0 record-1234567890abcdef olink_data.csv"
    exit 1
fi

echo "Starting extraction process for dataset: $DATASET_RECORD_ID"

# 1. Identify Olink Fields
# Olink Explore 3072 data is typically stored under field ID 30900.
# Instance 0 (baseline) is usually of interest.
# We will list all fields and filter for p30900.

echo "Retrieving field list..."
FIELDS_FILE="olink_fields_list.txt"

# List fields and save to a file
# We assume the user has authentication set up (dx login)
if ! command -v dx &> /dev/null; then
    echo "Error: 'dx' command not found. Please install dx-toolkit."
    exit 1
fi

# List all fields available in the dataset
# Note: This might take a moment for large datasets.
dx extract_dataset "$DATASET_RECORD_ID" --list-fields > all_fields.txt

if [ ! -s all_fields.txt ]; then
    echo "Error: Failed to retrieve fields or dataset is empty."
    exit 1
fi

echo "Filtering for Olink protein fields (p30900)..."
# We look for fields containing 'p30900'.
# The format in the list is typically "entity.field_name" or just "field_name".
# We want to create a comma-separated list or a newline-separated file for the extract command.

# Create the fields file for extraction
# Always include eid (participant ID)
echo "participant.eid" > "$FIELDS_FILE"

# Append Olink fields.
# Grep for p30900. We assume the standard naming convention.
grep "p30900" all_fields.txt >> "$FIELDS_FILE"

# Check if we found any fields
NUM_FIELDS=$(wc -l < "$FIELDS_FILE")
if [ "$NUM_FIELDS" -le 1 ]; then
    echo "Warning: No Olink fields (p30900) found in the dataset."
    echo "Attempting to search for 'Olink' keyword..."
    grep -i "Olink" all_fields.txt >> "$FIELDS_FILE"
fi

NUM_FIELDS=$(wc -l < "$FIELDS_FILE")
echo "Found $(($NUM_FIELDS - 1)) potential Olink fields."

if [ "$NUM_FIELDS" -le 1 ]; then
    echo "Error: No relevant fields found. Please check your dataset."
    rm all_fields.txt
    exit 1
fi

# 2. Extract Data
echo "Extracting data to $OUTPUT_FILENAME..."

# using --fields-file to pass the list of fields
dx extract_dataset "$DATASET_RECORD_ID" --fields-file "$FIELDS_FILE" --output "$OUTPUT_FILENAME"

# Cleanup
rm all_fields.txt "$FIELDS_FILE"

echo "Extraction complete. Data saved to $OUTPUT_FILENAME"
