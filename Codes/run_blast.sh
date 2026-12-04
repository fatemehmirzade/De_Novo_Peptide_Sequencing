#!/bin/bash

# Create output directory if it doesn't exist
mkdir -p blast_output

# Collect FASTA files
files=(fastas_for_blast/*.fasta)
total=${#files[@]}
count=0

# Limit how many BLAST jobs run at once (adjust: 2-3 for laptops)
max_jobs=3

start_time=$SECONDS

echo "Starting BLAST on $total files (max $max_jobs parallel jobs)..."
echo "---------------------------------------------------"

for fasta in "${files[@]}"; do
    base=$(basename "$fasta" .fasta)
    count=$((count + 1))

    printf "[%d/%d] Queuing: %s\n" "$count" "$total" "$base"

    (
        # Run BLAST (LOW CPU usage)
        nice -n 15 /opt/homebrew/bin/blastp \
            -task blastp-short \
            -query "$fasta" \
            -db "${BLAST_DB:?set BLAST_DB to your human BLAST db prefix}" \
            -outfmt "6 qseqid sseqid qseq sseq pident evalue bitscore qcovs stitle" \
            -qcov_hsp_perc 100 \
            -num_threads 1 \
            -out "blast_output/${base}_human_blast.txt" \
            2> /dev/null

        # Print completion message
        if [ $? -eq 0 ]; then
            echo "ok Finished $base"
        else
            echo "x Failed $base"
        fi
    ) &

    # Control number of simultaneous jobs
    while (( $(jobs -r | wc -l) >= max_jobs )); do
        sleep 1
    done
done

# Wait for all jobs to finish
wait

echo "---------------------------------------------------"
elapsed=$((SECONDS - start_time))
echo "All $total files finished in ${elapsed}s."