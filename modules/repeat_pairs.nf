process REPEAT_PAIRS {

    cpus 1
    memory '1 GB'
    time '30m'

    publishDir "${params.outdir}/09_scientific/concordance_inputs", mode: 'copy'

    input:
    path relatedness_results

    output:
    path 'repeat_pairs.tsv', emit: pairs
    path 'repeat_pair_count.tsv', emit: count

    script:
    """
    umask 077

    python3 - "${relatedness_results}/repeat_candidates.tsv" <<'PY'
import csv
import sys

pairs = set()

with open(sys.argv[1]) as handle:
    reader = csv.DictReader(handle, delimiter=chr(9))

    if not {'IID1', 'IID2'}.issubset(reader.fieldnames or []):
        raise ValueError("Missing candidate pair columns")

    for row in reader:
        a, b = row['IID1'], row['IID2']

        if not a or not b or a == b:
            raise ValueError("Invalid repeat candidate pair")

        if any(c.isspace() for c in a + b):
            raise ValueError("Whitespace in sample identifier")

        pair = tuple(sorted((a, b)))

        if pair in pairs:
            raise ValueError("Duplicate candidate pair")

        pairs.add(pair)

with open("repeat_pairs.tsv", "w") as handle:
    writer = csv.writer(
        handle, delimiter=chr(9), lineterminator=chr(10)
    )
    writer.writerows(sorted(pairs))

with open("repeat_pair_count.tsv", "w") as handle:
    writer = csv.writer(
        handle, delimiter=chr(9), lineterminator=chr(10)
    )
    writer.writerow(["metric", "value"])
    writer.writerow(["repeat_candidate_pairs", len(pairs)])

print(f"Repeat candidate pairs: {len(pairs)}")
PY
    """
}
