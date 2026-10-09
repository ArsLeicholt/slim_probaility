#!/usr/bin/env python3
import argparse
import sys
import os
from multiprocessing import Pool, cpu_count

if os.environ.get("IUPRED3_PATH"):
    sys.path.insert(0, os.environ["IUPRED3_PATH"])
try:
    import iupred3_lib
except ImportError:
    iupred3_lib = None

def parse_fasta(fasta_file):
    header = None
    seq_parts = []

    with open(fasta_file, 'r') as f:
        for line in f:
            line = line.strip()
            if line.startswith('>'):
                if header is not None:
                    yield header, ''.join(seq_parts)
                header = line
                seq_parts = []
            else:
                seq_parts.append(line)

        if header is not None:
            yield header, ''.join(seq_parts)

def calculate_disorder_percentage(sequence, mode='long'):
    if len(sequence) == 0:
        return 0.0

    smoothing = 'no' if len(sequence) < 19 else 'medium'

    try:
        iupred_scores, _ = iupred3_lib.iupred(sequence, mode=mode, smoothing=smoothing)
        disordered_count = sum(1 for score in iupred_scores if score > 0.5)
        return (disordered_count / len(sequence)) * 100
    except Exception as e:
        return 100.0

def process_sequence(args):
    header, sequence = args

    if len(sequence) < 10:
        return None

    disorder_pct = calculate_disorder_percentage(sequence)
    return (header, sequence, disorder_pct)

def load_iupred3(iupred3_dir):
    global iupred3_lib
    if iupred3_dir:
        os.environ["IUPRED3_PATH"] = iupred3_dir
        sys.path.insert(0, iupred3_dir)
    try:
        import iupred3_lib as lib
    except ImportError:
        sys.exit("iupred3_lib not found: set --iupred3_dir or IUPRED3_PATH to the IUPred3 folder")
    iupred3_lib = lib


def main():
    parser = argparse.ArgumentParser(description="Remove sequences with >30% IUPred3-disordered residues")
    parser.add_argument("input_fasta")
    parser.add_argument("output_fasta")
    parser.add_argument("--iupred3_dir", default=os.environ.get("IUPRED3_PATH"),
                        help="folder containing iupred3_lib.py (default: $IUPRED3_PATH)")
    args = parser.parse_args()
    load_iupred3(args.iupred3_dir)
    input_fasta = args.input_fasta
    output_fasta = args.output_fasta
    disorder_threshold = 30.0

    print(f"Processing: {input_fasta}", flush=True)
    print(f"Disorder threshold: <={disorder_threshold}%", flush=True)
    print(f"Output: {output_fasta}", flush=True)
    print(f"Using {cpu_count()} CPU cores", flush=True)
    print(flush=True)

    print("Loading sequences...", flush=True)
    sequences = list(parse_fasta(input_fasta))
    total_sequences = len(sequences)
    print(f"Loaded {total_sequences} sequences", flush=True)
    print(flush=True)

    print("Running IUPred disorder prediction...", flush=True)
    kept_sequences = []

    num_workers = max(1, cpu_count() - 1)
    chunk_size = 100

    with Pool(num_workers) as pool:
        processed = 0
        for result in pool.imap(process_sequence, sequences, chunksize=chunk_size):
            processed += 1
            if result is not None:
                header, sequence, disorder_pct = result
                if disorder_pct <= disorder_threshold:
                    kept_sequences.append((header, sequence))

            if processed % 5000 == 0:
                print(f"Processed {processed}/{total_sequences} ({100*processed/total_sequences:.1f}%), kept {len(kept_sequences)}", flush=True)

    print(flush=True)
    print(f"Writing {len(kept_sequences)} sequences to output...", flush=True)

    with open(output_fasta, 'w') as out_f:
        for header, sequence in kept_sequences:
            out_f.write(f"{header}\n")
            for i in range(0, len(sequence), 80):
                out_f.write(f"{sequence[i:i+80]}\n")

    print(flush=True)
    print(f"Complete!", flush=True)
    print(f"Total sequences processed: {total_sequences}", flush=True)
    print(f"Sequences kept (<={disorder_threshold}% disorder): {len(kept_sequences)}", flush=True)
    print(f"Sequences removed (>{disorder_threshold}% disorder): {total_sequences - len(kept_sequences)}", flush=True)
    print(f"Retention rate: {100*len(kept_sequences)/total_sequences:.2f}%", flush=True)

if __name__ == '__main__':
    main()
