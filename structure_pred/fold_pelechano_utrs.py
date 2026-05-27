import os
import subprocess
import numpy as np
from scipy.sparse import coo_matrix, save_npz

def parse_fasta(fasta_path):
    """A simple generator to yield (header, sequence) from a FASTA file."""
    with open(fasta_path, 'r') as f:
        header, seq = None, []
        for line in f:
            line = line.strip()
            if line.startswith('>'):
                if header:
                    yield header, ''.join(seq)
                header = line[1:].split()[0]
                seq = []
            else:
                seq.append(line)
        if header:
            yield header, ''.join(seq)

def run_rnaplfold_and_extract(fasta_file, output_dir, W=200, L=150, c=0.01):
    """Runs RNAplfold on sequences and saves adjacency matrices as sparse .npz files."""
    
    # Create output directory if it doesn't exist
    os.makedirs(output_dir, exist_ok=True)
    
    for seq_id, seq in parse_fasta(fasta_file):
        seq_length = len(seq)
        print(f"Processing {seq_id} (Length: {seq_length} nt)...")
        
        fasta_input = f">{seq_id}\n{seq}\n"
        cmd = ['RNAplfold', '-W', str(W), '-L', str(L), '-c', str(c)]
        
        try:
            # Added cwd=output_dir: RNAplfold will now dump all files directly into the output folder
            subprocess.run(cmd, input=fasta_input, text=True, check=True, 
                           cwd=output_dir, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        except subprocess.CalledProcessError:
            print(f"Error running RNAplfold for {seq_id}. Skipping.")
            continue
            
        # The .ps file is now located inside the output_dir
        ps_file = os.path.join(output_dir, f"{seq_id}_dp.ps")
        rows, cols, data = [], [], []
        
        if not os.path.exists(ps_file):
            print(f"Warning: {ps_file} was not generated. Skipping.")
            continue

        with open(ps_file, 'r') as f:
            for line in f:
                line = line.strip()
                
                # Skip PostScript comments immediately
                if line.startswith('%'):
                    continue
                
                parts = line.split()
                
                # Ensure the line is strictly formatted as "i j prob ubox"
                if len(parts) == 4 and parts[3] == 'ubox':
                    try:
                        i = int(parts[0]) - 1
                        j = int(parts[1]) - 1
                        prob = float(parts[2]) ** 2 
                        
                        rows.extend([i, j])
                        cols.extend([j, i])
                        data.extend([prob, prob])
                    except ValueError:
                        # Safely ignore any weirdly formatted lines that sneak through
                        continue
        
        # Create and save the sparse matrix
        sparse_mat = coo_matrix((data, (rows, cols)), shape=(seq_length, seq_length))
        output_file = os.path.join(output_dir, f"{seq_id}_matrix.npz")
        save_npz(output_file, sparse_mat)
        
        # Clean up the generated files to save space (they are now in output_dir)
        os.remove(ps_file)
        lunp_file = os.path.join(output_dir, f"{seq_id}_lunp")
        if os.path.exists(lunp_file):
            os.remove(lunp_file)

    print(f"\nFinished! Matrices saved to: {output_dir}")

# --- Execution ---
if __name__ == "__main__":
    UTR5_FASTA_PATH = "SGD_all_ORFs_5prime_UTRs.fsa" 
    UTR5_OUTPUT_FOLDER = "pelechano_utr5_matrices"
    
    run_rnaplfold_and_extract(UTR5_FASTA_PATH, UTR5_OUTPUT_FOLDER, W=200, L=150, c=0.01)

    UTR3_FASTA_PATH = "SGD_all_ORFs_3prime_UTRs.fsa"
    UTR3_OUTPUT_FOLDER = "pelechano_utr3_matrices"

    run_rnaplfold_and_extract(UTR3_FASTA_PATH, UTR3_OUTPUT_FOLDER, W=200, L=150, c=0.01)
