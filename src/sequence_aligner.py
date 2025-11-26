"""
Protein Sequence Alignment Tool
Combines Local (Smith-Waterman) and Global (Needleman-Wunsch) Alignment
Supports multiple scoring matrices: PAM250, BLOSUM62
"""

from Bio import SeqIO
from Bio.Align import substitution_matrices
import numpy as np
from io import StringIO


class ProteinAligner:
    """Unified class for protein sequence alignment"""
    
    def __init__(self, matrix_name="BLOSUM62", gap_penalty=5):
        """
        Initialize the aligner
        
        Args:
            matrix_name: Name of substitution matrix (BLOSUM62 or PAM250)
            gap_penalty: Gap penalty value (positive number)
        """
        self.matrix_name = matrix_name
        self.scoring_matrix = substitution_matrices.load(matrix_name)
        self.gap_penalty = gap_penalty
    
    def local_alignment(self, seq1, seq2):
        """
        Smith-Waterman algorithm for local alignment
        
        Returns:
            tuple: (max_score, aligned_seq1, aligned_seq2, score_matrix)
        """
        m, n = len(seq1), len(seq2)
        score_matrix = np.zeros((m + 1, n + 1), dtype=int)
        
        max_score = 0
        max_pos = (0, 0)
        
        # Fill the matrix
        for i in range(1, m + 1):
            for j in range(1, n + 1):
                match = score_matrix[i-1][j-1] + self.scoring_matrix[seq1[i-1]][seq2[j-1]]
                delete = score_matrix[i-1][j] - self.gap_penalty
                insert = score_matrix[i][j-1] - self.gap_penalty
                
                score_matrix[i][j] = max(0, match, delete, insert)
                
                if score_matrix[i][j] > max_score:
                    max_score = score_matrix[i][j]
                    max_pos = (i, j)
        
        # Traceback
        aligned_seq1, aligned_seq2 = self._traceback_local(
            seq1, seq2, score_matrix, max_pos
        )
        
        return max_score, aligned_seq1, aligned_seq2, score_matrix
    
    def global_alignment(self, seq1, seq2):
        """
        Needleman-Wunsch algorithm for global alignment
        
        Returns:
            tuple: (max_score, aligned_seq1, aligned_seq2, score_matrix)
        """
        m, n = len(seq1), len(seq2)
        score_matrix = np.zeros((m + 1, n + 1), dtype=int)
        
        # Initialize first row and column with gap penalties
        for i in range(1, m + 1):
            score_matrix[i][0] = -self.gap_penalty * i
        for j in range(1, n + 1):
            score_matrix[0][j] = -self.gap_penalty * j
        
        # Fill the matrix
        for i in range(1, m + 1):
            for j in range(1, n + 1):
                match = score_matrix[i-1][j-1] + self.scoring_matrix[seq1[i-1]][seq2[j-1]]
                delete = score_matrix[i-1][j] - self.gap_penalty
                insert = score_matrix[i][j-1] - self.gap_penalty
                
                score_matrix[i][j] = max(match, delete, insert)
        
        # Traceback
        aligned_seq1, aligned_seq2 = self._traceback_global(
            seq1, seq2, score_matrix
        )
        
        return score_matrix[m][n], aligned_seq1, aligned_seq2, score_matrix
    
    def _traceback_local(self, seq1, seq2, score_matrix, max_pos):
        """Traceback for local alignment"""
        aligned_seq1 = ""
        aligned_seq2 = ""
        
        i, j = max_pos
        
        while i > 0 and j > 0 and score_matrix[i][j] > 0:
            current_score = score_matrix[i][j]
            diagonal = score_matrix[i-1][j-1]
            up = score_matrix[i-1][j]
            left = score_matrix[i][j-1]
            
            if current_score == diagonal + self.scoring_matrix[seq1[i-1]][seq2[j-1]]:
                aligned_seq1 = seq1[i-1] + aligned_seq1
                aligned_seq2 = seq2[j-1] + aligned_seq2
                i -= 1
                j -= 1
            elif current_score == up - self.gap_penalty:
                aligned_seq1 = seq1[i-1] + aligned_seq1
                aligned_seq2 = "-" + aligned_seq2
                i -= 1
            else:
                aligned_seq1 = "-" + aligned_seq1
                aligned_seq2 = seq2[j-1] + aligned_seq2
                j -= 1
        
        return aligned_seq1, aligned_seq2
    
    def _traceback_global(self, seq1, seq2, score_matrix):
        """Traceback for global alignment"""
        aligned_seq1 = ""
        aligned_seq2 = ""
        
        i, j = len(seq1), len(seq2)
        
        while i > 0 or j > 0:
            if i > 0 and j > 0:
                current_score = score_matrix[i][j]
                diagonal = score_matrix[i-1][j-1]
                up = score_matrix[i-1][j]
                left = score_matrix[i][j-1]
                
                if current_score == diagonal + self.scoring_matrix[seq1[i-1]][seq2[j-1]]:
                    aligned_seq1 = seq1[i-1] + aligned_seq1
                    aligned_seq2 = seq2[j-1] + aligned_seq2
                    i -= 1
                    j -= 1
                elif current_score == up - self.gap_penalty:
                    aligned_seq1 = seq1[i-1] + aligned_seq1
                    aligned_seq2 = "-" + aligned_seq2
                    i -= 1
                else:
                    aligned_seq1 = "-" + aligned_seq1
                    aligned_seq2 = seq2[j-1] + aligned_seq2
                    j -= 1
            elif i > 0:
                aligned_seq1 = seq1[i-1] + aligned_seq1
                aligned_seq2 = "-" + aligned_seq2
                i -= 1
            else:
                aligned_seq1 = "-" + aligned_seq1
                aligned_seq2 = seq2[j-1] + aligned_seq2
                j -= 1
        
        return aligned_seq1, aligned_seq2
    
    def print_score_matrix(self, seq1, seq2, score_matrix):
        """Print the scoring matrix in a formatted way"""
        m, n = len(seq1), len(seq2)
        
        print("\nScore Matrix:")
        print("=" * 70)
        
        # Print header
        print(f"{'':>6}", end="")
        print(f"{'':>6}", end="")
        for char in seq2:
            print(f"{char:>6}", end="")
        print()
        
        # Print matrix rows
        for i in range(m + 1):
            if i == 0:
                print(f"{'':>6}", end="")
            else:
                print(f"{seq1[i-1]:>6}", end="")
            
            for j in range(n + 1):
                print(f"{score_matrix[i][j]:>6}", end="")
            print()
        
        print("=" * 70)
    
    def calculate_identity(self, aligned_seq1, aligned_seq2):
        """Calculate percentage identity between aligned sequences"""
        if len(aligned_seq1) != len(aligned_seq2):
            return 0.0
        
        matches = sum(1 for a, b in zip(aligned_seq1, aligned_seq2) if a == b and a != '-')
        total = len(aligned_seq1.replace('-', ''))
        
        return (matches / total * 100) if total > 0 else 0.0


def parse_fasta_input(fasta_text):
    """Parse FASTA format input"""
    sequences = []
    for record in SeqIO.parse(StringIO(fasta_text), "fasta"):
        sequences.append(str(record.seq))
    return sequences


def print_alignment_results(aligner, alignment_type, seq1, seq2, 
                           score, aligned1, aligned2, show_matrix=True):
    """Print detailed alignment results"""
    print(f"\n{'='*70}")
    print(f"ALIGNMENT RESULTS - {alignment_type.upper()}")
    print(f"{'='*70}")
    
    print(f"\nOriginal Sequences:")
    print(f"Sequence 1: {seq1} (Length: {len(seq1)})")
    print(f"Sequence 2: {seq2} (Length: {len(seq2)})")
    
    print(f"\nAlignment Parameters:")
    print(f"  • Substitution Matrix: {aligner.matrix_name}")
    print(f"  • Gap Penalty: {aligner.gap_penalty}")
    
    print(f"\nAligned Sequences:")
    print(f"Seq1: {aligned1}")
    print(f"Seq2: {aligned2}")
    
    # Calculate statistics
    identity = aligner.calculate_identity(aligned1, aligned2)
    matches = sum(1 for a, b in zip(aligned1, aligned2) if a == b and a != '-')
    gaps = aligned1.count('-') + aligned2.count('-')
    
    print(f"\nAlignment Statistics:")
    print(f"  • Alignment Score: {score}")
    print(f"  • Identity: {identity:.2f}%")
    print(f"  • Matches: {matches}")
    print(f"  • Gaps: {gaps}")
    print(f"  • Alignment Length: {len(aligned1)}")
    
    # Print final output without gaps
    result_seq1 = aligned1.replace("-", "")
    result_seq2 = aligned2.replace("-", "")
    
    print(f"\n{'='*70}")
    print("FINAL OUTPUT (without gaps):")
    print(f"{'='*70}")
    print(f"Score: {score}")
    print(f"Seq1:  {result_seq1}")
    print(f"Seq2:  {result_seq2}")
    print(f"{'='*70}\n")


def main():
    """Main function with interactive menu"""
    print("="*70)
    print("PROTEIN SEQUENCE ALIGNMENT TOOL")
    print("="*70)
    print("Supports both Local and Global Alignment")
    print("Scoring Matrices: PAM250, BLOSUM62")
    print("="*70)
    
    # Choose alignment type
    print("\nSelect Alignment Type:")
    print("1. Local Alignment (Smith-Waterman)")
    print("2. Global Alignment (Needleman-Wunsch)")
    print("3. Both (Compare results)")
    
    alignment_choice = input("\nEnter choice (1/2/3): ").strip()
    
    # Choose scoring matrix
    print("\nSelect Scoring Matrix:")
    print("1. BLOSUM62 (recommended for global alignment)")
    print("2. PAM250 (recommended for local alignment)")
    
    matrix_choice = input("\nEnter choice (1/2): ").strip()
    matrix_name = "BLOSUM62" if matrix_choice == "1" else "PAM250"
    
    # Gap penalty
    gap_penalty_input = input("\nEnter gap penalty (default 5): ").strip()
    gap_penalty = int(gap_penalty_input) if gap_penalty_input else 5
    
    # Read sequences
    print("\n" + "="*70)
    print("Enter FASTA sequences (two sequences)")
    print("When finished, enter 'END' on a new line:")
    print("="*70 + "\n")
    
    lines = []
    while True:
        try:
            line = input()
            if line.strip() == 'END':
                break
            lines.append(line)
        except EOFError:
            break
    
    fasta_input = '\n'.join(lines)
    sequences = parse_fasta_input(fasta_input)
    
    if len(sequences) < 2:
        print(f"Error: Expected 2 sequences, got {len(sequences)}")
        return
    
    seq1, seq2 = sequences[0], sequences[1]
    
    # Create aligner
    aligner = ProteinAligner(matrix_name=matrix_name, gap_penalty=gap_penalty)
    
    # Perform alignment based on choice
    if alignment_choice == "1" or alignment_choice == "3":
        score, aligned1, aligned2, score_matrix = aligner.local_alignment(seq1, seq2)
        print_alignment_results(aligner, "Local", seq1, seq2, score, aligned1, aligned2)
        aligner.print_score_matrix(seq1, seq2, score_matrix)
    
    if alignment_choice == "2" or alignment_choice == "3":
        score, aligned1, aligned2, score_matrix = aligner.global_alignment(seq1, seq2)
        print_alignment_results(aligner, "Global", seq1, seq2, score, aligned1, aligned2)
        aligner.print_score_matrix(seq1, seq2, score_matrix)
    
    if alignment_choice == "3":
        print("\n" + "="*70)
        print("COMPARISON SUMMARY")
        print("="*70)
        print("Local alignment finds the best matching region between sequences.")
        print("Global alignment aligns the entire sequences end-to-end.")
        print("="*70)


if __name__ == "__main__":
    main()