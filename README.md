# Protein Sequence Alignment Tool

A comprehensive tool for protein sequence alignment using Smith-Waterman and Needleman-Wunsch algorithms with support for different scoring matrices.

## Features

- **Local Alignment** using Smith-Waterman algorithm
- **Global Alignment** using Needleman-Wunsch algorithm
- Support for scoring matrices: **BLOSUM62** and **PAM250**
- Calculate identity percentage
- Display score matrix
- Interactive and user-friendly interface
- Read sequences in FASTA format

## Requirements

```bash
pip install biopython numpy
```

## Technical Requirements

- Python 3.6 or higher
- Biopython
- NumPy

## Usage

### Basic Execution

```bash
python protein_aligner.py
```

### Input Example

```
Select Alignment Type:
1. Local Alignment (Smith-Waterman)
2. Global Alignment (Needleman-Wunsch)
3. Both (Compare results)

Enter choice (1/2/3): 1

Select Scoring Matrix:
1. BLOSUM62 (recommended for global alignment)
2. PAM250 (recommended for local alignment)

Enter choice (1/2): 1

Enter gap penalty (default 5): 5

Enter FASTA sequences (two sequences)
When finished, enter 'END' on a new line:
>seq1
HEAGAWGHEE
>seq2
PAWHEAE
END
```

## Core Structure

### Class: ProteinAligner

Main class containing all alignment functions.

#### Parameters

- `matrix_name` (str): Scoring matrix name (BLOSUM62 or PAM250)
- `gap_penalty` (int): Gap penalty value

#### Main Methods

`local_alignment(seq1, seq2)`
- Performs Smith-Waterman algorithm for local alignment
- Returns: (score, aligned_seq1, aligned_seq2, score_matrix)

`global_alignment(seq1, seq2)`
- Performs Needleman-Wunsch algorithm for global alignment
- Returns: (score, aligned_seq1, aligned_seq2, score_matrix)

`calculate_identity(aligned_seq1, aligned_seq2)`
- Calculates identity percentage between aligned sequences

`print_score_matrix(seq1, seq2, score_matrix)`
- Prints the scoring matrix in a formatted way

## Code Example

```python
from protein_aligner import ProteinAligner

# Create aligner object
aligner = ProteinAligner(matrix_name="BLOSUM62", gap_penalty=5)

# Protein sequences
seq1 = "HEAGAWGHEE"
seq2 = "PAWHEAE"

# Local alignment
score, aligned1, aligned2, matrix = aligner.local_alignment(seq1, seq2)
print(f"Score: {score}")
print(f"Aligned Seq1: {aligned1}")
print(f"Aligned Seq2: {aligned2}")

# Global alignment
score, aligned1, aligned2, matrix = aligner.global_alignment(seq1, seq2)
print(f"Score: {score}")
print(f"Aligned Seq1: {aligned1}")
print(f"Aligned Seq2: {aligned2}")

# Calculate identity
identity = aligner.calculate_identity(aligned1, aligned2)
print(f"Identity: {identity:.2f}%")
```

## Difference Between Local and Global Alignment

### Local Alignment (Smith-Waterman)
- Finds the best matching region between sequences
- Suitable for finding similar regions in sequences of different lengths
- Typically used with PAM250 matrix

### Global Alignment (Needleman-Wunsch)
- Aligns entire sequences from end to end
- Suitable for sequences of similar length
- Typically used with BLOSUM62 matrix

## Scoring Matrices

### BLOSUM62
- Recommended for global alignment
- Suitable for proteins with medium similarity (62% identity)
- Most commonly used in bioinformatics applications

### PAM250
- Recommended for local alignment
- Suitable for distantly related proteins
- Used for finding distant evolutionary relationships

## Complete Application Example

### Input

```
Select Alignment Type:
1. Local Alignment (Smith-Waterman)
2. Global Alignment (Needleman-Wunsch)
3. Both (Compare results)

Enter choice (1/2/3): 3

Select Scoring Matrix:
1. BLOSUM62 (recommended for global alignment)
2. PAM250 (recommended for local alignment)

Enter choice (1/2): 1

Enter gap penalty (default 5): 5

Enter FASTA sequences (two sequences)
When finished, enter 'END' on a new line:
>seq1
HEAGAWGHEE
>seq2
PAWHEAE
END
```

### Output

```
======================================================================
ALIGNMENT RESULTS - LOCAL
======================================================================

Original Sequences:
Sequence 1: HEAGAWGHEE (Length: 10)
Sequence 2: PAWHEAE (Length: 7)

Alignment Parameters:
  • Substitution Matrix: BLOSUM62
  • Gap Penalty: 5

Aligned Sequences:
Seq1: AWGHE
Seq2: AW-HE

Alignment Statistics:
  • Alignment Score: 28
  • Identity: 80.00%
  • Matches: 4
  • Gaps: 1
  • Alignment Length: 5

======================================================================
FINAL OUTPUT (without gaps):
======================================================================
Score: 28
Seq1:  AWGHE
Seq2:  AWHE
======================================================================

Score Matrix:
======================================================================
                 P     A     W     H     E     A     E
             0     0     0     0     0     0     0     0
     H       0     0     0     0     8     3     0     0
     E       0     0     0     0     3     7     2     4
     A       0     0     4     0     0     2    11     6
     G       0     0     0     0     0     0     6     6
     A       0     0     4     0     0     4     4    10
     W       0     0     0    15    10     5     0     5
     G       0     0     0    10    10     5     0     0
     H       0     0     0     5    18    13     8     3
     E       0     0     0     0    13    22    17    17
     E       0     0     0     0     8    17    17    26
======================================================================

======================================================================
ALIGNMENT RESULTS - GLOBAL
======================================================================

Original Sequences:
Sequence 1: HEAGAWGHEE (Length: 10)
Sequence 2: PAWHEAE (Length: 7)

Alignment Parameters:
  • Substitution Matrix: BLOSUM62
  • Gap Penalty: 5

Aligned Sequences:
Seq1: HEAGAWGHEE
Seq2: P-A-W-HEAE

Alignment Statistics:
  • Alignment Score: 1
  • Identity: 50.00%
  • Matches: 5
  • Gaps: 6
  • Alignment Length: 10

======================================================================
FINAL OUTPUT (without gaps):
======================================================================
Score: 1
Seq1:  HEAGAWGHEE
Seq2:  PAWHEAE
======================================================================

Score Matrix:
======================================================================
                 P     A     W     H     E     A     E
             0    -5   -10   -15   -20   -25   -30   -35
     H      -5    -2    -7   -12    -7   -12   -17   -22
     E     -10    -7    -4    -9    -9    -4    -9    -9
     A     -15   -12    -1    -6   -11    -3    -1    -6
     G     -20   -17    -6    -3    -8    -8    -5    -3
     A     -25   -22   -11    -8    -8    -4    -3    -8
     W     -30   -27   -16    -4    -9    -9     0    -5
     G     -35   -32   -21    -9    -6   -11    -5    -5
     H     -40   -37   -26   -14    -2    -7   -10    -8
     E     -45   -42   -31   -19    -9     1    -4    -5
     E     -50   -47   -36   -24   -14    -4     1     1
======================================================================

======================================================================
COMPARISON SUMMARY
======================================================================
Local alignment finds the best matching region between sequences.
Global alignment aligns the entire sequences end-to-end.
======================================================================
```

## Helper Functions

`parse_fasta_input(fasta_text)`
- Reads and parses sequences in FASTA format

`print_alignment_results(...)`
- Prints alignment results in a detailed and formatted way

## License

This project is open source and available for educational and research purposes.

## Contributing

Contributions are welcome! Please open an Issue or Pull Request for any improvements.

## Notes

- Make sure to enter valid protein sequences (amino acids)
- Default values are recommended for beginners
- Gap penalty can be adjusted as needed (default value: 5)

## Contact & Support

For any inquiries or issues, you can reach out via:

- **LinkedIn**: [Fatma Elnbawy](https://www.linkedin.com/in/fatma-elnbawy)
- **Issues**: Open an issue in the repository

---

**Note**: This tool is designed for educational and research purposes in bioinformatics.


**Fatma Elnbawy**  
[![LinkedIn](https://img.shields.io/badge/LinkedIn-Connect-blue?style=flat&logo=linkedin)]