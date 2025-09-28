from Bio.Seq import Seq
from Bio.Align import PairwiseAligner
def global_alignment(seq1, seq2):
    aligner = PairwiseAligner()
    aligner.mode = 'global'
    score = aligner.score(seq1, seq2)
    alignments = aligner.align(seq1, seq2)
    top = alignments[0]
    aligned_seq1 = str(top.seqA)
    aligned_seq2 = str(top.seqB)
    return f"{aligned_seq1}\n{aligned_seq2}\nScore: {score}"
def codon_usage(sequence):
    sequence = sequence.upper().replace(" ", "").replace("\n", "")
    codons = {}
    for i in range(0, len(sequence)-2, 3):
        codon = sequence[i:i+3]
        if len(codon) == 3:
            codons[codon] = codons.get(codon, 0) + 1
    return "\n".join([f"{codon}: {count}" for codon, count in codons.items()])
def transcribe(sequence):
    return str(Seq(sequence).transcribe())
def reverse_complement(sequence):
    return str(Seq(sequence).reverse_complement())
def translate(sequence):
    seq_obj = Seq(sequence)
    protein = seq_obj.translate(to_stop=True)
    return str(protein)
def find_orfs(sequence):
    seq_obj = Seq(sequence)
    orfs = []
    seq_len = len(seq_obj)
    for frame in range(3):
        trans = seq_obj[frame:].translate(to_stop=False)
        current_orf = ""
        in_orf = False
        for aa in trans:
            if aa == 'M':
                in_orf = True
                current_orf = "M"
            elif aa == '*' and in_orf:
                orfs.append(current_orf)
                in_orf = False
                current_orf = ""
            elif in_orf:
                current_orf += aa
    if orfs:
        return "\n".join(orfs)
    else:
        return "No ORFs found."
def predict_secondary_structure(protein_seq):
    # Placeholder secondary structure prediction
    alpha_aa = set(['A', 'L', 'E', 'M', 'Q', 'K', 'H'])
    beta_aa = set(['V', 'I', 'Y', 'F', 'W', 'T'])
    alpha_count = sum([1 for aa in protein_seq if aa in alpha_aa])
    beta_count = sum([1 for aa in protein_seq if aa in beta_aa])
    length = len(protein_seq)
    result = f"Protein length: {length}\n"
    result += f"Alpha-helix-like residues: {alpha_count}\n"
    result += f"Beta-strand-like residues: {beta_count}\n"
    # Naive guess
    if alpha_count > beta_count:
        result += "Likely more alpha-helix content.\n"
    elif beta_count > alpha_count:
        result += "Likely more beta-strand content.\n"
    else:
        result += "Alpha-helix and beta-strand content are similar.\n"
    result += "(For real secondary structure prediction, use tools like DSSP, PSIPRED.)"
    return result