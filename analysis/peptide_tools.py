"""서열 하나를 검사하고 pH 7 순전하와 Kyte–Doolittle GRAVY를 계산한다."""
from Bio.SeqUtils.ProtParam import ProteinAnalysis

STANDARD_AA = "ACDEFGHIKLMNPQRSTVWY"
REFERENCE = "AKLEVGSFDAKL"
MUTATIONS = {"variant_K2E": (2, "K", "E"), "variant_E4K": (4, "E", "K"),
             "variant_L3D": (3, "L", "D"), "variant_S7L": (7, "S", "L")}
COLUMNS = ["record_no", "sequence_id", "sequence", "aa_length", "status",
           "K_count", "E_count", "charge_pH7", "gravy"]


def analyze_peptide(sequence_id, raw_sequence):
    sequence = raw_sequence.strip().upper()
    row = {"sequence_id": sequence_id, "sequence": sequence,
           "aa_length": len(sequence), "status": "ok", "K_count": "",
           "E_count": "", "charge_pH7": "", "gravy": ""}
    if not sequence:
        row["status"] = "empty_sequence"
        return row
    if not raw_sequence.isascii():
        row["status"] = "invalid_character"
        return row
    for aa in sequence:
        if aa not in STANDARD_AA:
            row["status"] = "invalid_character"
            return row
    protein = ProteinAnalysis(sequence)
    counts = protein.count_amino_acids()
    row["K_count"] = counts["K"]
    row["E_count"] = counts["E"]
    row["charge_pH7"] = protein.charge_at_pH(7.0)
    row["gravy"] = protein.gravy(scale="KyteDoolitle")
    return row


def validate_design(sequence_id, sequence):
    """이 과제에서 고정한 5종의 ID와 서열 설계를 검사한다."""
    if sequence_id != "reference" and sequence_id not in MUTATIONS:
        return "unknown_id"
    if len(sequence) != len(REFERENCE):
        return "length_mismatch"
    if sequence_id == "reference":
        if sequence != REFERENCE:
            return "reference_mismatch"
        return "ok"
    differences = 0
    for index in range(len(REFERENCE)):
        if sequence[index] != REFERENCE[index]:
            differences += 1
    if differences != 1:
        return "not_single_substitution"
    position, old, new = MUTATIONS[sequence_id]
    if REFERENCE[position - 1] != old or sequence[position - 1] != new:
        return "mutation_label_mismatch"
    return "ok"
