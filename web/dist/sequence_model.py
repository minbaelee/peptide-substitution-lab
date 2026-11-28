"""Generate illustrative coordinates for a standard linear L-peptide."""
from io import StringIO

from Bio.PDB import PDBIO
from Bio.PDB.PICIO import read_PIC_seq
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

BACKBONES = {"extended": (-120.0, 130.0), "helix": (-60.0, -45.0)}


def sequence_model(sequence, backbone):
    sequence = "".join(sequence.split()).upper()
    if not 1 <= len(sequence) <= 200 or any(aa not in "ACDEFGHIKLMNPQRSTVWY" for aa in sequence):
        raise ValueError("표준 아미노산 한 글자 기호로 1~200잔기를 입력하세요.")
    if backbone not in BACKBONES:
        raise ValueError("골격 형태를 선택하세요.")
    phi, psi = BACKBONES[backbone]
    structure = read_PIC_seq(SeqRecord(Seq(sequence), id="DEMO", description=""))
    for residue in structure.get_residues():
        internal = residue.internal_coord
        for name, value in (("phi", phi), ("psi", psi), ("omg", 180.0)):
            if internal.pick_angle(name) is not None:
                internal.set_angle(name, value)
    structure.internal_to_atom_coordinates()
    output = StringIO()
    writer = PDBIO()
    writer.set_structure(structure)
    writer.save(output)
    return output.getvalue()
