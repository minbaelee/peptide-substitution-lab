from peptide_tools import analyze_peptide

ref = analyze_peptide("reference", "AKLEVGSFDAKL")
mut = analyze_peptide("K2E", "AELEVGSFDAKL")
assert ref["status"] == "ok"
assert (ref["aa_length"], ref["K_count"], ref["E_count"]) == (12, 2, 1)
assert abs(mut["gravy"] - ref["gravy"] - 0.4 / 12) < 1e-12
assert mut["charge_pH7"] < ref["charge_pH7"]
assert analyze_peptide("empty", "")["status"] == "empty_sequence"
invalid = analyze_peptide("invalid", "AKX")
assert invalid["status"] == "invalid_character" and invalid["gravy"] == ""
print("PASS: Step 1 normal, composition, GRAVY delta, charge direction, empty, invalid")
print("Reference:", ref)
print("K2E:", mut)
