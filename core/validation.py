def validate_sequence(seq, residue_props):
    """Validate a peptide sequence against known residue types."""
    seq = seq.strip().upper()
    if not seq:
        return "Sequence cannot be empty."
    if len(seq) < 2:
        return "Sequence must contain at least 2 residues."
    unknown = sorted({aa for aa in seq if aa not in residue_props})
    if unknown:
        return "Unknown residue types in sequence: " + ", ".join(repr(a) for a in unknown)
    return None