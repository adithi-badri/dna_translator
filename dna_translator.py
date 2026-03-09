CODON_TABLE = {
    # Phenylalanine
    "UUU": "F", "UUC": "F",
    # Leucine
    "UUA": "L", "UUG": "L", "CUU": "L", "CUC": "L", "CUA": "L", "CUG": "L",
    # Isoleucine
    "AUU": "I", "AUC": "I", "AUA": "I",
    # Methionine (Start)
    "AUG": "M",
    # Valine
    "GUU": "V", "GUC": "V", "GUA": "V", "GUG": "V",
    # Serine
    "UCU": "S", "UCC": "S", "UCA": "S", "UCG": "S", "AGU": "S", "AGC": "S",
    # Proline
    "CCU": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    # Threonine
    "ACU": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    # Alanine
    "GCU": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    # Tyrosine
    "UAU": "Y", "UAC": "Y",
    # Histidine
    "CAU": "H", "CAC": "H",
    # Glutamine
    "CAA": "Q", "CAG": "Q",
    # Asparagine
    "AAU": "N", "AAC": "N",
    # Lysine
    "AAA": "K", "AAG": "K",
    # Aspartic acid
    "GAU": "D", "GAC": "D",
    # Glutamic acid
    "GAA": "E", "GAG": "E",
    # Cysteine
    "UGU": "C", "UGC": "C",
    # Tryptophan
    "UGG": "W",
    # Arginine
    "CGU": "R", "CGC": "R", "CGA": "R", "CGG": "R", "AGA": "R", "AGG": "R",
    # Glycine
    "GGU": "G", "GGC": "G", "GGA": "G", "GGG": "G",
    # Stop codons
    "UAA": "*", "UAG": "*", "UGA": "*",
}

START_CODON = "AUG"
STOP_CODONS = {"UAA", "UAG", "UGA"}


AA_FULL_NAME = {
    "A": "Alanine",
    "R": "Arginine",
    "N": "Asparagine",
    "D": "Aspartic acid",
    "C": "Cysteine",
    "Q": "Glutamine",
    "E": "Glutamic acid",
    "G": "Glycine",
    "H": "Histidine",
    "I": "Isoleucine",
    "L": "Leucine",
    "K": "Lysine",
    "M": "Methionine",
    "F": "Phenylalanine",
    "P": "Proline",
    "S": "Serine",
    "T": "Threonine",
    "W": "Tryptophan",
    "Y": "Tyrosine",
    "V": "Valine",
}


def validate_dna(dna: str) -> str:
    """Validate and normalize a DNA sequence.

    Returns the cleaned, uppercased DNA string or raises ValueError if invalid characters are present.
    """
    cleaned = dna.strip().replace(" ", "").upper()
    if not cleaned:
        raise ValueError("DNA sequence cannot be empty.")

    valid = {"A", "T", "C", "G"}
    invalid_chars = sorted({ch for ch in cleaned if ch not in valid})
    if invalid_chars:
        raise ValueError(f"Invalid DNA characters found: {', '.join(invalid_chars)}. Allowed: A, T, C, G.")
    return cleaned


def dna_to_rna(dna: str) -> str:
    """Transcribe DNA to RNA by replacing T with U."""
    return dna.replace("T", "U")


def translate_rna(rna: str) -> tuple[str, dict[str, int]]:
    """Translate an RNA sequence into a protein sequence.

    Returns (protein_string, codon_counts_dict).
    Uses '*' for stop codons and stops translation at the first stop.
    """
    protein = []
    codon_counts: dict[str, int] = {}

    # Iterate in steps of 3; ignore trailing bases if length not multiple of 3
    for i in range(0, len(rna) - 2, 3):
        codon = rna[i:i + 3]
        if len(codon) < 3:
            break

        codon_counts[codon] = codon_counts.get(codon, 0) + 1
        aa = CODON_TABLE.get(codon, "?")

        # Mark stop codon and end translation
        if codon in STOP_CODONS:
            protein.append("*")
            break

        protein.append(aa)

    return "".join(protein), codon_counts


def protein_to_full_names(protein: str) -> str:
    """Convert a single-letter protein string to full amino acid names."""
    names: list[str] = []
    for aa in protein:
        if aa == "*":
            names.append("Stop")
        else:
            names.append(AA_FULL_NAME.get(aa, "?"))
    return "-".join(names)


def format_codon_line(rna: str) -> str:
    """Return a string showing codons with start/stop highlighted."""
    parts: list[str] = []
    for i in range(0, len(rna) - 2, 3):
        codon = rna[i:i + 3]
        if codon == START_CODON:
            parts.append(f"[START:{codon}]")
        elif codon in STOP_CODONS:
            parts.append(f"[STOP:{codon}]")
        else:
            parts.append(codon)
    return " ".join(parts)


def main() -> None:
    print("DNA → Protein Translator")
    print("------------------------")
    dna = input("Enter a DNA sequence (A/T/C/G): ")

    try:
        dna = validate_dna(dna)
    except ValueError as e:
        print(f"Error: {e}")
        return

    rna = dna_to_rna(dna)
    protein, codon_counts = translate_rna(rna)
    full_protein = protein_to_full_names(protein)

    print("\nResults")
    print("-------")
    print(f"DNA: {dna}")
    print(f"RNA: {rna}")
    print(f"Codons: {format_codon_line(rna)}")
    print(f"Protein (single-letter, * = stop): {protein}")
    print(f"Protein (full names): {full_protein}")

    if codon_counts:
        print("\nCodon frequency (in the translated region):")
        for codon, count in sorted(codon_counts.items()):
            mark = ""
            if codon == START_CODON:
                mark = " (start)"
            elif codon in STOP_CODONS:
                mark = " (stop)"
            print(f"  {codon}: {count}{mark}")


if __name__ == "__main__":
    main()

