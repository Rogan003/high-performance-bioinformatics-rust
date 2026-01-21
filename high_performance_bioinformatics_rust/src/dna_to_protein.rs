pub fn transcription(dna: &str) -> Result<String, char> {
    let mut rna = String::with_capacity(dna.len());

    for b in dna.bytes() {
        match b {
            b'A' | b'C' | b'G' => rna.push(b as char),
            b'T' => rna.push('U'),
            _ => return Err(b as char),
        }
    }

    Ok(rna)
}

pub fn translation(rna: &str) -> Result<String, String> {
    let mut protein = String::new();
    let bytes = rna.as_bytes();

    if bytes.len() % 3 != 0 {
        return Err(String::from("length is not divisible by 3."));
    }

    for codon in bytes.chunks(3) {
        for &b in codon {
            if !matches!(b, b'U' | b'A' | b'C' | b'G') {
                return Err(String::from("unknown nucleotide in the sequence."));
            }
        }

        // TODO: need to add more codons, probably through a hashmap or something similar
        match codon {
            b"AUG" => protein.push('M'),
            b"UUU" | b"UUC" => protein.push('F'),
            b"UUA" | b"UUG" => protein.push('L'),
            b"UAA" | b"UAG" | b"UGA" => break,
            _ => return Err(String::from("unknown codon in the sequence.")),
        }
    }

    Ok(protein)
}