// if there was no validation of the dna, this one-liner could be used: dna.replace("T", "U")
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
    let bytes = rna.as_bytes();

    if bytes.len() % 3 != 0 {
        return Err(String::from("length is not divisible by 3."));
    }

    if !(bytes.len() >= 3 &&  matches!(&bytes[..3], b"AUG" | b"UUG" | b"GUG")) {
        return Err(String::from("start codon is missing."));
    }

    if !matches!(&bytes[bytes.len() - 3..], b"UAA" | b"UAG" | b"UGA") {
        return Err(String::from("stop codon is missing."));
    }

    let mut protein = String::from("M");

    for codon in bytes[3..].chunks(3) {
        for &b in codon {
            if !matches!(b, b'U' | b'A' | b'C' | b'G') {
                return Err(String::from("unknown nucleotide in the sequence."));
            }
        }

        match codon {
            b"UUU" | b"UUC" => protein.push('F'),
            b"UUA" | b"UUG" | b"CUU" | b"CUC" | b"CUA" | b"CUG" => protein.push('L'),
            b"AUU" | b"AUC" | b"AUA" => protein.push('I'),
            b"AUG" => protein.push('M'),
            b"GUU" | b"GUC" | b"GUA" | b"GUG" => protein.push('V'),
            b"UCU" | b"UCC" | b"UCA" | b"UCG" | b"AGU" | b"AGC" => protein.push('S'),
            b"CCU" | b"CCC" | b"CCA" | b"CCG" => protein.push('P'),
            b"ACU" | b"ACC" | b"ACA" | b"ACG" => protein.push('T'),
            b"GCU" | b"GCC" | b"GCA" | b"GCG" => protein.push('A'),
            b"UAU" | b"UAC" => protein.push('Y'),
            b"CAU" | b"CAC" => protein.push('H'),
            b"CAA" | b"CAG" => protein.push('Q'),
            b"AAU" | b"AAC" => protein.push('N'),
            b"AAA" | b"AAG" => protein.push('K'),
            b"GAU" | b"GAC" => protein.push('D'),
            b"GAA" | b"GAG" => protein.push('E'),
            b"UGU" | b"UGC" => protein.push('C'),
            b"UGG" => protein.push('W'),
            b"CGU" | b"CGC" | b"CGA" | b"CGG" | b"AGA" | b"AGG" => protein.push('R'),
            b"GGU" | b"GGC" | b"GGA" | b"GGG" => protein.push('G'),
            b"UAA" | b"UAG" | b"UGA" => break, // stop codons
            _ => return Err(String::from("unknown codon in the sequence.")),
        }
    }

    Ok(protein)
}