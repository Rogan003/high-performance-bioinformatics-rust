pub fn extract_all_orfs(parts: Vec<&str>) -> Vec<String> {
    let mut orfs = Vec::new();

    let total_len: usize = parts.iter().map(|s| s.len()).sum();

    let get_byte = |mut idx: usize| -> Option<u8> {
        for part in &parts {
            if idx < part.len() {
                return Some(part.as_bytes()[idx]);
            }
            idx -= part.len();
        }
        None
    };

    let mut i = 0;

    while i + 3 <= total_len {
        if let (Some(b0), Some(b1), Some(b2)) =
            (get_byte(i), get_byte(i + 1), get_byte(i + 2))
        {
            if b0 == b'A' && b1 == b'T' && b2 == b'G' {
                let mut j = i + 3;
                let mut current_orf = String::from("ATG");

                while j + 3 <= total_len {
                    let codon = (
                        get_byte(j),
                        get_byte(j + 1),
                        get_byte(j + 2),
                    );

                    if let (Some(c0), Some(c1), Some(c2)) = codon {
                        // Stop codons
                        if (c0 == b'T' && c1 == b'A' && (c2 == b'A' || c2 == b'G'))
                            || (c0 == b'T' && c1 == b'G' && c2 == b'A')
                        {
                            current_orf.push(c0 as char);
                            current_orf.push(c1 as char);
                            current_orf.push(c2 as char);

                            orfs.push(current_orf);
                            i = j + 3;
                            break;
                        }

                        current_orf.push(c0 as char);
                        current_orf.push(c1 as char);
                        current_orf.push(c2 as char);
                        j += 3;
                    } else {
                        break;
                    }
                }
            } else {
                i += 1;
            }
        } else {
            break;
        }
    }

    orfs
}