mod config;
mod dataset_loading;
pub mod model;
mod sequence_alignment;
mod mutation_detection;
mod dna_to_protein;
mod cds_prediction;

fn main() {
    let config = config::load_config("../config.json");

    let target_dataset_entry = dataset_loading::load_dataset(config.target_dna_sequence.is_local, &config.target_dna_sequence.path);
    let query_dataset_entry = dataset_loading::load_dataset(config.query_dna_sequence.is_local, &config.query_dna_sequence.path);

    println!("{}", target_dataset_entry.sequence);
    println!("\n");
    println!("{}", query_dataset_entry.sequence);

    let aligned_dnas = sequence_alignment::align_dnas(&target_dataset_entry.sequence, &query_dataset_entry.sequence, config.is_alignment_global);
    println!("{}", aligned_dnas.query);

    for mutation in mutation_detection::detect_mutations(&aligned_dnas.target, &aligned_dnas.query) {
        println!("{:?}", mutation);
    }

    let exon_slices: String = target_dataset_entry
        .exons
        .iter()
        .map(|e| e.sequence.as_str())
        .collect();
    let slices = cds_prediction::extract_all_orfs(&exon_slices);
    for &slice in slices.iter() {
        let rna = dna_to_protein::transcription(slice).unwrap_or_else(
            |err| panic!("Invalid DNA nucleotide found in sequence: {err}")
        );
        let protein = dna_to_protein::translation(&rna).unwrap_or_else(|err| panic!("Invalid RNA sequence: {err}"));
        println!("{}", protein);
    }

}
