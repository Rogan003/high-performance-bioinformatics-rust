mod config;
mod dataset_loading;
pub mod model;
mod sequence_alignment;
mod mutation_detection;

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
}
