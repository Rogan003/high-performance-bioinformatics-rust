mod config;
mod dataset_loading;
pub mod model;
mod sequence_alignment;

fn main() {
    let config = config::load_config("../config.json");

    let target_dataset_entry = dataset_loading::load_dataset(config.target_dna_sequence.is_local, &config.target_dna_sequence.path);
    let query_dataset_entry = dataset_loading::load_dataset(config.query_dna_sequence.is_local, &config.query_dna_sequence.path);

    println!("{}", target_dataset_entry.sequence);
    println!("\n");
    println!("{}", query_dataset_entry.sequence);

    if config.is_alignment_global {
        println!("{}", sequence_alignment::needleman_wunsch(&target_dataset_entry.sequence, &query_dataset_entry.sequence).target)
    } else {

    }
}
