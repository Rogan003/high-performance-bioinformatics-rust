mod config;
mod dataset_loading;
pub mod model;
mod sequence_alignment;
mod mutation_detection;
mod dna_to_protein;
mod cds_prediction;
mod neural_network;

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

    // let mut training_entries: Vec<model::DatasetEntry> = Vec::new();
    // for i in 5..=10 {
    //     let offset = i * 100;
    //     let url = format!(
    //         "https://datasets-server.huggingface.co/rows?dataset=GustavoHCruz/DNA_coding_regions&config=default&split=train&offset={}&length=100",
    //         offset
    //     );
    //     let batch = dataset_loading::load_dataset_batch(false, &url);
    //     training_entries.extend(batch);
    // }
    let model_path = "nn_model.json";
    // cds_prediction::train_and_save_model(training_entries, model_path, cds_prediction::PredictionMethod::NN);
    
    let predicted_orfs = cds_prediction::predict_cds(&target_dataset_entry.sequence, model_path, cds_prediction::PredictionMethod::NN);
    for orf in predicted_orfs {
        let rna = dna_to_protein::transcription(&orf).unwrap_or_else(
            |err| panic!("Invalid DNA nucleotide found in sequence: {err}")
        );
        let protein = dna_to_protein::translation(&rna).unwrap_or_else(|err| panic!("Invalid RNA sequence: {err}"));
        println!("{}", protein);
    }

}
