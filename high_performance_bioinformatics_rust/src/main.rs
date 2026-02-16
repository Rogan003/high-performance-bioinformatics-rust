mod config;
mod dataset_loading;
pub mod model;
mod sequence_alignment;
mod mutation_detection;
mod dna_to_protein;
mod cds_prediction;
mod neural_network;
mod visualization;

fn main() {
    let config = config::load_config("../config.json");

    let target_dataset_entry = dataset_loading::load_dataset(config.target_dna_sequence.is_local, &config.target_dna_sequence.path);

    let query_dataset_entry = if config.pipeline.run_alignment {
        Some(dataset_loading::load_dataset(config.query_dna_sequence.is_local, &config.query_dna_sequence.path))
    } else {
        None
    };

    println!("Target Sequence: {}", target_dataset_entry.sequence);
    if let Some(ref query) = query_dataset_entry {
        println!("\nQuery Sequence: {}", query.sequence);
    }

    let aligned_dnas = if config.pipeline.run_alignment {
        if let Some(ref query) = query_dataset_entry {
            let aligned = sequence_alignment::align_dnas(&target_dataset_entry.sequence, &query.sequence, config.is_alignment_global);
            println!("\nAligned Query: {}", aligned.query);
            Some(aligned)
        } else { None }
    } else { None };

    let mutations = if config.pipeline.run_mutation_detection {
        if let Some(ref aligned) = aligned_dnas {
            let muts = mutation_detection::detect_mutations(&aligned.target, &aligned.query);
            for mutation in &muts {
                println!("{:?}", mutation);
            }
            Some(muts)
        } else { None }
    } else { None };

    if config.visualization.enabled && config.visualization.plot_mutations {
        if let Some(ref muts) = mutations {
            let output = format!("{}/mutations.png", config.visualization.output_dir);
            if let Err(e) = visualization::plot_mutation_distribution(muts, target_dataset_entry.sequence.len(), &output) {
                eprintln!("Failed to plot mutations: {}", e);
            } else {
                println!("Mutation plot saved to {}", output);
            }
        }
    }

    if config.pipeline.train_model {
        println!("Starting model training...");
        let mut training_entries: Vec<model::DatasetEntry> = Vec::new();
        for i in 5..=10 {
            let offset = i * 100;
            let url = format!(
                "https://datasets-server.huggingface.co/rows?dataset=GustavoHCruz/DNA_coding_regions&config=default&split=train&offset={}&length=100",
                offset
            );
            let batch = dataset_loading::load_dataset_batch(false, &url);
            training_entries.extend(batch);
        }
        cds_prediction::train_and_save_model(training_entries, &config.pipeline.model_path, config.pipeline.cds_prediction_method);
        println!("Model trained and saved to {}", config.pipeline.model_path);
    } else {
        if config.pipeline.run_cds_prediction && !std::path::Path::new(&config.pipeline.model_path).exists() {
            println!("Model file not found. Training a basic model for demonstration...");
            let training_entries = vec![target_dataset_entry.clone()];
            cds_prediction::train_and_save_model(training_entries, &config.pipeline.model_path, config.pipeline.cds_prediction_method);
        }
    }

    let predicted_orfs = if config.pipeline.run_cds_prediction {
        let orfs = cds_prediction::predict_cds(&target_dataset_entry.sequence, &config.pipeline.model_path, config.pipeline.cds_prediction_method);
        println!("\nPredicted ORFs count: {}", orfs.len());
        
        // Visualization of CDS regions
        if config.visualization.enabled && config.visualization.plot_cds {
            let output = format!("{}/cds_regions.png", config.visualization.output_dir);
            if let Err(e) = visualization::plot_cds_regions(target_dataset_entry.sequence.len(), &orfs, &target_dataset_entry.sequence, &output) {
                eprintln!("Failed to plot CDS regions: {}", e);
            } else {
                println!("CDS regions plot saved to {}", output);
            }
        }
        Some(orfs)
    } else { None };

    if config.pipeline.run_transcription_translation {
        if let Some(orfs) = predicted_orfs {
            println!("\nTranslating Predicted ORFs to Proteins:");
            for orf in orfs {
                let rna = dna_to_protein::transcription(&orf).unwrap_or_else(
                    |err| panic!("Invalid DNA nucleotide found in sequence: {err}")
                );
                let protein = dna_to_protein::translation(&rna).unwrap_or_else(|err| panic!("Invalid RNA sequence: {err}"));
                println!("{}", protein);
            }
        }
    }
}
