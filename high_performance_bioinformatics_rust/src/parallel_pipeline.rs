use std::time::Instant;
use rayon::prelude::*;
use crate::config::Config;
use crate::dataset_loading;
use crate::sequence_alignment_parallel;
use crate::mutation_detection;
use crate::visualization;
use crate::cds_prediction;
use crate::dna_to_protein;
use crate::model;

pub fn run(config: &Config) {
    let start_time = Instant::now();

    println!("Loading datasets in parallel...");
    let (target_dataset_entry, query_dataset_entry) = rayon::join(
        || dataset_loading::load_dataset(config.target_dna_sequence.is_local, &config.target_dna_sequence.path),
        || if config.pipeline.run_alignment {
            Some(dataset_loading::load_dataset(config.query_dna_sequence.is_local, &config.query_dna_sequence.path))
        } else {
            None
        }
    );

    println!("Target Sequence: {}", target_dataset_entry.sequence);
    if let Some(query) = &query_dataset_entry {
        println!("\nQuery Sequence: {}", query.sequence);
    }

    println!("\nStarting Alignment and CDS Prediction in parallel...");
    
    let ((aligned_dnas, mutations), predicted_orfs) = rayon::join(
        || {
            let aligned = if config.pipeline.run_alignment {
                if let Some(query) = &query_dataset_entry {
                    println!("Starting Parallel DNA alignment...");
                    let alignment_start = Instant::now();
                    let aligned = sequence_alignment_parallel::align_dnas(&target_dataset_entry.sequence, &query.sequence, config.is_alignment_global);
                    println!("Parallel Alignment completed in {:.2?}", alignment_start.elapsed());
                    Some(aligned)
                } else { None }
            } else { None };

            let muts = if config.pipeline.run_mutation_detection {
                if let Some(aligned) = &aligned {
                    println!("Detecting mutations in parallel...");
                    let muts = mutation_detection::detect_mutations_parallel(&aligned.target, &aligned.query);
                    Some(muts)
                } else { None }
            } else { None };
            (aligned, muts)
        },
        || {
            if config.pipeline.train_model || (config.pipeline.run_cds_prediction && !std::path::Path::new(&config.pipeline.model_path).exists()) {
                println!("Starting parallel model training...");
                let training_start = Instant::now();
                let training_entries: Vec<model::DatasetEntry> = (5..=10)
                    .into_par_iter()
                    .flat_map(|i| {
                        let offset = i * 100;
                        let url = format!(
                            "https://datasets-server.huggingface.co/rows?dataset=GustavoHCruz/DNA_coding_regions&config=default&split=train&offset={}&length=100",
                            offset
                        );
                        dataset_loading::load_dataset_batch(false, &url)
                    })
                    .collect();
                
                cds_prediction::train_and_save_model(training_entries, &config.pipeline.model_path, config.pipeline.cds_prediction_method);
                println!("Model trained and saved in {:.2?}", training_start.elapsed());
            }

            if config.pipeline.run_cds_prediction {
                println!("Predicting CDS in parallel...");
                Some(cds_prediction::predict_cds_parallel(&target_dataset_entry.sequence, &config.pipeline.model_path, config.pipeline.cds_prediction_method))
            } else {
                None
            }
        }
    );

    if let Some(aligned) = &aligned_dnas {
         println!("\nAligned Query: {}", aligned.query);
    }

    if let Some(muts) = &mutations {
        println!("Detected {} mutations", muts.len());
        for mutation in muts {
            println!("{:?}", mutation);
        }
    }

    println!("\nStarting Visualization in parallel...");
    rayon::scope(|s| {
        if config.visualization.enabled && config.visualization.plot_mutations {
            if let Some(muts) = &mutations {
                let output = format!("{}/mutations_parallel.png", config.visualization.output_dir);
                let target_len = target_dataset_entry.sequence.len();
                s.spawn(move |_| {
                    if let Err(e) = visualization::plot_mutation_distribution(muts, target_len, &output) {
                        eprintln!("Failed to plot mutations: {}", e);
                    } else {
                        println!("Mutation plot saved to {}", output);
                    }
                });
            }
        }

        if config.visualization.enabled && config.visualization.plot_cds {
            if let Some(orfs) = &predicted_orfs {
                let output = format!("{}/cds_regions_parallel.png", config.visualization.output_dir);
                let target_len = target_dataset_entry.sequence.len();
                let seq = target_dataset_entry.sequence.clone();
                s.spawn(move |_| {
                    if let Err(e) = visualization::plot_cds_regions(target_len, orfs, &seq, &output) {
                        eprintln!("Failed to plot CDS regions: {}", e);
                    } else {
                        println!("CDS regions plot saved to {}", output);
                    }
                });
            }
        }
    });

    if config.pipeline.run_transcription_translation {
        if let Some(orfs) = predicted_orfs {
            println!("\nTranslating Predicted ORFs to Proteins in parallel:");
            let proteins: Vec<String> = orfs.into_par_iter()
                .map(|orf| {
                    let rna = dna_to_protein::transcription(&orf).unwrap_or_else(|_| String::new());
                    dna_to_protein::translation(&rna).unwrap_or_else(|_| String::new())
                })
                .filter(|p| !p.is_empty())
                .collect();
            
            for protein in proteins {
                println!("{}", protein);
            }
        }
    }

    println!("\nParallel Pipeline completed in {:.2?}", start_time.elapsed());
}