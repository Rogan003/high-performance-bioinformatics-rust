mod config;
mod dataset_loading;
pub mod model;
mod sequence_alignment;
mod sequence_alignment_parallel;
mod mutation_detection;
mod dna_to_protein;
mod cds_prediction;
mod neural_network;
mod visualization;
mod sequential_pipeline;
mod parallel_pipeline;

fn main() {
    let config = config::load_config("../config.json");

    rayon::ThreadPoolBuilder::new()
        .num_threads(config.num_threads)
        .build_global()
        .unwrap_or_else(|_| {
            panic!("Failed to initialize thread pool");
        });

    if config.execution_mode == "parallel" {
        println!("Running in PARALLEL mode with {} threads", config.num_threads);
        parallel_pipeline::run(&config);
    } else {
        println!("Running in SEQUENTIAL mode");
        sequential_pipeline::run(&config);
    }
}
