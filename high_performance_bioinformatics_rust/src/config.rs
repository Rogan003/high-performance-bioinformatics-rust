use serde::Deserialize;
use crate::cds_prediction::PredictionMethod;

#[derive(Debug, Deserialize)]
pub struct Config {
    pub target_dna_sequence: DNASequenceSource,
    pub query_dna_sequence: DNASequenceSource,
    pub is_alignment_global: bool,
    pub execution_mode: String,
    pub num_threads: usize,
    pub pipeline: PipelineConfig,
    pub visualization: VisualizationConfig,
}

#[derive(Debug, Deserialize)]
pub struct PipelineConfig {
    pub run_alignment: bool,
    pub run_mutation_detection: bool,
    pub run_cds_prediction: bool,
    pub cds_prediction_method: PredictionMethod,
    pub train_model: bool,
    pub model_path: String,
    pub run_transcription_translation: bool,
}

#[derive(Debug, Deserialize)]
pub struct VisualizationConfig {
    pub enabled: bool,
    pub output_dir: String,
    pub plot_mutations: bool,
    pub plot_cds: bool,
}

#[derive(Debug, Deserialize)]
pub struct DNASequenceSource {
    pub path: String,
    pub is_local: bool,
}

pub fn load_config(path: &str) -> Config {
    let config_file = std::fs::read_to_string(path).expect("Failed to read config file");
    serde_json::from_str(&config_file).expect("Failed to parse config file")
}