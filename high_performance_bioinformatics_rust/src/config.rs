use serde::Deserialize;

#[derive(Debug, Deserialize)]
pub struct Config {
    pub target_dna_sequence: DNASequenceSource,
    pub query_dna_sequence: DNASequenceSource,
    #[serde(rename = "is_alignment_global")]
    pub _is_alignment_global: bool,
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