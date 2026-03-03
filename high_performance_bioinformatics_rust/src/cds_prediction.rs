use crate::model::DatasetEntry;
use crate::neural_network::{NeuralNetwork, Activation};
use serde::{Deserialize, Serialize};
use indicatif::{ProgressBar, ProgressStyle};
use std::fs::File;
use std::io::{BufReader, BufWriter};
use rayon::prelude::*;

#[derive(Serialize, Deserialize, Debug, Clone, Copy)]
pub enum PredictionMethod {
    HMM,
    NN,
}

#[derive(Serialize, Deserialize, Debug)]
struct HMM {
    transition_probs: [[f64; 2]; 2], // 0: Intron, 1: Exon
    emission_probs: [[f64; 4]; 2],   // 0: A, 1: C, 2: G, 3: T
    start_probs: [f64; 2],
}

impl HMM {
    fn new() -> Self {
        HMM {
            transition_probs: [[0.5, 0.5], [0.5, 0.5]],
            emission_probs: [[0.25; 4]; 2],
            start_probs: [0.5, 0.5],
        }
    }

    fn nucleotide_to_idx(n: u8) -> usize {
        match n {
            b'A' => 0,
            b'C' => 1,
            b'G' => 2,
            b'T' => 3,
            _ => 0, // Should not happen with clean data
        }
    }

    fn train(entries: &Vec<DatasetEntry>) -> Self {
        let mut hmm = HMM::new();

        // Initialize with supervised counts for better start
        let mut transition_counts = [[1.0; 2]; 2]; // Pseudocounts
        let mut emission_counts = [[1.0; 4]; 2];
        let mut start_counts = [1.0; 2];

        for entry in entries {
            let seq = entry.sequence.as_bytes();
            if seq.is_empty() { continue; }
            
            // Labels: 1 for Exon, 0 for Intron
            let mut labels = vec![0; seq.len()];
            for exon in &entry.exons {
                for i in exon.start..exon.end {
                    if i < labels.len() {
                        labels[i] = 1;
                    }
                }
            }

            start_counts[labels[0]] += 1.0;
            for i in 0..labels.len() - 1 {
                transition_counts[labels[i]][labels[i+1]] += 1.0;
                emission_counts[labels[i]][Self::nucleotide_to_idx(seq[i])] += 1.0;
            }
            emission_counts[labels[labels.len()-1]][Self::nucleotide_to_idx(seq[labels.len()-1])] += 1.0;
        }

        // Normalize initial estimates
        let s_sum: f64 = start_counts.iter().sum();
        for i in 0..2 { hmm.start_probs[i] = start_counts[i] / s_sum; }
        for i in 0..2 {
            let t_sum: f64 = transition_counts[i].iter().sum();
            for j in 0..2 { hmm.transition_probs[i][j] = transition_counts[i][j] / t_sum; }
            let e_sum: f64 = emission_counts[i].iter().sum();
            for j in 0..4 { hmm.emission_probs[i][j] = emission_counts[i][j] / e_sum; }
        }

        let all_sequences: Vec<&[u8]> = entries.iter().map(|e| e.sequence.as_bytes()).collect();

        // Baum-Welch implementation (semi-supervised fine-tuning)
        for _iteration in 0..5 {
            let mut new_transition_counts = [[0.0; 2]; 2];
            let mut new_emission_counts = [[0.0; 4]; 2];
            let mut new_start_counts = [0.0; 2];

            for seq in &all_sequences {
                let t = seq.len();
                if t == 0 { continue; }

                // Forward algorithm
                let mut alpha = vec![[0.0; 2]; t];
                for i in 0..2 {
                    alpha[0][i] = hmm.start_probs[i] * hmm.emission_probs[i][Self::nucleotide_to_idx(seq[0])];
                }
                for k in 1..t {
                    for j in 0..2 {
                        let mut sum = 0.0;
                        for i in 0..2 {
                            sum += alpha[k-1][i] * hmm.transition_probs[i][j];
                        }
                        alpha[k][j] = sum * hmm.emission_probs[j][Self::nucleotide_to_idx(seq[k])];
                    }
                    // Normalize to prevent underflow
                    let sum: f64 = alpha[k].iter().sum();
                    if sum > 0.0 {
                        for i in 0..2 { alpha[k][i] /= sum; }
                    }
                }

                // Backward algorithm
                let mut beta = vec![[0.0; 2]; t];
                for i in 0..2 { beta[t-1][i] = 1.0; }
                for k in (0..t-1).rev() {
                    for i in 0..2 {
                        let mut sum = 0.0;
                        for j in 0..2 {
                            sum += hmm.transition_probs[i][j] * hmm.emission_probs[j][Self::nucleotide_to_idx(seq[k+1])] * beta[k+1][j];
                        }
                        beta[k][i] = sum;
                    }
                    // Normalize
                    let sum: f64 = beta[k].iter().sum();
                    if sum > 0.0 {
                        for i in 0..2 { beta[k][i] /= sum; }
                    }
                }

                // E-step
                let mut gamma = vec![[0.0; 2]; t];
                for k in 0..t {
                    let mut sum = 0.0;
                    for i in 0..2 {
                        gamma[k][i] = alpha[k][i] * beta[k][i];
                        sum += gamma[k][i];
                    }
                    if sum > 0.0 {
                        for i in 0..2 { gamma[k][i] /= sum; }
                    }
                }

                let mut xi = vec![[[0.0; 2]; 2]; t - 1];
                for k in 0..t-1 {
                    let mut sum = 0.0;
                    for i in 0..2 {
                        for j in 0..2 {
                            xi[k][i][j] = alpha[k][i] * hmm.transition_probs[i][j] * hmm.emission_probs[j][Self::nucleotide_to_idx(seq[k+1])] * beta[k+1][j];
                            sum += xi[k][i][j];
                        }
                    }
                    if sum > 0.0 {
                        for i in 0..2 {
                            for j in 0..2 { xi[k][i][j] /= sum; }
                        }
                    }
                }

                // Accumulate counts
                for i in 0..2 {
                    new_start_counts[i] += gamma[0][i];
                    for k in 0..t-1 {
                        for j in 0..2 {
                            new_transition_counts[i][j] += xi[k][i][j];
                        }
                    }
                    for k in 0..t {
                        new_emission_counts[i][Self::nucleotide_to_idx(seq[k])] += gamma[k][i];
                    }
                }
            }

            // M-step
            let start_sum: f64 = new_start_counts.iter().sum();
            for i in 0..2 { hmm.start_probs[i] = new_start_counts[i] / start_sum; }

            for i in 0..2 {
                let trans_sum: f64 = new_transition_counts[i].iter().sum();
                for j in 0..2 {
                    hmm.transition_probs[i][j] = if trans_sum > 0.0 { new_transition_counts[i][j] / trans_sum } else { 0.5 };
                }
                let emiss_sum: f64 = new_emission_counts[i].iter().sum();
                for j in 0..4 {
                    hmm.emission_probs[i][j] = if emiss_sum > 0.0 { new_emission_counts[i][j] / emiss_sum } else { 0.25 };
                }
            }
        }
        hmm
    }

    fn save(&self, path: &str) {
        let file = File::create(path).expect("Failed to create model file");
        let writer = BufWriter::new(file);
        serde_json::to_writer(writer, self).expect("Failed to serialize model");
    }

    fn load(path: &str) -> Self {
        let file = File::open(path).expect("Failed to open model file");
        let reader = BufReader::new(file);
        serde_json::from_reader(reader).expect("Failed to deserialize model")
    }

    fn viterbi(&self, seq: &str) -> Vec<usize> {
        let bytes = seq.as_bytes();
        let t = bytes.len();
        if t == 0 { return vec![]; }

        let mut delta = vec![[0.0; 2]; t];
        let mut psi = vec![[0; 2]; t];

        for i in 0..2 {
            delta[0][i] = self.start_probs[i].ln() + self.emission_probs[i][Self::nucleotide_to_idx(bytes[0])].ln();
        }

        for k in 1..t {
            for j in 0..2 {
                let mut max_val = f64::NEG_INFINITY;
                let mut max_state = 0;
                for i in 0..2 {
                    let val = delta[k-1][i] + self.transition_probs[i][j].ln();
                    if val > max_val {
                        max_val = val;
                        max_state = i;
                    }
                }
                delta[k][j] = max_val + self.emission_probs[j][Self::nucleotide_to_idx(bytes[k])].ln();
                psi[k][j] = max_state;
            }
        }

        let mut states = vec![0; t];
        if delta[t-1][0] > delta[t-1][1] {
            states[t-1] = 0;
        } else {
            states[t-1] = 1;
        }

        for k in (0..t-1).rev() {
            states[k] = psi[k+1][states[k+1]];
        }

        states
    }
}

pub fn train_and_save_model(entries: Vec<DatasetEntry>, path: &str, method: PredictionMethod) {
    match method {
        PredictionMethod::HMM => {
            let hmm = HMM::train(&entries);
            hmm.save(path);
        }
        PredictionMethod::NN => {
            let mut nn = NeuralNetwork::new(0.01);
            let window_size = 10;
            nn.add_layer(window_size * 4, 16, Activation::Relu);
            nn.add_layer(16, 8, Activation::Relu);
            nn.add_layer(8, 1, Activation::Sigmoid);

            let total_steps: usize = entries.iter()
                .map(|e| if e.sequence.len() >= window_size { e.sequence.len() - window_size } else { 0 })
                .sum();
            
            let pb = ProgressBar::new((total_steps * 5) as u64);
            pb.set_style(ProgressStyle::default_bar()
                .template("{spinner:.green} [{elapsed_precise}] [{bar:40.cyan/blue}] {pos}/{len} ({eta})")
                .unwrap()
                .progress_chars("#>-"));

            for _epoch in 0..5 {
                for entry in &entries {
                    let seq = entry.sequence.as_bytes();
                    if seq.len() < window_size { continue; }

                    let mut labels = vec![0.0; seq.len()];
                    for exon in &entry.exons {
                        for i in exon.start..exon.end {
                            if i < labels.len() { labels[i] = 1.0; }
                        }
                    }

                    let mut input = [0.0; 40];
                    for i in 0..seq.len() - window_size {
                        for j in 0..window_size {
                            let one_hot = match seq[i + j] {
                                b'A' => [1.0, 0.0, 0.0, 0.0],
                                b'C' => [0.0, 1.0, 0.0, 0.0],
                                b'G' => [0.0, 0.0, 1.0, 0.0],
                                b'T' => [0.0, 0.0, 0.0, 1.0],
                                _ => [0.0, 0.0, 0.0, 0.0],
                            };
                            input[j * 4..(j + 1) * 4].copy_from_slice(&one_hot);
                        }
                        let target = [labels[i + window_size / 2]];
                        nn.train(&input, &target);
                        pb.inc(1);
                    }
                }
            }
            pb.finish_with_message("Training complete");
            nn.save(path);
        }
    }
}

pub fn predict_cds(dna: &str, model_path: &str, method: PredictionMethod) -> (Vec<String>, Vec<usize>) {
    let states = match method {
        PredictionMethod::HMM => {
            let hmm = HMM::load(model_path);
            hmm.viterbi(dna)
        }
        PredictionMethod::NN => {
            let nn = NeuralNetwork::load(model_path);
            let window_size = 10;
            let bytes = dna.as_bytes();
            let mut labels = vec![0; bytes.len()];
            
            if bytes.len() >= window_size {
                let mut input = vec![0.0; window_size * 4];
                for i in 0..bytes.len() - window_size {
                    for j in 0..window_size {
                        let one_hot = match bytes[i + j] {
                            b'A' => [1.0, 0.0, 0.0, 0.0],
                            b'C' => [0.0, 1.0, 0.0, 0.0],
                            b'G' => [0.0, 0.0, 1.0, 0.0],
                            b'T' => [0.0, 0.0, 0.0, 1.0],
                            _ => [0.0, 0.0, 0.0, 0.0],
                        };
                        input[j * 4..(j + 1) * 4].copy_from_slice(&one_hot);
                    }
                    let output = nn.feed_forward(&input);
                    if output[0] > 0.5 {
                        labels[i + window_size / 2] = 1;
                    }
                }
            }
            labels
        }
    };

    let bytes = dna.as_bytes();
    let mut predicted_dna = String::new();

    for i in 0..states.len() {
        if states[i] == 1 {
            predicted_dna.push(bytes[i] as char);
        }
    }
    
    let orfs = extract_all_orfs(&predicted_dna).into_iter().map(|s| s.to_string()).collect();
    (orfs, states)
}

pub fn predict_cds_parallel(dna: &str, model_path: &str, method: PredictionMethod) -> (Vec<String>, Vec<usize>) {
    let states = match method {
        PredictionMethod::HMM => {
            let hmm = HMM::load(model_path);
            hmm.viterbi(dna)
        }
        PredictionMethod::NN => {
            let nn = NeuralNetwork::load(model_path);
            let window_size = 10;
            let bytes = dna.as_bytes();
            let mut labels = vec![0; bytes.len()];
            
            if bytes.len() >= window_size {
                let results: Vec<usize> = (0..bytes.len() - window_size)
                    .into_par_iter()
                    .filter_map(|i| {
                        let mut input = [0.0; 40]; // window_size * 4 = 10 * 4
                        for j in 0..window_size {
                            let one_hot = match bytes[i + j] {
                                b'A' => [1.0, 0.0, 0.0, 0.0],
                                b'C' => [0.0, 1.0, 0.0, 0.0],
                                b'G' => [0.0, 0.0, 1.0, 0.0],
                                b'T' => [0.0, 0.0, 0.0, 1.0],
                                _ => [0.0, 0.0, 0.0, 0.0],
                            };
                            input[j * 4..(j + 1) * 4].copy_from_slice(&one_hot);
                        }
                        let output = nn.feed_forward(&input);
                        if output[0] > 0.5 {
                            Some(i + window_size / 2)
                        } else {
                            None
                        }
                    })
                    .collect();

                for pos in results {
                    labels[pos] = 1;
                }
            }
            labels
        }
    };

    let bytes = dna.as_bytes();
    let mut predicted_dna = String::new();

    for i in 0..states.len() {
        if states[i] == 1 {
            predicted_dna.push(bytes[i] as char);
        }
    }
    
    let orfs = extract_all_orfs(&predicted_dna).into_iter().map(|s| s.to_string()).collect();
    (orfs, states)
}

fn extract_all_orfs(dna: &str) -> Vec<&str> {
    let mut orfs = Vec::new();
    let bytes = dna.as_bytes();
    let total_len = bytes.len();

    let mut i = 0;
    while i + 3 <= total_len {
        if bytes[i] == b'A' && bytes[i + 1] == b'T' && bytes[i + 2] == b'G' {
            let mut j = i + 3;
            while j + 3 <= total_len {
                let c0 = bytes[j];
                let c1 = bytes[j+1];
                let c2 = bytes[j+2];

                if (c0 == b'T' && c1 == b'A' && (c2 == b'A' || c2 == b'G'))
                    || (c0 == b'T' && c1 == b'G' && c2 == b'A')
                {
                    orfs.push(&dna[i..j+3]);
                    i = j + 3;
                    break;
                }
                j += 3;
            }
            if j + 3 > total_len {
                i += 1;
            }
        } else {
            i += 1;
        }
    }
    orfs
}