use serde::{Deserialize, Serialize};
use std::fs::File;
use std::io::{BufReader, BufWriter};

#[derive(Serialize, Deserialize, Debug)]
pub struct NeuralNetwork {
    pub layers: Vec<Layer>,
    pub learning_rate: f64,
}

#[derive(Serialize, Deserialize, Debug)]
pub struct Layer {
    pub weights: Vec<Vec<f64>>,
    pub biases: Vec<f64>,
    pub activation: Activation,
}

#[derive(Serialize, Deserialize, Debug, Clone)]
pub enum Activation {
    Sigmoid,
    Relu,
}

impl NeuralNetwork {
    pub fn new(learning_rate: f64) -> Self {
        Self {
            layers: Vec::new(),
            learning_rate,
        }
    }

    pub fn add_layer(&mut self, input_size: usize, output_size: usize, activation: Activation) {
        let mut weights = Vec::with_capacity(output_size);
        for i in 0..output_size {
            let mut row = Vec::with_capacity(input_size);
            for j in 0..input_size {
                let val = ((i + j) as f64).sin() * 0.1; // Deterministic "random"
                row.push(val);
            }
            weights.push(row);
        }

        let biases = vec![0.0; output_size];
        self.layers.push(Layer { weights, biases, activation });
    }

    fn activate(x: f64, activation: &Activation) -> f64 {
        match activation {
            Activation::Sigmoid => 1.0 / (1.0 + (-x).exp()),
            Activation::Relu => x.max(0.0),
        }
    }

    pub fn feed_forward(&self, inputs: &[f64]) -> Vec<f64> {
        let mut current_input = inputs.to_vec();

        for layer in &self.layers {
            let mut next_input = Vec::with_capacity(layer.biases.len());
            for i in 0..layer.biases.len() {
                let mut sum = layer.biases[i];
                for j in 0..current_input.len() {
                    sum += current_input[j] * layer.weights[i][j];
                }
                next_input.push(Self::activate(sum, &layer.activation));
            }
            current_input = next_input;
        }
        current_input
    }

    pub fn train(&mut self, inputs: &[f64], targets: &[f64]) {
        let mut layer_outputs = Vec::new();
        let mut layer_inputs = Vec::new();
        let mut current_input = inputs.to_vec();

        for layer in &self.layers {
            layer_inputs.push(current_input.clone());
            let mut outputs = Vec::with_capacity(layer.biases.len());
            for i in 0..layer.biases.len() {
                let mut sum = layer.biases[i];
                for j in 0..current_input.len() {
                    sum += current_input[j] * layer.weights[i][j];
                }
                outputs.push(Self::activate(sum, &layer.activation));
            }
            layer_outputs.push(outputs.clone());
            current_input = outputs;
        }

        let mut errors = Vec::new();
        let final_output = &layer_outputs[layer_outputs.len() - 1];
        for i in 0..final_output.len() {
            errors.push(targets[i] - final_output[i]);
        }

        for i in (0..self.layers.len()).rev() {
            let inputs_to_layer = layer_inputs[i].clone();
            let outputs_of_layer = layer_outputs[i].clone();
            let activation = self.layers[i].activation.clone();
            
            let mut next_errors = vec![0.0; inputs_to_layer.len()];

            for j in 0..outputs_of_layer.len() {
                let derivative = match activation {
                    Activation::Sigmoid => outputs_of_layer[j] * (1.0 - outputs_of_layer[j]),
                    Activation::Relu => if outputs_of_layer[j] > 0.0 { 1.0 } else { 0.0 },
                };
                let delta = errors[j] * derivative;

                for k in 0..inputs_to_layer.len() {
                    next_errors[k] += delta * self.layers[i].weights[j][k];
                    self.layers[i].weights[j][k] += self.learning_rate * delta * inputs_to_layer[k];
                }
                self.layers[i].biases[j] += self.learning_rate * delta;
            }
            errors = next_errors;
        }
    }

    pub fn save(&self, path: &str) {
        let file = File::create(path).expect("Failed to create model file");
        let writer = BufWriter::new(file);
        serde_json::to_writer(writer, self).expect("Failed to serialize model");
    }

    pub fn load(path: &str) -> Self {
        let file = File::open(path).expect("Failed to open model file");
        let reader = BufReader::new(file);
        serde_json::from_reader(reader).expect("Failed to deserialize model")
    }
}
