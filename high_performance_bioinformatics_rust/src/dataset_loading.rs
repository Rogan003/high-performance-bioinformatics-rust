use std::fs::File;
use std::io::BufReader;
use reqwest::blocking::get;
use serde_json::Value;
use crate::model::DatasetEntry;

fn load_local_dataset(local_path: &str) -> Result<DatasetEntry, String> {
    let file = File::open(local_path).map_err(|e| e.to_string())?;
    let reader = BufReader::new(file);

    serde_json::from_reader(reader).map_err(|e| e.to_string())
}

fn load_remote_dataset(remote_link: &str) -> Result<DatasetEntry, String> {
    let response = get(remote_link).map_err(|e| e.to_string())?;

    if !response.status().is_success() {
        return Err(format!("Dataset downloading failed with status: {}", response.status()));
    }

    let json: Value = response.json().map_err(|e| e.to_string())?;

    let row_value = &json["rows"][0]["row"];

    serde_json::from_value(row_value.clone()).map_err(|e| e.to_string())
}

fn load_remote_dataset_batch(remote_link: &str) -> Result<Vec<DatasetEntry>, String> {
    let response = get(remote_link).map_err(|e| e.to_string())?;

    if !response.status().is_success() {
        return Err(format!("Dataset downloading failed with status: {}", response.status()));
    }

    let json: Value = response.json().map_err(|e| e.to_string())?;

    let mut entries = Vec::new();
    if let Some(rows) = json["rows"].as_array() {
        for row in rows {
            let row_value = &row["row"];
            let entry: DatasetEntry = serde_json::from_value(row_value.clone()).map_err(|e| e.to_string())?;
            entries.push(entry);
        }
    }

    Ok(entries)
}

pub fn load_dataset(is_local: bool, path: &str) -> DatasetEntry {
    let result = if is_local {
        load_local_dataset(path)
    } else {
        load_remote_dataset(path)
    };
    
    result.unwrap_or_else(|e| panic!("Failed to load dataset from {}: {}", path, e))
}

pub fn load_dataset_batch(is_local: bool, path: &str) -> Vec<DatasetEntry> {
    let result = if is_local {
        load_local_dataset(path).map(|e| vec![e])
    } else {
        load_remote_dataset_batch(path)
    };

    result.unwrap_or_else(|e| panic!("Failed to load dataset batch from {}: {}", path, e))
}