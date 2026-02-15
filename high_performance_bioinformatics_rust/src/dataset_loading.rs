use std::fs::File;
use std::io::BufReader;
use reqwest::blocking::get;
use serde_json::Value;
use crate::model::DatasetEntry;


fn load_local_dataset(local_path: &str) -> DatasetEntry {
    let file = File::open(local_path).expect("Failed to open the dataset file");
    let reader = BufReader::new(file);

    serde_json::from_reader(reader).expect("Failed to parse dataset JSON. This is not the required dataset entry format.")
}

// TODO: What happens if the link or the path above happen to not have the dataset? Or to have a dataset in a different format? Is this what I have now enough?
fn load_remote_dataset(remote_link: &str) -> DatasetEntry {
    let response = get(remote_link).expect("Failed to send dataset download request");

    if !response.status().is_success() {
        panic!("Dataset downloading failed with status: {}", response.status());
    }

    let json: Value = response.json().expect("Failed to parse downloaded dataset JSON");

    let row_value = &json["rows"][0]["row"];

    serde_json::from_value(row_value.clone()).expect("Failed to deserialize DatasetEntry")
}

fn load_remote_dataset_batch(remote_link: &str) -> Vec<DatasetEntry> {
    let response = get(remote_link).expect("Failed to send dataset download request");

    if !response.status().is_success() {
        panic!("Dataset downloading failed with status: {}", response.status());
    }

    let json: Value = response.json().expect("Failed to parse downloaded dataset JSON");

    let mut entries = Vec::new();
    if let Some(rows) = json["rows"].as_array() {
        for row in rows {
            let row_value = &row["row"];
            let entry: DatasetEntry = serde_json::from_value(row_value.clone()).expect("Failed to deserialize DatasetEntry");
            entries.push(entry);
        }
    }

    entries
}

pub fn load_dataset(is_local: bool, path: &str) -> DatasetEntry {
    if is_local {
        load_local_dataset(path)
    } else {
        load_remote_dataset(path)
    }
}

pub fn load_dataset_batch(is_local: bool, path: &str) -> Vec<DatasetEntry> {
    if is_local {
        vec![load_local_dataset(path)]
    } else {
        load_remote_dataset_batch(path)
    }
}