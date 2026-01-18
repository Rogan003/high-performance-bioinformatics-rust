mod dataset_loading;
pub mod model;

fn main() {
    let dataset_local = dataset_loading::load_local_dataset("../datasets/0.json");
    println!("{}", dataset_local.sequence);

    println!("\n");

    let dataset_remote = dataset_loading::load_remote_dataset(
        "https://datasets-server.huggingface.co/rows?dataset=GustavoHCruz/DNA_coding_regions&config=default&split=train&offset=0&length=1"
    );
    println!("{}", dataset_remote.sequence);
}
