use serde::Deserialize;

#[derive(Debug, Deserialize, Clone)]
pub struct DatasetEntry {
    pub accession: String,
    pub organism: String,
    pub sequence: String,
    pub introns: Vec<Intron>,
    pub exons: Vec<Exon>,
    pub proteins: Vec<Protein>,
}

#[derive(Debug, Deserialize, Clone)]
pub struct Intron {
    pub sequence: String,
    pub start: usize,
    pub end: usize,
    pub gene: String,
    pub before: Option<String>,
    pub after: Option<String>,
}

#[derive(Debug, Deserialize, Clone)]
pub struct Exon {
    pub sequence: String,
    pub start: usize,
    pub end: usize,
    pub gene: String,
    pub before: Option<String>,
    pub after: Option<String>,
}

#[derive(Debug, Deserialize, Clone)]
pub struct Protein {
    pub sequence: String,
    pub start: usize,
    pub end: usize,
    pub gene: String,
}