# High Performance BioInformatics in Rust

## Author
Veselin Roganović - SV 36/2022

## Brief Project Description

This is a university project written in Rust (and a bit of Python) for the course `Advanced Programming Techniques`, intended to achieve the maximum grade (10).

What problem does this project solve? The problem of efficiently analyzing DNA to identify functional regions (genes/exons),
detect mutations, and visualize genomic features, 
while exploring performance differences between Rust and Python implementations 
and evaluating predictive models with neural networks.

This project will have a few bioinformatics related features in Rust (and Python).
It will be a console application with a few plots/reports.
They will be explained in more detail in the following section.
In short, this project will consist of popular genomic and protein analysis algorithms and their visualization.
This includes, sequence alignment, mutation detection, gene prediction and so on.

A DNA sequence is essentially a long string composed of four nucleotides: A, C, G, and T. 
While this representation seems simple, DNA carries the fundamental instructions for life. 
It determines which proteins are produced in our cells, how cells replicate, and how biological processes are regulated. 
These processes follow specific biological rules, and by analyzing DNA sequences, 
we can uncover patterns and insights about these rules and their effects on cellular function.

All of this will be done in Rust, however, computation heavy algorithms (most of the features) will also be written in Python
and the performance of the two languages will then be compared.

On top of that, a neural network will be implemented from scratch to perform certain predictions.
That NN will be compared to PyTorch and TensorFlow NN implementations.

All of these features mentioned in the next section can be run either as a pipeline (that can be configured to run a few steps concurrently)
or as a single step (single feature).

## Features

### DNA dataset loading

Dataset source (with 1,677,609 entries): https://huggingface.co/datasets/GustavoHCruz/DNA_coding_regions

Entry example: 
```json
{
    "accession": "...",
    "organism": "Homo sapiens",
    "sequence": "...", (DNA sequence, length between 26 and 16000, we will be analyzing the longer ones)
    "exons": [...], (list of DNA sequences that code for protein)
    "introns": [...], (list of DNA sequences that do not code for protein, basically sections between exons)
    "proteins": [...] (list of protein sequences, translated from exons)
}
```

Dataset is very big, so not every sample will be downloaded and used.
There will be an option to use entries that are already downloaded (just load it in with I/O operations) 
and there will be an option to download a specific entry and save it locally (done with help of the `reqwest` library).

### DNA Sequence Alignment Algorithms

After the initial loading of a DNA sequence, we will try to align it to other sequences.
DNA sequence alignment is the process of arranging two or more DNA sequences to identify regions of similarity.
Similarities can indicate:
- Mutations (SNPs, insertions, deletions, explained in the next section)
- Functional regions (genes, exons)
- Evolutionary relationships (e.g similarity between species such as humans and mice)

The following algorithms will be implemented:
- [Needleman-Wunsch](https://en.wikipedia.org/wiki/Needleman%E2%80%93Wunsch_algorithm) - used for global alignment
- [Smith-Waterman](https://en.wikipedia.org/wiki/Smith%E2%80%93Waterman_algorithm) - used for local alignment

**Performance Note**: In Rust, these alignment algorithms are implemented with parallel diagonal processing using the `rayon` library, significantly speeding up the computation for large sequences.

### Mutation Detection

After alignment, mutation detection will be performed on the aligned sequences. The goal is to detect:
- SNPs (single nucleotide polymorphism, meaning single nucleotide differs between two sequences at the same position)
- Indels (insertion or deletion)

How to do this? Well, after alignment, we can just follow this rule: 
- If some nucleotide (char) differs → SNP
- If a gap is present in the sequence → Insertion or deletion

Later in the process, we can analyze how these mutations affect, for example, the protein sequences.

### Coding Sequence (CDS) Prediction

Coding sequences (CDS) are the parts of DNA that actually encode proteins.  
Genes may contain introns and untranslated regions, but only CDS regions are translated into protein.
CDS prediction is the process of identifying protein-coding regions from DNA sequences.
Fun fact: only a small amount of human DNA actually codes for proteins!

How to do this? The input is a DNA sequence and the output is a list of CDS ranges.  
I will try two approaches and compare them afterwards:
- Using my own NN, we will iterate over the DNA sequence with a sliding window, and for each window
  the NN will predict whether that window is part of a CDS or not.
  Consecutive CDS windows will be merged.
- Using a [Hidden Markov Model](https://en.wikipedia.org/wiki/Hidden_Markov_model) trained on labeled DNA sequences
  using the [Baum–Welch](https://en.wikipedia.org/wiki/Baum%E2%80%93Welch_algorithm) algorithm.
  The [Viterbi](https://en.wikipedia.org/wiki/Viterbi_algorithm) algorithm is applied to find the most likely sequence
  of hidden states (CDS or non-CDS).
  Consecutive CDS nucleotides are then merged to produce the final list of predicted CDS ranges.

### DNA -> RNA -> Protein (Transcription & Translation)

We can analyze previously predicted genes and see which proteins will they produce.
Interestingly, we can combine this with discovered mutations, to see how a mutation influences the proteins.

Transcription and translation will be performed according to their respective (very simple) rules:
- DNA -> RNA (Transcription): Every nucleotide (char) in DNA is replaced with a corresponding RNA nucleotide (char).
- RNA -> Protein (Translation): RNA sequence is read in consecutive groups of three nucleotides (3 chars, called codons),
and each codon is mapped to its corresponding amino acid according to the genetic code,
producing the final protein sequence.

Even though this seems simple, there are some edge cases that can happen, for example:
- Predicted genes sometimes don’t perfectly match real coding regions.
The sequence might lack a start codon at the very beginning or have extra nucleotides before the first start codon.
- A DNA sequence can be read in three possible frames per strand,
depending on where you start grouping nucleotides into codons (at char 0, 1 or 2).

### Visualization

Visualization and plotting with Rust will be added wherever appropriate (to see mutations, alignments, compare NN predictions..).
Plotting will be done with `Plotters` library. Two features will be visualized:
- **Mutation Distribution**: Shows substitutions, insertions, and deletions along the DNA sequence.
- **Predicted CDS Regions**: Highlights identified coding sequences within the genome.

## How to Run

1. Configure the pipeline in `config.json`. You can enable or disable specific steps:
   - `run_alignment`: Global or local DNA sequence alignment.
   - `run_mutation_detection`: Detect SNPs, insertions, and deletions.
   - `run_cds_prediction`: Predict coding sequences using HMM or Neural Networks.
   - `run_translation`: Translate predicted ORFs into protein sequences.
2. Enable visualization in `config.json` to generate plots in the specified `output_dir`.
3. Run the application:
   ```bash
   cd high_performance_bioinformatics_rust
   cargo run
   ```