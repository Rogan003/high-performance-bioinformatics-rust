use plotters::prelude::*;
use crate::mutation_detection::Mutation;
use std::path::Path;
use std::fs;

pub fn plot_mutation_distribution(mutations: &[Mutation], seq_len: usize, output_path: &str) -> Result<(), String> {
    let path = Path::new(output_path);
    if let Some(parent) = path.parent() {
        fs::create_dir_all(parent).map_err(|e| e.to_string())?;
    }

    let root = BitMapBackend::new(output_path, (1024, 768)).into_drawing_area();
    root.fill(&WHITE).map_err(|e| e.to_string())?;

    let mut chart = ChartBuilder::on(&root)
        .caption("Mutation Distribution", ("sans-serif", 50).into_font())
        .margin(10)
        .x_label_area_size(30)
        .y_label_area_size(30)
        .build_cartesian_2d(0..seq_len, 0..3).map_err(|e| e.to_string())?;

    chart.configure_mesh().draw().map_err(|e| e.to_string())?;

    let mut substitution_data = Vec::new();
    let mut insertion_data = Vec::new();
    let mut deletion_data = Vec::new();

    for m in mutations {
        match m {
            Mutation::Substitution(idx) => substitution_data.push((*idx, 1)),
            Mutation::Insertion(idx) => insertion_data.push((*idx, 2)),
            Mutation::Deletion(idx) => deletion_data.push((*idx, 0)),
        }
    }

    chart.draw_series(
        substitution_data.iter().map(|&(x, y)| Circle::new((x, y), 3, RED.filled()))
    ).map_err(|e| e.to_string())?.label("Substitution").legend(|(x, y)| Circle::new((x, y), 3, RED.filled()));

    chart.draw_series(
        insertion_data.iter().map(|&(x, y)| Circle::new((x, y), 3, GREEN.filled()))
    ).map_err(|e| e.to_string())?.label("Insertion").legend(|(x, y)| Circle::new((x, y), 3, GREEN.filled()));

    chart.draw_series(
        deletion_data.iter().map(|&(x, y)| Circle::new((x, y), 3, BLUE.filled()))
    ).map_err(|e| e.to_string())?.label("Deletion").legend(|(x, y)| Circle::new((x, y), 3, BLUE.filled()));

    chart.configure_series_labels()
        .background_style(&WHITE.mix(0.8))
        .border_style(&BLACK)
        .draw().map_err(|e| e.to_string())?;

    root.present().map_err(|e| e.to_string())?;
    Ok(())
}

pub fn plot_cds_regions(dna_len: usize, predicted_orfs: &[String], original_sequence: &str, output_path: &str) -> Result<(), String> {
    let path = Path::new(output_path);
    if let Some(parent) = path.parent() {
        fs::create_dir_all(parent).map_err(|e| e.to_string())?;
    }

    let root = BitMapBackend::new(output_path, (1024, 400)).into_drawing_area();
    root.fill(&WHITE).map_err(|e| e.to_string())?;

    let mut chart = ChartBuilder::on(&root)
        .caption("Predicted CDS Regions", ("sans-serif", 50).into_font())
        .margin(10)
        .x_label_area_size(30)
        .y_label_area_size(30)
        .build_cartesian_2d(0..dna_len, 0..2).map_err(|e| e.to_string())?;

    chart.configure_mesh().draw().map_err(|e| e.to_string())?;
    
    for orf in predicted_orfs {
        let mut start = 0;
        while let Some(idx) = original_sequence[start..].find(orf) {
            let actual_idx = start + idx;
            chart.draw_series(std::iter::once(Rectangle::new(
                [(actual_idx, 0), (actual_idx + orf.len(), 1)],
                CYAN.mix(0.5).filled()
            ))).map_err(|e| e.to_string())?;
            start = actual_idx + 1;
        }
    }

    root.present().map_err(|e| e.to_string())?;
    Ok(())
}
