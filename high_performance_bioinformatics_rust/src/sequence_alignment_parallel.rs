use std::cmp::max;
use rayon::prelude::*;
use std::sync::atomic::{AtomicI32, Ordering};

const GAP_SCORE: i32 = -2;
const MISMATCH_SCORE: i32 = -1;
const MATCH_SCORE: i32 = 1;

#[derive(Debug)]
pub struct AlignedDNAs {
    pub target: String,
    pub query: String,
    pub score: i32,
}

fn needleman_wunsch(target: &str, query: &str) -> AlignedDNAs {
    let t_len = target.len();
    let q_len = query.len();
    let target_bytes = target.as_bytes();
    let query_bytes = query.as_bytes();

    let matrix: Vec<AtomicI32> = (0..=(t_len + 1) * (q_len + 1))
        .map(|_| AtomicI32::new(0))
        .collect();

    let get_idx = |i: usize, j: usize| i * (q_len + 1) + j;

    for i in 1..=t_len {
        matrix[get_idx(i, 0)].store(i as i32 * GAP_SCORE, Ordering::Release);
    }

    for j in 1..=q_len {
        matrix[get_idx(0, j)].store(j as i32 * GAP_SCORE, Ordering::Release);
    }

    // Optimization: Process diagonals in parallel
    for d in 2..=(t_len + q_len) {
        let i_start = if d > q_len { d - q_len } else { 1 };
        let i_end = if d > t_len { t_len } else { d - 1 };

        if i_start <= i_end {
            (i_start..=i_end).into_par_iter().for_each(|i| {
                let j = d - i;
                let upper_position = matrix[get_idx(i - 1, j)].load(Ordering::Acquire) + GAP_SCORE;
                let left_position = matrix[get_idx(i, j - 1)].load(Ordering::Acquire) + GAP_SCORE;
                let diagonal_position = matrix[get_idx(i - 1, j - 1)].load(Ordering::Acquire) + if target_bytes[i - 1] == query_bytes[j - 1] {
                    MATCH_SCORE
                } else {
                    MISMATCH_SCORE
                };

                matrix[get_idx(i, j)].store(max(max(upper_position, left_position), diagonal_position), Ordering::Release);
            });
        }
    }

    let mut target_index = t_len;
    let mut query_index = q_len;

    let mut aligned_target_vec: Vec<char> = Vec::with_capacity(target.len() + query.len());
    let mut aligned_query_vec: Vec<char> = Vec::with_capacity(target.len() + query.len());

    while target_index > 0 || query_index > 0 {
        if target_index == 0 {
            aligned_target_vec.push('-');
            aligned_query_vec.push(query_bytes[query_index - 1] as char);
            query_index -= 1;
            continue;
        }
        if query_index == 0 {
            aligned_target_vec.push(target_bytes[target_index - 1] as char);
            aligned_query_vec.push('-');
            target_index -= 1;
            continue;
        }

        let current_score = matrix[get_idx(target_index, query_index)].load(Ordering::Relaxed);
        let upper_position = matrix[get_idx(target_index - 1, query_index)].load(Ordering::Relaxed);
        let left_position = matrix[get_idx(target_index, query_index - 1)].load(Ordering::Relaxed);
        let diagonal_position = matrix[get_idx(target_index - 1, query_index - 1)].load(Ordering::Relaxed);

        if target_bytes[target_index - 1] == query_bytes[query_index - 1] && current_score == diagonal_position + MATCH_SCORE {
            aligned_target_vec.push(target_bytes[target_index - 1] as char);
            aligned_query_vec.push(query_bytes[query_index - 1] as char);
            target_index -= 1;
            query_index -= 1;
        } else if current_score == upper_position + GAP_SCORE {
            aligned_target_vec.push(target_bytes[target_index - 1] as char);
            aligned_query_vec.push('-');
            target_index -= 1;
        } else if current_score == left_position + GAP_SCORE {
            aligned_target_vec.push('-');
            aligned_query_vec.push(query_bytes[query_index - 1] as char);
            query_index -= 1;
        } else {
            // Fallback to match/mismatch if others don't match exactly (e.g. mismatch case)
            aligned_target_vec.push(target_bytes[target_index - 1] as char);
            aligned_query_vec.push(query_bytes[query_index - 1] as char);
            target_index -= 1;
            query_index -= 1;
        }
    }

    aligned_target_vec.reverse();
    aligned_query_vec.reverse();

    AlignedDNAs {
        target: aligned_target_vec.into_iter().collect::<String>(),
        query: aligned_query_vec.into_iter().collect::<String>(),
        score: matrix[get_idx(t_len, q_len)].load(Ordering::Relaxed),
    }
}

fn smith_waterman(target: &str, query: &str) -> AlignedDNAs {
    let t_len = target.len();
    let q_len = query.len();
    let target_bytes = target.as_bytes();
    let query_bytes = query.as_bytes();

    let matrix: Vec<AtomicI32> = (0..=(t_len + 1) * (q_len + 1))
        .map(|_| AtomicI32::new(0))
        .collect();

    let get_idx = |i: usize, j: usize| i * (q_len + 1) + j;

    // Optimization: Process diagonals in parallel
    for d in 2..=(t_len + q_len) {
        let i_start = if d > q_len { d - q_len } else { 1 };
        let i_end = if d > t_len { t_len } else { d - 1 };

        if i_start <= i_end {
            (i_start..=i_end).into_par_iter().for_each(|i| {
                let j = d - i;
                let upper_position = matrix[get_idx(i - 1, j)].load(Ordering::Acquire) + GAP_SCORE;
                let left_position = matrix[get_idx(i, j - 1)].load(Ordering::Acquire) + GAP_SCORE;
                let diagonal_position = matrix[get_idx(i - 1, j - 1)].load(Ordering::Acquire) + if target_bytes[i - 1] == query_bytes[j - 1] {
                    MATCH_SCORE
                } else {
                    MISMATCH_SCORE
                };

                matrix[get_idx(i, j)].store(max(max(upper_position, left_position), max(diagonal_position, 0)), Ordering::Release);
            });
        }
    }

    let mut highest_value = 0;
    let mut highest_value_index: (usize, usize) = (0, 0);

    for i in 1..=t_len {
        for j in 1..=q_len {
            let val = matrix[get_idx(i, j)].load(Ordering::Acquire);
            if val > highest_value {
                highest_value = val;
                highest_value_index = (i, j);
            }
        }
    }

    let mut current_score = highest_value;
    let mut current_index = highest_value_index;
    let mut aligned_target_vec: Vec<char> = Vec::with_capacity(target.len() + query.len());
    let mut aligned_query_vec: Vec<char> = Vec::with_capacity(target.len() + query.len());

    while current_score > 0 {
        let i = current_index.0;
        let j = current_index.1;

        if i == 0 || j == 0 { break; }

        let diag = matrix[get_idx(i - 1, j - 1)].load(Ordering::Relaxed);
        let up = matrix[get_idx(i - 1, j)].load(Ordering::Relaxed);
        let left = matrix[get_idx(i, j - 1)].load(Ordering::Relaxed);

        if target_bytes[i - 1] == query_bytes[j - 1] && current_score == diag + MATCH_SCORE {
            aligned_target_vec.push(target_bytes[i - 1] as char);
            aligned_query_vec.push(query_bytes[j - 1] as char);
            current_index = (i - 1, j - 1);
        } else if current_score == diag + MISMATCH_SCORE {
            aligned_target_vec.push(target_bytes[i - 1] as char);
            aligned_query_vec.push(query_bytes[j - 1] as char);
            current_index = (i - 1, j - 1);
        } else if current_score == up + GAP_SCORE {
            aligned_target_vec.push(target_bytes[i - 1] as char);
            aligned_query_vec.push('-');
            current_index = (i - 1, j);
        } else if current_score == left + GAP_SCORE {
            aligned_target_vec.push('-');
            aligned_query_vec.push(query_bytes[j - 1] as char);
            current_index = (i, j - 1);
        } else {
            // Fallback
            aligned_target_vec.push(target_bytes[i - 1] as char);
            aligned_query_vec.push(query_bytes[j - 1] as char);
            current_index = (i - 1, j - 1);
        }
        current_score = matrix[get_idx(current_index.0, current_index.1)].load(Ordering::Relaxed);
    }

    aligned_target_vec.reverse();
    aligned_query_vec.reverse();

    AlignedDNAs {
        target: aligned_target_vec.into_iter().collect::<String>(),
        query: aligned_query_vec.into_iter().collect::<String>(),
        score: highest_value,
    }
}

pub fn align_dnas(target: &str, query: &str, is_global_alignment: bool) -> AlignedDNAs {
    if is_global_alignment {
        needleman_wunsch(target, query)
    } else {
        smith_waterman(target, query)
    }
}