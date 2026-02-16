use std::cmp::max;
use rayon::prelude::*;

const GAP_SCORE: i32 = -2;
const MISMATCH_SCORE: i32 = -1;
const MATCH_SCORE: i32 = 1;

pub struct AlignedDNAs {
    pub target: String,
    pub query: String,
    pub score: i32,
}


fn needleman_wunsch(target: &str, query: &str) -> AlignedDNAs {
    let t_len = target.len();
    let q_len = query.len();
    let mut comparison_matrix = vec![vec![0; q_len + 1]; t_len + 1];
    let target_bytes = target.as_bytes();
    let query_bytes = query.as_bytes();

    for i in 1..=t_len {
        comparison_matrix[i][0] = i as i32 * GAP_SCORE;
    }

    for j in 1..=q_len {
        comparison_matrix[0][j] = j as i32 * GAP_SCORE;
    }

    // Optimization: Process diagonals in parallel
    for d in 2..=(t_len + q_len) {
        let i_start = if d > q_len { d - q_len } else { 1 };
        let i_end = if d > t_len { t_len } else { d - 1 };

        if i_start <= i_end {
            let row_ptrs: Vec<usize> = comparison_matrix.iter().map(|row| row.as_ptr() as usize).collect();
            let row_ptrs_slice = row_ptrs.as_slice();

            (i_start..=i_end).into_par_iter().for_each(|i| {
                let j = d - i;
                unsafe {
                    // Safe because we access unique elements (i,j) in each thread and d is constant
                    let ptr_i = row_ptrs_slice[i] as *mut i32;
                    let ptr_i_minus_1 = row_ptrs_slice[i - 1] as *const i32;

                    let upper_position = *ptr_i_minus_1.add(j) + GAP_SCORE;
                    let left_position = *ptr_i.add(j - 1) + GAP_SCORE;
                    let diagonal_position = *ptr_i_minus_1.add(j - 1) + if target_bytes[i - 1] == query_bytes[j - 1] {
                        MATCH_SCORE
                    } else {
                        MISMATCH_SCORE
                    };

                    *ptr_i.add(j) = max(max(upper_position, left_position), diagonal_position);
                }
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

        let upper_position = comparison_matrix[target_index - 1][query_index];
        let left_position = comparison_matrix[target_index][query_index - 1];
        let diagonal_position = comparison_matrix[target_index - 1][query_index - 1];

        if diagonal_position >= upper_position && diagonal_position >= left_position {
            aligned_target_vec.push(target_bytes[target_index - 1] as char);
            aligned_query_vec.push(query_bytes[query_index - 1] as char);
            target_index -= 1;
            query_index -= 1;
        } else if upper_position >= left_position {
            aligned_target_vec.push(target_bytes[target_index - 1] as char);
            aligned_query_vec.push('-');
            target_index -= 1;
        } else {
            aligned_target_vec.push('-');
            aligned_query_vec.push(query_bytes[query_index - 1] as char);
            query_index -= 1;
        }
    }

    aligned_target_vec.reverse();
    aligned_query_vec.reverse();

    AlignedDNAs {
        target: aligned_target_vec.into_iter().collect::<String>(),
        query: aligned_query_vec.into_iter().collect::<String>(),
        score: comparison_matrix[target.len()][query.len()],
    }
}

fn smith_waterman(target: &str, query: &str) -> AlignedDNAs {
    let t_len = target.len();
    let q_len = query.len();
    let comparison_matrix = vec![vec![0; q_len + 1]; t_len + 1];
    let target_bytes = target.as_bytes();
    let query_bytes = query.as_bytes();

    // Optimization: Process diagonals in parallel
    for d in 2..=(t_len + q_len) {
        let i_start = if d > q_len { d - q_len } else { 1 };
        let i_end = if d > t_len { t_len } else { d - 1 };

        if i_start <= i_end {
            let row_ptrs: Vec<usize> = comparison_matrix.iter().map(|row| row.as_ptr() as usize).collect();
            let row_ptrs_slice = row_ptrs.as_slice();

            (i_start..=i_end).into_par_iter().for_each(|i| {
                let j = d - i;
                unsafe {
                    let ptr_i = row_ptrs_slice[i] as *mut i32;
                    let ptr_i_minus_1 = row_ptrs_slice[i - 1] as *const i32;

                    let upper_position = *ptr_i_minus_1.add(j) + GAP_SCORE;
                    let left_position = *ptr_i.add(j - 1) + GAP_SCORE;
                    let diagonal_position = *ptr_i_minus_1.add(j - 1) + if target_bytes[i - 1] == query_bytes[j - 1] {
                        MATCH_SCORE
                    } else {
                        MISMATCH_SCORE
                    };

                    *ptr_i.add(j) = max(max(upper_position, left_position), max(diagonal_position, 0));
                }
            });
        }
    }

    let mut highest_value = 0;
    let mut highest_value_index: (usize, usize) = (0, 0);

    for i in 1..=t_len {
        for j in 1..=q_len {
            if comparison_matrix[i][j] > highest_value {
                highest_value = comparison_matrix[i][j];
                highest_value_index = (i, j);
            }
        }
    }

    let mut highest_value_neighbor = highest_value;
    let mut aligned_target_vec: Vec<char> = Vec::with_capacity(target.len() + query.len());
    let mut aligned_query_vec: Vec<char> = Vec::with_capacity(target.len() + query.len());

    while highest_value_neighbor > 0 {
        let target_index = highest_value_index.0;
        let query_index = highest_value_index.1;

        let upper_position = if target_index > 0 { comparison_matrix[target_index - 1][query_index] } else { 0 };
        let left_position = if query_index > 0 { comparison_matrix[target_index][query_index - 1] } else { 0 };
        let diagonal_position = if target_index > 0 && query_index > 0 { comparison_matrix[target_index - 1][query_index - 1] } else { 0 };

        if diagonal_position >= upper_position && diagonal_position >= left_position {
            aligned_target_vec.push(target_bytes[target_index - 1] as char);
            aligned_query_vec.push(query_bytes[query_index - 1] as char);
            highest_value_neighbor = diagonal_position;
            highest_value_index = (target_index - 1, query_index - 1);
        } else if upper_position >= left_position {
            aligned_target_vec.push(target_bytes[target_index - 1] as char);
            aligned_query_vec.push('-');
            highest_value_neighbor = upper_position;
            highest_value_index = (target_index - 1, query_index);
        } else {
            aligned_target_vec.push('-');
            aligned_query_vec.push(query_bytes[query_index - 1] as char);
            highest_value_neighbor = left_position;
            highest_value_index = (target_index, query_index - 1);
        }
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