use std::cmp::max;

const GAP_SCORE: i32 = -2;
const MISMATCH_SCORE: i32 = -1;
const MATCH_SCORE: i32 = 1;

pub struct AlignedDNAs {
    pub target: String,
    pub query: String,
    pub score: i32,
}


fn needleman_wunsch(target: &str, query: &str) -> AlignedDNAs {
    let mut comparison_matrix = vec![vec![0; query.len() + 1]; target.len() + 1];
    let target_chars: Vec<u8> = target.bytes().collect();
    let query_chars: Vec<u8> = query.bytes().collect();

    for i in 1..=target.len() {
        comparison_matrix[i][0] = comparison_matrix[i - 1][0] + GAP_SCORE;
    }

    for i in 1..=query.len() {
        comparison_matrix[0][i] = comparison_matrix[0][i - 1] + GAP_SCORE;
    }

    for i in 1..=target.len() {
        for j in 1..=query.len() {
            let upper_position = comparison_matrix[i - 1][j] + GAP_SCORE;
            let left_position = comparison_matrix[i][j - 1] + GAP_SCORE;
            let diagonal_position = comparison_matrix[i - 1][j - 1] + if target_chars[i - 1] == query_chars[j - 1] {
                MATCH_SCORE
            } else {
                MISMATCH_SCORE
            };

            comparison_matrix[i][j] = max(max(upper_position, left_position), diagonal_position);
        }
    }

    let mut target_index = target.len();
    let mut query_index = query.len();

    let mut aligned_target_vec: Vec<char> = Vec::with_capacity(target.len() + query.len());
    let mut aligned_query_vec: Vec<char> = Vec::with_capacity(target.len() + query.len());

    while target_index > 0 || query_index > 0 {
        if target_index == 0 {
            aligned_target_vec.push('-');
            aligned_query_vec.push(query_chars[query_index - 1] as char);
            query_index -= 1;
            continue;
        }
        if query_index == 0 {
            aligned_target_vec.push(target_chars[target_index - 1] as char);
            aligned_query_vec.push('-');
            target_index -= 1;
            continue;
        }

        let current_score = comparison_matrix[target_index][query_index];
        let upper_position = comparison_matrix[target_index - 1][query_index];
        let left_position = comparison_matrix[target_index][query_index - 1];
        let diagonal_position = comparison_matrix[target_index - 1][query_index - 1];

        if target_chars[target_index - 1] == query_chars[query_index - 1] && current_score == diagonal_position + MATCH_SCORE {
            aligned_target_vec.push(target_chars[target_index - 1] as char);
            aligned_query_vec.push(query_chars[query_index - 1] as char);
            target_index -= 1;
            query_index -= 1;
        } else if current_score == diagonal_position + MISMATCH_SCORE {
            aligned_target_vec.push(target_chars[target_index - 1] as char);
            aligned_query_vec.push(query_chars[query_index - 1] as char);
            target_index -= 1;
            query_index -= 1;
        } else if current_score == upper_position + GAP_SCORE {
            aligned_target_vec.push(target_chars[target_index - 1] as char);
            aligned_query_vec.push('-');
            target_index -= 1;
        } else {
            aligned_target_vec.push('-');
            aligned_query_vec.push(query_chars[query_index - 1] as char);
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
    let mut comparison_matrix = vec![vec![0; query.len() + 1]; target.len() + 1];
    let target_chars: Vec<u8> = target.bytes().collect();
    let query_chars: Vec<u8> = query.bytes().collect();

    let mut highest_value = 0;
    let mut highest_value_index: (usize, usize) = (0, 0);

    for i in 1..=target.len() {
        for j in 1..=query.len() {
            let upper_position = comparison_matrix[i - 1][j] + GAP_SCORE;
            let left_position = comparison_matrix[i][j - 1] + GAP_SCORE;
            let diagonal_position = comparison_matrix[i - 1][j - 1] + if target_chars[i - 1] == query_chars[j - 1] {
                MATCH_SCORE
            } else {
                MISMATCH_SCORE
            };

            comparison_matrix[i][j] = max(max(upper_position, left_position), max(diagonal_position, 0));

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

        if target_index == 0 || query_index == 0 { break; }

        let current_score = comparison_matrix[target_index][query_index];
        let diag = comparison_matrix[target_index - 1][query_index - 1];
        let up = comparison_matrix[target_index - 1][query_index];
        let left = comparison_matrix[target_index][query_index - 1];

        if target_chars[target_index - 1] == query_chars[query_index - 1] && current_score == diag + MATCH_SCORE {
            aligned_target_vec.push(target_chars[target_index - 1] as char);
            aligned_query_vec.push(query_chars[query_index - 1] as char);
            highest_value_index = (target_index - 1, query_index - 1);
        } else if current_score == diag + MISMATCH_SCORE {
            aligned_target_vec.push(target_chars[target_index - 1] as char);
            aligned_query_vec.push(query_chars[query_index - 1] as char);
            highest_value_index = (target_index - 1, query_index - 1);
        } else if current_score == up + GAP_SCORE {
            aligned_target_vec.push(target_chars[target_index - 1] as char);
            aligned_query_vec.push('-');
            highest_value_index = (target_index - 1, query_index);
        } else if current_score == left + GAP_SCORE {
            aligned_target_vec.push('-');
            aligned_query_vec.push(query_chars[query_index - 1] as char);
            highest_value_index = (target_index, query_index - 1);
        } else {
            aligned_target_vec.push(target_chars[target_index - 1] as char);
            aligned_query_vec.push(query_chars[query_index - 1] as char);
            highest_value_index = (target_index - 1, query_index - 1);
        }
        highest_value_neighbor = comparison_matrix[highest_value_index.0][highest_value_index.1];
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