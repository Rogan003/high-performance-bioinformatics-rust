use rayon::prelude::*;

#[derive(Debug, Clone, Copy)]
pub enum Mutation {
    Insertion(usize),
    Deletion(usize),
    Substitution(usize)
}

pub fn detect_mutations(aligned_target: &str, aligned_query: &str) -> Vec<Mutation> {
    let mut mutations = vec![];

    let mut target_iter = aligned_target.chars();
    let mut query_iter = aligned_query.chars();
    let mut index = 0;

    while index < aligned_target.len() {
        let target_char = target_iter.next().unwrap();
        let query_char = query_iter.next().unwrap();

        if target_char != query_char {
            if target_char == '-' {
                mutations.push(Mutation::Insertion(index)); // target doesn't have something that query has, it is inserted in the query
            } else if query_char == '-' {
                mutations.push(Mutation::Deletion(index)); // target has something that query doesn't, it is deleted in the query
            } else {
                mutations.push(Mutation::Substitution(index));
            }
        }

        index += 1;
    }

    mutations
}

pub fn detect_mutations_parallel(aligned_target: &str, aligned_query: &str) -> Vec<Mutation> {
    let target_bytes = aligned_target.as_bytes();
    let query_bytes = aligned_query.as_bytes();

    (0..target_bytes.len())
        .into_par_iter()
        .filter_map(|i| {
            let target_char = target_bytes[i];
            let query_char = query_bytes[i];

            if target_char != query_char {
                if target_char == b'-' {
                    Some(Mutation::Insertion(i))
                } else if query_char == b'-' {
                    Some(Mutation::Deletion(i))
                } else {
                    Some(Mutation::Substitution(i))
                }
            } else {
                None
            }
        })
        .collect()
}