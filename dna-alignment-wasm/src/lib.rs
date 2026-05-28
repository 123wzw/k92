use wasm_bindgen::prelude::*;
use dna_alignment_core::{
    needleman_wunsch, needleman_wunsch_with_config,
    smith_waterman, smith_waterman_with_config,
    parse_fasta, estimate_memory, should_use_linear_space,
    ScoringParams, MemoryConfig,
    build_phylo_tree, compute_distance_matrix,
    neighbor_joining, upgma,
    parse_phylip_distance, to_phylip_distance,
    DistanceMatrix,
};

#[wasm_bindgen]
pub fn needleman_wunsch_wasm(seq1: &str, seq2: &str, match_score: i32, mismatch_penalty: i32, gap_penalty: i32) -> JsValue {
    let params = ScoringParams {
        match_score,
        mismatch_penalty,
        gap_penalty,
    };
    let result = needleman_wunsch(seq1, seq2, &params);
    serde_wasm_bindgen::to_value(&result).unwrap()
}

#[wasm_bindgen]
pub fn needleman_wunsch_with_config_wasm(
    seq1: &str, seq2: &str, 
    match_score: i32, mismatch_penalty: i32, gap_penalty: i32,
    use_linear_space: bool, chunk_size: usize, long_sequence_threshold: usize
) -> JsValue {
    let params = ScoringParams {
        match_score,
        mismatch_penalty,
        gap_penalty,
    };
    let config = MemoryConfig {
        use_linear_space,
        chunk_size,
        long_sequence_threshold,
    };
    let result = needleman_wunsch_with_config(seq1, seq2, &params, &config);
    serde_wasm_bindgen::to_value(&result).unwrap()
}

#[wasm_bindgen]
pub fn smith_waterman_wasm(seq1: &str, seq2: &str, match_score: i32, mismatch_penalty: i32, gap_penalty: i32) -> JsValue {
    let params = ScoringParams {
        match_score,
        mismatch_penalty,
        gap_penalty,
    };
    let result = smith_waterman(seq1, seq2, &params);
    serde_wasm_bindgen::to_value(&result).unwrap()
}

#[wasm_bindgen]
pub fn smith_waterman_with_config_wasm(
    seq1: &str, seq2: &str, 
    match_score: i32, mismatch_penalty: i32, gap_penalty: i32,
    use_linear_space: bool, chunk_size: usize, long_sequence_threshold: usize
) -> JsValue {
    let params = ScoringParams {
        match_score,
        mismatch_penalty,
        gap_penalty,
    };
    let config = MemoryConfig {
        use_linear_space,
        chunk_size,
        long_sequence_threshold,
    };
    let result = smith_waterman_with_config(seq1, seq2, &params, &config);
    serde_wasm_bindgen::to_value(&result).unwrap()
}

#[wasm_bindgen]
pub fn parse_fasta_wasm(content: &str) -> JsValue {
    let result = parse_fasta(content);
    serde_wasm_bindgen::to_value(&result).unwrap()
}

#[wasm_bindgen]
pub fn estimate_memory_wasm(m: usize, n: usize) -> usize {
    estimate_memory(m, n)
}

#[wasm_bindgen]
pub fn should_use_linear_space_wasm(m: usize, n: usize, threshold: usize) -> bool {
    should_use_linear_space(m, n, threshold)
}

#[wasm_bindgen]
pub fn get_default_threshold() -> usize {
    MemoryConfig::default().long_sequence_threshold
}

#[wasm_bindgen]
pub fn build_phylo_tree_wasm(fasta_content: &str, algorithm: &str) -> JsValue {
    let sequences = parse_fasta(fasta_content);
    if sequences.len() < 2 {
        return JsValue::NULL;
    }
    let result = build_phylo_tree(&sequences, algorithm);
    serde_wasm_bindgen::to_value(&result).unwrap()
}

#[wasm_bindgen]
pub fn compute_distance_matrix_wasm(fasta_content: &str) -> JsValue {
    let sequences = parse_fasta(fasta_content);
    if sequences.is_empty() {
        return JsValue::NULL;
    }
    let dm = compute_distance_matrix(&sequences);
    serde_wasm_bindgen::to_value(&dm).unwrap()
}

#[wasm_bindgen]
pub fn neighbor_joining_wasm(names: &str, distances: &str) -> JsValue {
    let name_list: Vec<String> = names.split(',').map(|s| s.trim().to_string()).collect();
    let dist_values: Vec<f64> = distances.split(',')
        .filter_map(|s| s.trim().parse::<f64>().ok())
        .collect();
    let n = name_list.len();
    if n < 2 || dist_values.len() < n * n {
        return JsValue::NULL;
    }
    let mut matrix = vec![vec![0.0; n]; n];
    for i in 0..n {
        for j in 0..n {
            matrix[i][j] = dist_values[i * n + j];
        }
    }
    let dm = DistanceMatrix { names: name_list, matrix };
    let tree = neighbor_joining(&dm);
    let newick = format!("{};", tree.to_newick());
    let tree_json = tree.to_json();
    let result = serde_json::json!({
        "newick": newick,
        "tree_json": tree_json,
        "algorithm": "Neighbor-Joining",
    });
    serde_wasm_bindgen::to_value(&result).unwrap()
}

#[wasm_bindgen]
pub fn upgma_wasm(names: &str, distances: &str) -> JsValue {
    let name_list: Vec<String> = names.split(',').map(|s| s.trim().to_string()).collect();
    let dist_values: Vec<f64> = distances.split(',')
        .filter_map(|s| s.trim().parse::<f64>().ok())
        .collect();
    let n = name_list.len();
    if n < 2 || dist_values.len() < n * n {
        return JsValue::NULL;
    }
    let mut matrix = vec![vec![0.0; n]; n];
    for i in 0..n {
        for j in 0..n {
            matrix[i][j] = dist_values[i * n + j];
        }
    }
    let dm = DistanceMatrix { names: name_list, matrix };
    let tree = upgma(&dm);
    let newick = format!("{};", tree.to_newick());
    let tree_json = tree.to_json();
    let result = serde_json::json!({
        "newick": newick,
        "tree_json": tree_json,
        "algorithm": "UPGMA",
    });
    serde_wasm_bindgen::to_value(&result).unwrap()
}

#[wasm_bindgen]
pub fn parse_phylip_distance_wasm(content: &str) -> JsValue {
    match parse_phylip_distance(content) {
        Ok(dm) => serde_wasm_bindgen::to_value(&dm).unwrap(),
        Err(_) => JsValue::NULL,
    }
}

#[wasm_bindgen]
pub fn to_phylip_distance_wasm(names: &str, distances: &str) -> String {
    let name_list: Vec<String> = names.split(',').map(|s| s.trim().to_string()).collect();
    let dist_values: Vec<f64> = distances.split(',')
        .filter_map(|s| s.trim().parse::<f64>().ok())
        .collect();
    let n = name_list.len();
    let mut matrix = vec![vec![0.0; n]; n];
    for i in 0..n {
        for j in 0..n {
            if i * n + j < dist_values.len() {
                matrix[i][j] = dist_values[i * n + j];
            }
        }
    }
    let dm = DistanceMatrix { names: name_list, matrix };
    to_phylip_distance(&dm)
}
