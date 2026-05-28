use serde::{Serialize, Deserialize};
use std::cmp::{max, min};

pub mod phylogeny;
pub use phylogeny::{
    PhyloNode, PhyloTreeNode, PhyloTreeResult, DistanceMatrix,
    compute_distance_matrix, p_distance, jukes_cantor_distance,
    neighbor_joining, upgma, build_phylo_tree,
    parse_phylip_distance, to_phylip_distance,
};

#[derive(Serialize, Deserialize, Clone, Debug)]
pub struct AlignmentResult {
    pub score: i32,
    pub aligned_seq1: String,
    pub aligned_seq2: String,
    pub alignment_path: Vec<(usize, usize)>,
    pub similarity: f64,
    pub memory_efficient: bool,
}

#[derive(Serialize, Deserialize, Clone, Debug)]
pub struct ScoringParams {
    pub match_score: i32,
    pub mismatch_penalty: i32,
    pub gap_penalty: i32,
}

#[derive(Serialize, Deserialize, Clone, Debug)]
pub struct MemoryConfig {
    pub use_linear_space: bool,
    pub chunk_size: usize,
    pub long_sequence_threshold: usize,
}

impl Default for ScoringParams {
    fn default() -> Self {
        ScoringParams {
            match_score: 2,
            mismatch_penalty: -1,
            gap_penalty: -2,
        }
    }
}

impl Default for MemoryConfig {
    fn default() -> Self {
        MemoryConfig {
            use_linear_space: true,
            chunk_size: 1000,
            long_sequence_threshold: 2000,
        }
    }
}

pub fn estimate_memory(m: usize, n: usize) -> usize {
    let standard = (m + 1) * (n + 1) * (std::mem::size_of::<i32>() + std::mem::size_of::<u8>());
    let linear = min(m, n) * std::mem::size_of::<i32>() * 2 + max(m, n) * 2;
    min(standard, linear)
}

pub fn should_use_linear_space(m: usize, n: usize, threshold: usize) -> bool {
    max(m, n) > threshold || (m > threshold / 2 && n > threshold / 2)
}

fn nw_score_row(seq1: &[char], seq2: &[char], params: &ScoringParams, end_i: usize, end_j: usize) -> Vec<i32> {
    let m = end_i;
    let n = end_j;
    
    let mut prev = vec![0i32; n + 1];
    let mut curr = vec![0i32; n + 1];
    
    for j in 0..=n {
        prev[j] = (j as i32) * params.gap_penalty;
    }
    
    for i in 1..=m {
        curr[0] = (i as i32) * params.gap_penalty;
        for j in 1..=n {
            let match_val = if seq1[i-1] == seq2[j-1] {
                params.match_score
            } else {
                params.mismatch_penalty
            };
            
            let diag = prev[j-1] + match_val;
            let up = prev[j] + params.gap_penalty;
            let left = curr[j-1] + params.gap_penalty;
            
            curr[j] = diag.max(up).max(left);
        }
        std::mem::swap(&mut prev, &mut curr);
    }
    
    prev
}

fn nw_score_row_reverse(seq1: &[char], seq2: &[char], params: &ScoringParams, start_i: usize, start_j: usize) -> Vec<i32> {
    let m = seq1.len() - start_i;
    let n = seq2.len() - start_j;
    
    let mut prev = vec![0i32; n + 1];
    let mut curr = vec![0i32; n + 1];
    
    for j in 0..=n {
        prev[j] = (j as i32) * params.gap_penalty;
    }
    
    for i in 1..=m {
        curr[0] = (i as i32) * params.gap_penalty;
        for j in 1..=n {
            let match_val = if seq1[start_i + i - 1] == seq2[start_j + j - 1] {
                params.match_score
            } else {
                params.mismatch_penalty
            };
            
            let diag = prev[j-1] + match_val;
            let up = prev[j] + params.gap_penalty;
            let left = curr[j-1] + params.gap_penalty;
            
            curr[j] = diag.max(up).max(left);
        }
        std::mem::swap(&mut prev, &mut curr);
    }
    
    prev
}

fn hirschberg_recursive(
    seq1: &[char],
    seq2: &[char],
    params: &ScoringParams,
    i1: usize,
    i2: usize,
    j1: usize,
    j2: usize,
    aligned1: &mut Vec<char>,
    aligned2: &mut Vec<char>,
    path: &mut Vec<(usize, usize)>,
) {
    if i1 == i2 {
        for j in j1..j2 {
            aligned1.push('-');
            aligned2.push(seq2[j]);
            path.push((i1 + 1, j + 1));
        }
        return;
    }
    
    if j1 == j2 {
        for i in i1..i2 {
            aligned1.push(seq1[i]);
            aligned2.push('-');
            path.push((i + 1, j1 + 1));
        }
        return;
    }
    
    if i2 - i1 == 1 {
        let mut found = false;
        let match_val = if seq1[i1] == seq2[j1] {
            params.match_score
        } else {
            params.mismatch_penalty
        };
        
        let diag = (j1 as i32) * params.gap_penalty + match_val;
        let up = ((j1 + 1) as i32) * params.gap_penalty + params.gap_penalty;
        let left = (j1 as i32) * params.gap_penalty + params.gap_penalty;
        
        let max_val = diag.max(up).max(left);
        
        if max_val == diag {
            aligned1.push(seq1[i1]);
            aligned2.push(seq2[j1]);
            path.push((i1 + 1, j1 + 1));
            hirschberg_recursive(seq1, seq2, params, i1 + 1, i2, j1 + 1, j2, aligned1, aligned2, path);
            found = true;
        }
        
        if !found && max_val == up {
            aligned1.push(seq1[i1]);
            aligned2.push('-');
            path.push((i1 + 1, j1 + 1));
            hirschberg_recursive(seq1, seq2, params, i1 + 1, i2, j1, j2, aligned1, aligned2, path);
            found = true;
        }
        
        if !found {
            aligned1.push('-');
            aligned2.push(seq2[j1]);
            path.push((i1 + 1, j1 + 1));
            hirschberg_recursive(seq1, seq2, params, i1, i2, j1 + 1, j2, aligned1, aligned2, path);
        }
        return;
    }
    
    let mid = (i1 + i2) / 2;
    
    let score_left = nw_score_row(&seq1[i1..mid], &seq2[j1..], params, mid - i1, j2 - j1);
    let score_right_rev = nw_score_row_reverse(seq1, seq2, params, mid, j1);
    
    let mut max_sum = i32::MIN;
    let mut best_j = j1;
    
    for j in j1..=j2 {
        let idx_left = j - j1;
        let idx_right = j2 - j;
        let sum = score_left[idx_left] + score_right_rev[idx_right];
        if sum > max_sum {
            max_sum = sum;
            best_j = j;
        }
    }
    
    hirschberg_recursive(seq1, seq2, params, i1, mid, j1, best_j, aligned1, aligned2, path);
    hirschberg_recursive(seq1, seq2, params, mid, i2, best_j, j2, aligned1, aligned2, path);
}

pub fn needleman_wunsch_linear(seq1: &str, seq2: &str, params: &ScoringParams) -> AlignmentResult {
    let seq1_chars: Vec<char> = seq1.chars().collect();
    let seq2_chars: Vec<char> = seq2.chars().collect();
    
    let m = seq1_chars.len();
    let n = seq2_chars.len();
    
    let last_row = nw_score_row(&seq1_chars, &seq2_chars, params, m, n);
    let score = last_row[n];
    
    let mut aligned1 = Vec::new();
    let mut aligned2 = Vec::new();
    let mut path = Vec::new();
    
    hirschberg_recursive(&seq1_chars, &seq2_chars, params, 0, m, 0, n, &mut aligned1, &mut aligned2, &mut path);
    
    let mut matches = 0;
    for i in 0..aligned1.len() {
        if aligned1[i] == aligned2[i] && aligned1[i] != '-' {
            matches += 1;
        }
    }
    
    let similarity = if aligned1.len() > 0 {
        matches as f64 / aligned1.len() as f64 * 100.0
    } else {
        0.0
    };
    
    AlignmentResult {
        score,
        aligned_seq1: aligned1.into_iter().collect(),
        aligned_seq2: aligned2.into_iter().collect(),
        alignment_path: path,
        similarity,
        memory_efficient: true,
    }
}

pub fn needleman_wunsch_standard(seq1: &str, seq2: &str, params: &ScoringParams) -> AlignmentResult {
    let seq1_chars: Vec<char> = seq1.chars().collect();
    let seq2_chars: Vec<char> = seq2.chars().collect();
    
    let m = seq1_chars.len();
    let n = seq2_chars.len();
    
    let mut score_matrix = vec![vec![0i32; n + 1]; 2];
    let mut traceback = vec![vec![0u8; n + 1]; m + 1];
    
    for j in 0..=n {
        score_matrix[0][j] = (j as i32) * params.gap_penalty;
        traceback[0][j] = 2;
    }
    
    for i in 1..=m {
        let curr = i % 2;
        let prev = 1 - curr;
        
        score_matrix[curr][0] = (i as i32) * params.gap_penalty;
        traceback[i][0] = 1;
        
        for j in 1..=n {
            let match_val = if seq1_chars[i-1] == seq2_chars[j-1] {
                params.match_score
            } else {
                params.mismatch_penalty
            };
            
            let diag = score_matrix[prev][j-1] + match_val;
            let up = score_matrix[prev][j] + params.gap_penalty;
            let left = score_matrix[curr][j-1] + params.gap_penalty;
            
            let max_val = diag.max(up).max(left);
            
            score_matrix[curr][j] = max_val;
            
            if max_val == diag {
                traceback[i][j] = 0;
            } else if max_val == up {
                traceback[i][j] = 1;
            } else {
                traceback[i][j] = 2;
            }
        }
    }
    
    let mut aligned1 = Vec::new();
    let mut aligned2 = Vec::new();
    let mut path = Vec::new();
    let mut i = m;
    let mut j = n;
    let mut matches = 0;
    
    while i > 0 || j > 0 {
        path.push((i, j));
        
        if i > 0 && j > 0 && traceback[i][j] == 0 {
            aligned1.push(seq1_chars[i-1]);
            aligned2.push(seq2_chars[j-1]);
            if seq1_chars[i-1] == seq2_chars[j-1] {
                matches += 1;
            }
            i -= 1;
            j -= 1;
        } else if i > 0 && (j == 0 || traceback[i][j] == 1) {
            aligned1.push(seq1_chars[i-1]);
            aligned2.push('-');
            i -= 1;
        } else {
            aligned1.push('-');
            aligned2.push(seq2_chars[j-1]);
            j -= 1;
        }
    }
    
    aligned1.reverse();
    aligned2.reverse();
    path.reverse();
    
    let similarity = if aligned1.len() > 0 {
        matches as f64 / aligned1.len() as f64 * 100.0
    } else {
        0.0
    };
    
    AlignmentResult {
        score: score_matrix[m % 2][n],
        aligned_seq1: aligned1.into_iter().collect(),
        aligned_seq2: aligned2.into_iter().collect(),
        alignment_path: path,
        similarity,
        memory_efficient: false,
    }
}

pub fn needleman_wunsch(seq1: &str, seq2: &str, params: &ScoringParams) -> AlignmentResult {
    let config = MemoryConfig::default();
    needleman_wunsch_with_config(seq1, seq2, params, &config)
}

pub fn needleman_wunsch_with_config(seq1: &str, seq2: &str, params: &ScoringParams, config: &MemoryConfig) -> AlignmentResult {
    let m = seq1.len();
    let n = seq2.len();
    
    if config.use_linear_space && should_use_linear_space(m, n, config.long_sequence_threshold) {
        needleman_wunsch_linear(seq1, seq2, params)
    } else {
        needleman_wunsch_standard(seq1, seq2, params)
    }
}

pub fn smith_waterman_chunked(seq1: &str, seq2: &str, params: &ScoringParams, chunk_size: usize) -> AlignmentResult {
    let seq1_chars: Vec<char> = seq1.chars().collect();
    let seq2_chars: Vec<char> = seq2.chars().collect();
    
    let m = seq1_chars.len();
    let n = seq2_chars.len();
    
    let mut max_score = 0;
    let mut max_i = 0;
    let mut max_j = 0;
    
    let mut score_row_prev = vec![0i32; n + 1];
    let mut score_row_curr = vec![0i32; n + 1];
    let mut traceback_row = vec![0u8; n + 1];
    
    let mut traceback_storage: Vec<Vec<u8>> = Vec::with_capacity(m);
    
    for i in 1..=m {
        score_row_curr[0] = 0;
        traceback_row[0] = 3;
        
        for j in 1..=n {
            let match_val = if seq1_chars[i-1] == seq2_chars[j-1] {
                params.match_score
            } else {
                params.mismatch_penalty
            };
            
            let diag = score_row_prev[j-1] + match_val;
            let up = score_row_prev[j] + params.gap_penalty;
            let left = score_row_curr[j-1] + params.gap_penalty;
            
            let max_val = diag.max(up).max(left).max(0);
            
            score_row_curr[j] = max_val;
            
            traceback_row[j] = if max_val == 0 {
                3
            } else if max_val == diag {
                0
            } else if max_val == up {
                1
            } else {
                2
            };
            
            if max_val > max_score {
                max_score = max_val;
                max_i = i;
                max_j = j;
            }
        }
        
        traceback_storage.push(traceback_row.clone());
        std::mem::swap(&mut score_row_prev, &mut score_row_curr);
    }
    
    let (aligned1, aligned2, path, matches) = reconstruct_alignment_sw(
        &seq1_chars,
        &seq2_chars,
        &traceback_storage,
        max_i,
        max_j,
    );
    
    let similarity = if aligned1.len() > 0 {
        matches as f64 / aligned1.len() as f64 * 100.0
    } else {
        0.0
    };
    
    AlignmentResult {
        score: max_score,
        aligned_seq1: aligned1.into_iter().collect(),
        aligned_seq2: aligned2.into_iter().collect(),
        alignment_path: path,
        similarity,
        memory_efficient: true,
    }
}

fn reconstruct_alignment_sw(
    seq1: &[char],
    seq2: &[char],
    traceback: &[Vec<u8>],
    start_i: usize,
    start_j: usize,
) -> (Vec<char>, Vec<char>, Vec<(usize, usize)>, usize) {
    let mut aligned1 = Vec::new();
    let mut aligned2 = Vec::new();
    let mut path = Vec::new();
    let mut i = start_i;
    let mut j = start_j;
    let mut matches = 0;
    
    while i > 0 && j > 0 {
        let row_idx = i - 1;
        if row_idx >= traceback.len() {
            break;
        }
        
        let tb_row = &traceback[row_idx];
        let direction = tb_row[j];
        
        if direction == 3 {
            break;
        }
        
        path.push((i, j));
        
        match direction {
            0 => {
                aligned1.push(seq1[i-1]);
                aligned2.push(seq2[j-1]);
                if seq1[i-1] == seq2[j-1] {
                    matches += 1;
                }
                i -= 1;
                j -= 1;
            }
            1 => {
                aligned1.push(seq1[i-1]);
                aligned2.push('-');
                i -= 1;
            }
            2 => {
                aligned1.push('-');
                aligned2.push(seq2[j-1]);
                j -= 1;
            }
            _ => break,
        }
    }
    
    aligned1.reverse();
    aligned2.reverse();
    path.reverse();
    
    (aligned1, aligned2, path, matches)
}

pub fn smith_waterman_standard(seq1: &str, seq2: &str, params: &ScoringParams) -> AlignmentResult {
    let seq1_chars: Vec<char> = seq1.chars().collect();
    let seq2_chars: Vec<char> = seq2.chars().collect();
    
    let m = seq1_chars.len();
    let n = seq2_chars.len();
    
    let mut score_matrix = vec![vec![0i32; n + 1]; m + 1];
    let mut traceback = vec![vec![0u8; n + 1]; m + 1];
    
    let mut max_score = 0;
    let mut max_i = 0;
    let mut max_j = 0;
    
    for i in 1..=m {
        for j in 1..=n {
            let match_val = if seq1_chars[i-1] == seq2_chars[j-1] {
                params.match_score
            } else {
                params.mismatch_penalty
            };
            
            let diag = score_matrix[i-1][j-1] + match_val;
            let up = score_matrix[i-1][j] + params.gap_penalty;
            let left = score_matrix[i][j-1] + params.gap_penalty;
            
            let max_val = diag.max(up).max(left).max(0);
            
            score_matrix[i][j] = max_val;
            
            if max_val == 0 {
                traceback[i][j] = 3;
            } else if max_val == diag {
                traceback[i][j] = 0;
            } else if max_val == up {
                traceback[i][j] = 1;
            } else {
                traceback[i][j] = 2;
            }
            
            if max_val > max_score {
                max_score = max_val;
                max_i = i;
                max_j = j;
            }
        }
    }
    
    let mut aligned1 = Vec::new();
    let mut aligned2 = Vec::new();
    let mut path = Vec::new();
    let mut i = max_i;
    let mut j = max_j;
    let mut matches = 0;
    
    while i > 0 && j > 0 && score_matrix[i][j] != 0 {
        path.push((i, j));
        
        if traceback[i][j] == 0 {
            aligned1.push(seq1_chars[i-1]);
            aligned2.push(seq2_chars[j-1]);
            if seq1_chars[i-1] == seq2_chars[j-1] {
                matches += 1;
            }
            i -= 1;
            j -= 1;
        } else if traceback[i][j] == 1 {
            aligned1.push(seq1_chars[i-1]);
            aligned2.push('-');
            i -= 1;
        } else if traceback[i][j] == 2 {
            aligned1.push('-');
            aligned2.push(seq2_chars[j-1]);
            j -= 1;
        } else {
            break;
        }
    }
    
    aligned1.reverse();
    aligned2.reverse();
    path.reverse();
    
    let similarity = if aligned1.len() > 0 {
        matches as f64 / aligned1.len() as f64 * 100.0
    } else {
        0.0
    };
    
    AlignmentResult {
        score: max_score,
        aligned_seq1: aligned1.into_iter().collect(),
        aligned_seq2: aligned2.into_iter().collect(),
        alignment_path: path,
        similarity,
        memory_efficient: false,
    }
}

pub fn smith_waterman(seq1: &str, seq2: &str, params: &ScoringParams) -> AlignmentResult {
    let config = MemoryConfig::default();
    smith_waterman_with_config(seq1, seq2, params, &config)
}

pub fn smith_waterman_with_config(seq1: &str, seq2: &str, params: &ScoringParams, config: &MemoryConfig) -> AlignmentResult {
    let m = seq1.len();
    let n = seq2.len();
    
    if should_use_linear_space(m, n, config.long_sequence_threshold) {
        smith_waterman_chunked(seq1, seq2, params, config.chunk_size)
    } else {
        smith_waterman_standard(seq1, seq2, params)
    }
}

pub fn parse_fasta(content: &str) -> Vec<(String, String)> {
    let mut sequences = Vec::new();
    let mut current_name = String::new();
    let mut current_seq = String::new();
    
    for line in content.lines() {
        let line = line.trim();
        if line.is_empty() {
            continue;
        }
        if line.starts_with('>') {
            if !current_name.is_empty() {
                sequences.push((current_name.clone(), current_seq.clone()));
            }
            current_name = line[1..].to_string();
            current_seq.clear();
        } else {
            current_seq.push_str(line);
        }
    }
    
    if !current_name.is_empty() {
        sequences.push((current_name, current_seq));
    }
    
    sequences
}

#[cfg(test)]
mod tests {
    use super::*;
    
    #[test]
    fn test_needleman_wunsch_linear_vs_standard() {
        let seq1 = "ATCGATCGATCG";
        let seq2 = "ATCGATGGATCG";
        let params = ScoringParams::default();
        
        let result_linear = needleman_wunsch_linear(seq1, seq2, &params);
        let result_standard = needleman_wunsch_standard(seq1, seq2, &params);
        
        assert_eq!(result_linear.score, result_standard.score);
        assert_eq!(result_linear.aligned_seq1, result_standard.aligned_seq1);
        assert_eq!(result_linear.aligned_seq2, result_standard.aligned_seq2);
    }
    
    #[test]
    fn test_smith_waterman_chunked_vs_standard() {
        let seq1 = "ATCGATCGATCG";
        let seq2 = "ATCGATGGATCG";
        let params = ScoringParams::default();
        
        let result_chunked = smith_waterman_chunked(seq1, seq2, &params, 1000);
        let result_standard = smith_waterman_standard(seq1, seq2, &params);
        
        assert_eq!(result_chunked.score, result_standard.score);
    }
    
    #[test]
    fn test_memory_estimation() {
        let m = 10000;
        let n = 10000;
        
        let standard_mem = (m + 1) * (n + 1) * 5;
        let linear_mem = estimate_memory(m, n);
        
        assert!(linear_mem < standard_mem / 100);
    }
    
    #[test]
    fn test_should_use_linear_space() {
        assert!(!should_use_linear_space(1000, 1000, 2000));
        assert!(should_use_linear_space(3000, 3000, 2000));
        assert!(should_use_linear_space(10000, 100, 2000));
    }
}
