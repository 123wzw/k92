use serde::{Serialize, Deserialize};

#[derive(Serialize, Deserialize, Clone, Debug)]
pub struct PhyloNode {
    pub id: usize,
    pub name: Option<String>,
    pub distance: f64,
    pub left: Option<Box<PhyloNode>>,
    pub right: Option<Box<PhyloNode>>,
}

impl PhyloNode {
    pub fn leaf(id: usize, name: String) -> Self {
        PhyloNode {
            id,
            name: Some(name),
            distance: 0.0,
            left: None,
            right: None,
        }
    }

    pub fn internal(id: usize, left: PhyloNode, right: PhyloNode, distance: f64) -> Self {
        PhyloNode {
            id,
            name: None,
            distance,
            left: Some(Box::new(left)),
            right: Some(Box::new(right)),
        }
    }

    pub fn is_leaf(&self) -> bool {
        self.left.is_none() && self.right.is_none()
    }

    pub fn to_newick(&self) -> String {
        if self.is_leaf() {
            let name = self.name.as_deref().unwrap_or("unnamed");
            if self.distance.abs() > f64::EPSILON {
                format!("{}:{}", name, format_distance(self.distance))
            } else {
                name.to_string()
            }
        } else {
            let left_str = self.left.as_ref().map(|n| n.to_newick()).unwrap_or_default();
            let right_str = self.right.as_ref().map(|n| n.to_newick()).unwrap_or_default();
            if self.distance.abs() > f64::EPSILON {
                format!("({},{}){}", left_str, right_str, format!(":{}", format_distance(self.distance)))
            } else {
                format!("({},{})", left_str, right_str)
            }
        }
    }

    pub fn to_json(&self) -> PhyloTreeNode {
        PhyloTreeNode {
            id: self.id,
            name: self.name.clone(),
            distance: self.distance,
            children: match (&self.left, &self.right) {
                (Some(l), Some(r)) => vec![l.to_json(), r.to_json()],
                _ => vec![],
            },
        }
    }
}

#[derive(Serialize, Deserialize, Clone, Debug)]
pub struct PhyloTreeNode {
    pub id: usize,
    pub name: Option<String>,
    pub distance: f64,
    pub children: Vec<PhyloTreeNode>,
}

#[derive(Serialize, Deserialize, Clone, Debug)]
pub struct PhyloTreeResult {
    pub newick: String,
    pub tree_json: PhyloTreeNode,
    pub algorithm: String,
    pub distance_matrix: Vec<Vec<f64>>,
    pub taxon_names: Vec<String>,
}

#[derive(Serialize, Deserialize, Clone, Debug)]
pub struct DistanceMatrix {
    pub names: Vec<String>,
    pub matrix: Vec<Vec<f64>>,
}

impl DistanceMatrix {
    pub fn new(names: Vec<String>) -> Self {
        let n = names.len();
        DistanceMatrix {
            names,
            matrix: vec![vec![0.0; n]; n],
        }
    }

    pub fn size(&self) -> usize {
        self.names.len()
    }

    pub fn get(&self, i: usize, j: usize) -> f64 {
        self.matrix[i][j]
    }

    pub fn set(&mut self, i: usize, j: usize, val: f64) {
        self.matrix[i][j] = val;
        self.matrix[j][i] = val;
    }
}

pub fn compute_distance_matrix(sequences: &[(String, String)]) -> DistanceMatrix {
    let n = sequences.len();
    let names: Vec<String> = sequences.iter().map(|(name, _)| name.clone()).collect();
    let mut dm = DistanceMatrix::new(names);

    for i in 0..n {
        for j in (i + 1)..n {
            let dist = jukes_cantor_distance(&sequences[i].1, &sequences[j].1);
            dm.set(i, j, dist);
        }
    }

    dm
}

pub fn p_distance(seq1: &str, seq2: &str) -> f64 {
    let s1: Vec<char> = seq1.chars().collect();
    let s2: Vec<char> = seq2.chars().collect();
    let len = s1.len().min(s2.len());
    if len == 0 {
        return 0.0;
    }

    let mut mismatches = 0;
    let mut compared = 0;

    for i in 0..len {
        if s1[i] == '-' || s2[i] == '-' {
            continue;
        }
        compared += 1;
        if s1[i] != s2[i] {
            mismatches += 1;
        }
    }

    if compared == 0 {
        return 0.0;
    }
    mismatches as f64 / compared as f64
}

pub fn jukes_cantor_distance(seq1: &str, seq2: &str) -> f64 {
    let p = p_distance(seq1, seq2);
    if p >= 0.75 {
        return 3.0;
    }
    let d = -0.75 * (1.0 - (4.0 / 3.0) * p).ln();
    if d.is_nan() || d.is_infinite() {
        3.0
    } else {
        d
    }
}

pub fn neighbor_joining(dm: &DistanceMatrix) -> PhyloNode {
    let n = dm.size();
    if n == 0 {
        return PhyloNode::leaf(0, "empty".to_string());
    }
    if n == 1 {
        return PhyloNode::leaf(0, dm.names[0].clone());
    }
    if n == 2 {
        let dist = dm.get(0, 1) / 2.0;
        let left = PhyloNode::leaf(0, dm.names[0].clone());
        let right = PhyloNode::leaf(1, dm.names[1].clone());
        let mut root = PhyloNode::internal(n, left, right, 0.0);
        if let Some(ref mut l) = root.left {
            l.distance = dist;
        }
        if let Some(ref mut r) = root.right {
            r.distance = dist;
        }
        return root;
    }

    let mut active: Vec<usize> = (0..n).collect();
    let mut dist = dm.matrix.clone();
    let mut next_id = n;
    let mut node_map: Vec<Option<PhyloNode>> = (0..n)
        .map(|i| Some(PhyloNode::leaf(i, dm.names[i].clone())))
        .collect();

    while active.len() > 2 {
        let k = active.len();
        let mut row_sums = vec![0.0; k];
        for i in 0..k {
            for j in 0..k {
                if i != j {
                    row_sums[i] += dist[active[i]][active[j]];
                }
            }
        }

        let mut min_q = f64::MAX;
        let mut min_i = 0;
        let mut min_j = 1;

        for i in 0..k {
            for j in (i + 1)..k {
                let ai = active[i];
                let aj = active[j];
                let q = (k as f64 - 2.0) * dist[ai][aj]
                    - row_sums[i]
                    - row_sums[j];
                if q < min_q {
                    min_q = q;
                    min_i = i;
                    min_j = j;
                }
            }
        }

        let ai = active[min_i];
        let aj = active[min_j];
        let d_ij = dist[ai][aj];

        let dist_i_u = d_ij / 2.0 + (row_sums[min_i] - row_sums[min_j]) / (2.0 * (k as f64 - 2.0));
        let dist_j_u = d_ij - dist_i_u;

        let left_node = node_map[ai].take().unwrap();
        let mut left_node = left_node;
        left_node.distance = dist_i_u.max(0.0);

        let right_node = node_map[aj].take().unwrap();
        let mut right_node = right_node;
        right_node.distance = dist_j_u.max(0.0);

        let new_node = PhyloNode::internal(next_id, left_node, right_node, 0.0);
        node_map.push(Some(new_node));

        let new_size = dist.len() + 1;
        for row in dist.iter_mut() {
            row.resize(new_size, 0.0);
        }
        dist.push(vec![0.0; new_size]);

        for &m in &active {
            if m != ai && m != aj {
                let new_dist = (dist[ai][m] + dist[aj][m] - d_ij) / 2.0;
                dist[next_id][m] = new_dist;
                dist[m][next_id] = new_dist;
            }
        }

        if min_j > min_i {
            active.remove(min_j);
            active.remove(min_i);
        } else {
            active.remove(min_i);
            active.remove(min_j);
        }
        active.push(next_id);
        next_id += 1;
    }

    let ai = active[0];
    let aj = active[1];
    let d = dist[ai][aj];

    let left_node = node_map[ai].take().unwrap();
    let mut left_node = left_node;
    left_node.distance = d / 2.0;

    let right_node = node_map[aj].take().unwrap();
    let mut right_node = right_node;
    right_node.distance = d / 2.0;

    PhyloNode::internal(next_id, left_node, right_node, 0.0)
}

pub fn upgma(dm: &DistanceMatrix) -> PhyloNode {
    let n = dm.size();
    if n == 0 {
        return PhyloNode::leaf(0, "empty".to_string());
    }
    if n == 1 {
        return PhyloNode::leaf(0, dm.names[0].clone());
    }

    let mut cluster_heights: Vec<f64> = vec![0.0; n];
    let mut cluster_sizes: Vec<usize> = vec![1; n];
    let mut active: Vec<usize> = (0..n).collect();
    let mut dist = dm.matrix.clone();
    let mut next_id = n;
    let mut node_map: Vec<Option<PhyloNode>> = (0..n)
        .map(|i| Some(PhyloNode::leaf(i, dm.names[i].clone())))
        .collect();

    while active.len() > 1 {
        let mut min_dist = f64::MAX;
        let mut min_i = 0;
        let mut min_j = 1;

        for i in 0..active.len() {
            for j in (i + 1)..active.len() {
                let d = dist[active[i]][active[j]];
                if d < min_dist {
                    min_dist = d;
                    min_i = i;
                    min_j = j;
                }
            }
        }

        let ai = active[min_i];
        let aj = active[min_j];
        let new_height = min_dist / 2.0;

        let left_node = node_map[ai].take().unwrap();
        let mut left_node = left_node;
        left_node.distance = new_height - cluster_heights[ai];

        let right_node = node_map[aj].take().unwrap();
        let mut right_node = right_node;
        right_node.distance = new_height - cluster_heights[aj];

        let new_node = PhyloNode::internal(next_id, left_node, right_node, 0.0);
        node_map.push(Some(new_node));

        cluster_heights.push(new_height);
        cluster_sizes.push(cluster_sizes[ai] + cluster_sizes[aj]);

        let new_size = dist.len() + 1;
        for row in dist.iter_mut() {
            row.resize(new_size, 0.0);
        }
        dist.push(vec![0.0; new_size]);

        for &m in &active {
            if m != ai && m != aj {
                let size_i = cluster_sizes[ai] as f64;
                let size_j = cluster_sizes[aj] as f64;
                let new_dist = (size_i * dist[ai][m] + size_j * dist[aj][m]) / (size_i + size_j);
                dist[next_id][m] = new_dist;
                dist[m][next_id] = new_dist;
            }
        }

        if min_j > min_i {
            active.remove(min_j);
            active.remove(min_i);
        } else {
            active.remove(min_i);
            active.remove(min_j);
        }
        active.push(next_id);
        next_id += 1;
    }

    node_map[active[0]].take().unwrap()
}

pub fn build_phylo_tree(
    sequences: &[(String, String)],
    algorithm: &str,
) -> PhyloTreeResult {
    let dm = compute_distance_matrix(sequences);
    let tree = match algorithm.to_lowercase().as_str() {
        "upgma" => upgma(&dm),
        _ => neighbor_joining(&dm),
    };

    let newick = format!("{};", tree.to_newick());
    let tree_json = tree.to_json();
    let algo_name = match algorithm.to_lowercase().as_str() {
        "upgma" => "UPGMA",
        _ => "Neighbor-Joining",
    };

    PhyloTreeResult {
        newick,
        tree_json,
        algorithm: algo_name.to_string(),
        distance_matrix: dm.matrix.clone(),
        taxon_names: dm.names,
    }
}

pub fn parse_phylip_distance(content: &str) -> Result<DistanceMatrix, String> {
    let lines: Vec<&str> = content.lines().collect();
    if lines.is_empty() {
        return Err("Empty PHYLIP input".to_string());
    }

    let n: usize = lines[0].trim().parse().map_err(|_| "Invalid species count")?;
    if n == 0 {
        return Err("Species count is zero".to_string());
    }

    let mut names = Vec::with_capacity(n);
    let mut matrix = vec![vec![0.0; n]; n];

    for i in 0..n {
        if i + 1 >= lines.len() {
            return Err(format!("Missing data for species {}", i));
        }
        let line = lines[i + 1].trim();
        let parts: Vec<&str> = line.splitn(2, |c: char| !c.is_alphanumeric() && c != '_' && c != '-')
            .filter(|s| !s.is_empty())
            .collect();

        if parts.is_empty() {
            return Err(format!("Cannot parse species name at line {}", i + 1));
        }

        names.push(parts[0].to_string());

        let data_start = line.find(|c: char| c.is_whitespace()).unwrap_or(line.len());
        let data_str = &line[data_start..];
        let values: Vec<f64> = data_str
            .split_whitespace()
            .filter_map(|s| s.parse::<f64>().ok())
            .collect();

        for j in 0..values.len().min(n) {
            matrix[i][j] = values[j];
            if j < i {
                matrix[j][i] = values[j];
            }
        }
    }

    for i in 0..n {
        for j in 0..n {
            if i != j && matrix[i][j] == 0.0 {
                matrix[i][j] = matrix[j][i];
            }
        }
    }

    Ok(DistanceMatrix { names, matrix })
}

pub fn to_phylip_distance(dm: &DistanceMatrix) -> String {
    let n = dm.size();
    let mut output = format!("    {}\n", n);

    for i in 0..n {
        let name = if dm.names[i].len() > 10 {
            &dm.names[i][..10]
        } else {
            &dm.names[i]
        };
        output.push_str(&format!("{:<10}", name));
        for j in 0..n {
            output.push_str(&format!(" {:>10.6}", dm.matrix[i][j]));
        }
        output.push('\n');
    }

    output
}

fn format_distance(d: f64) -> String {
    if d.abs() < 1e-10 {
        "0".to_string()
    } else {
        format!("{:.6}", d)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_p_distance() {
        let d = p_distance("ATCG", "ATCG");
        assert!((d - 0.0).abs() < 1e-10);

        let d = p_distance("ATCG", "ATCC");
        assert!((d - 0.25).abs() < 1e-10);

        let d = p_distance("AAAA", "TTTT");
        assert!((d - 1.0).abs() < 1e-10);
    }

    #[test]
    fn test_jukes_cantor_identical() {
        let d = jukes_cantor_distance("ATCG", "ATCG");
        assert!((d - 0.0).abs() < 1e-10);
    }

    #[test]
    fn test_distance_matrix() {
        let seqs = vec![
            ("A".to_string(), "ATCG".to_string()),
            ("B".to_string(), "ATCC".to_string()),
            ("C".to_string(), "TTGG".to_string()),
        ];
        let dm = compute_distance_matrix(&seqs);
        assert_eq!(dm.size(), 3);
        assert!((dm.get(0, 0) - 0.0).abs() < 1e-10);
        assert!(dm.get(0, 1) > 0.0);
        assert!(dm.get(0, 2) > dm.get(0, 1));
    }

    #[test]
    fn test_neighbor_joining_basic() {
        let names = vec![
            "A".to_string(),
            "B".to_string(),
            "C".to_string(),
            "D".to_string(),
        ];
        let matrix = vec![
            vec![0.0, 5.0, 9.0, 9.0],
            vec![5.0, 0.0, 10.0, 10.0],
            vec![9.0, 10.0, 0.0, 8.0],
            vec![9.0, 10.0, 8.0, 0.0],
        ];
        let dm = DistanceMatrix { names, matrix };
        let tree = neighbor_joining(&dm);
        let newick = tree.to_newick();
        assert!(!newick.is_empty());
        assert!(newick.contains("A"));
        assert!(newick.contains("B"));
        assert!(newick.contains("C"));
        assert!(newick.contains("D"));
    }

    #[test]
    fn test_upgma_basic() {
        let names = vec![
            "A".to_string(),
            "B".to_string(),
            "C".to_string(),
            "D".to_string(),
        ];
        let matrix = vec![
            vec![0.0, 2.0, 8.0, 10.0],
            vec![2.0, 0.0, 8.0, 10.0],
            vec![8.0, 8.0, 0.0, 6.0],
            vec![10.0, 10.0, 6.0, 0.0],
        ];
        let dm = DistanceMatrix { names, matrix };
        let tree = upgma(&dm);
        let newick = tree.to_newick();
        assert!(!newick.is_empty());
        assert!(newick.contains("A"));
        assert!(newick.contains("D"));
    }

    #[test]
    fn test_phylip_format() {
        let names = vec![
            "A".to_string(),
            "B".to_string(),
            "C".to_string(),
        ];
        let matrix = vec![
            vec![0.0, 1.0, 2.0],
            vec![1.0, 0.0, 3.0],
            vec![2.0, 3.0, 0.0],
        ];
        let dm = DistanceMatrix { names, matrix };
        let phylip = to_phylip_distance(&dm);
        assert!(phylip.contains("3"));
        assert!(phylip.contains("A"));
    }

    #[test]
    fn test_newick_format() {
        let left = PhyloNode::leaf(0, "A".to_string());
        let right = PhyloNode::leaf(1, "B".to_string());
        let mut tree = PhyloNode::internal(2, left, right, 0.0);
        if let Some(ref mut l) = tree.left {
            l.distance = 1.5;
        }
        if let Some(ref mut r) = tree.right {
            r.distance = 1.5;
        }
        let newick = tree.to_newick();
        assert!(newick.contains("A"));
        assert!(newick.contains("B"));
    }

    #[test]
    fn test_build_phylo_tree() {
        let seqs = vec![
            ("Seq1".to_string(), "ATCGATCGATCG".to_string()),
            ("Seq2".to_string(), "ATCGATGGATCG".to_string()),
            ("Seq3".to_string(), "TTGGCTGGCTTG".to_string()),
            ("Seq4".to_string(), "TTGGCTGGCTAA".to_string()),
        ];
        let result = build_phylo_tree(&seqs, "neighbor-joining");
        assert!(!result.newick.is_empty());
        assert_eq!(result.algorithm, "Neighbor-Joining");
        assert_eq!(result.taxon_names.len(), 4);

        let result2 = build_phylo_tree(&seqs, "upgma");
        assert_eq!(result2.algorithm, "UPGMA");
    }
}
