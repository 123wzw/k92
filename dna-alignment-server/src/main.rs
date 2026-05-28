use axum::{
    extract::{Path, State},
    http::StatusCode,
    routing::{get, post},
    Json, Router,
};
use serde::{Deserialize, Serialize};
use sqlx::{sqlite::SqlitePoolOptions, SqlitePool};
use chrono::{DateTime, Utc};
use uuid::Uuid;
use std::sync::Arc;
use tower_http::cors::{Any, CorsLayer};

use dna_alignment_core::{
    needleman_wunsch_with_config, smith_waterman_with_config, parse_fasta,
    AlignmentResult, ScoringParams, MemoryConfig, estimate_memory,
    build_phylo_tree, compute_distance_matrix,
    neighbor_joining, upgma,
    parse_phylip_distance, to_phylip_distance,
};

#[derive(Serialize, Deserialize)]
pub struct AlignmentTask {
    pub id: String,
    pub status: String,
    pub algorithm: String,
    pub seq1_name: String,
    pub seq2_name: String,
    pub seq1_length: i32,
    pub seq2_length: i32,
    pub score: Option<i32>,
    pub similarity: Option<f64>,
    pub result: Option<String>,
    pub created_at: DateTime<Utc>,
    pub completed_at: Option<DateTime<Utc>>,
}

#[derive(Deserialize)]
pub struct AlignmentRequest {
    pub algorithm: String,
    pub seq1: String,
    pub seq2: String,
    pub seq1_name: Option<String>,
    pub seq2_name: Option<String>,
    pub match_score: Option<i32>,
    pub mismatch_penalty: Option<i32>,
    pub gap_penalty: Option<i32>,
    pub use_linear_space: Option<bool>,
    pub chunk_size: Option<usize>,
    pub long_sequence_threshold: Option<usize>,
}

#[derive(Deserialize)]
pub struct BatchAlignmentRequest {
    pub algorithm: String,
    pub fasta_content: String,
    pub match_score: Option<i32>,
    pub mismatch_penalty: Option<i32>,
    pub gap_penalty: Option<i32>,
    pub use_linear_space: Option<bool>,
    pub chunk_size: Option<usize>,
    pub long_sequence_threshold: Option<usize>,
}

#[derive(Deserialize)]
pub struct MemoryEstimateRequest {
    pub seq1_length: usize,
    pub seq2_length: usize,
}

#[derive(Serialize)]
pub struct MemoryEstimateResponse {
    pub estimated_bytes: usize,
    pub estimated_mb: f64,
    pub use_linear_space: bool,
    pub recommendation: String,
}

#[derive(Deserialize)]
pub struct PhyloTreeRequest {
    pub fasta_content: String,
    pub algorithm: Option<String>,
}

#[derive(Deserialize)]
pub struct PhylipTreeRequest {
    pub phylip_content: String,
    pub algorithm: Option<String>,
}

#[derive(Deserialize)]
pub struct DistanceMatrixRequest {
    pub fasta_content: String,
}

#[derive(Serialize)]
pub struct PhyloTreeResponse {
    pub newick: String,
    pub tree_json: serde_json::Value,
    pub algorithm: String,
    pub distance_matrix: Vec<Vec<f64>>,
    pub taxon_names: Vec<String>,
    pub phylip_format: String,
}

#[derive(Serialize)]
pub struct DistanceMatrixResponse {
    pub names: Vec<String>,
    pub matrix: Vec<Vec<f64>>,
    pub phylip_format: String,
}

#[derive(Serialize)]
pub struct TaskResponse {
    pub task_id: String,
    pub status: String,
}

#[derive(Serialize)]
pub struct BatchResponse {
    pub task_ids: Vec<String>,
    pub count: usize,
}

struct AppState {
    pool: SqlitePool,
}

async fn init_db(pool: &SqlitePool) -> Result<(), sqlx::Error> {
    sqlx::query(
        r#"
        CREATE TABLE IF NOT EXISTS alignment_tasks (
            id TEXT PRIMARY KEY,
            status TEXT NOT NULL,
            algorithm TEXT NOT NULL,
            seq1_name TEXT NOT NULL,
            seq2_name TEXT NOT NULL,
            seq1_length INTEGER NOT NULL,
            seq2_length INTEGER NOT NULL,
            score INTEGER,
            similarity REAL,
            result TEXT,
            created_at DATETIME NOT NULL,
            completed_at DATETIME
        )
        "#,
    )
    .execute(pool)
    .await?;
    Ok(())
}

async fn create_task(
    State(state): State<Arc<AppState>>,
    Json(req): Json<AlignmentRequest>,
) -> Result<Json<TaskResponse>, StatusCode> {
    let task_id = Uuid::new_v4().to_string();
    
    let params = ScoringParams {
        match_score: req.match_score.unwrap_or(2),
        mismatch_penalty: req.mismatch_penalty.unwrap_or(-1),
        gap_penalty: req.gap_penalty.unwrap_or(-2),
    };
    
    let mem_config = MemoryConfig {
        use_linear_space: req.use_linear_space.unwrap_or(true),
        chunk_size: req.chunk_size.unwrap_or(1000),
        long_sequence_threshold: req.long_sequence_threshold.unwrap_or(2000),
    };
    
    let seq1_name = req.seq1_name.unwrap_or_else(|| "Sequence 1".to_string());
    let seq2_name = req.seq2_name.unwrap_or_else(|| "Sequence 2".to_string());
    
    sqlx::query(
        r#"
        INSERT INTO alignment_tasks 
        (id, status, algorithm, seq1_name, seq2_name, seq1_length, seq2_length, created_at)
        VALUES (?, ?, ?, ?, ?, ?, ?, ?)
        "#,
    )
    .bind(&task_id)
    .bind("processing")
    .bind(&req.algorithm)
    .bind(&seq1_name)
    .bind(&seq2_name)
    .bind(req.seq1.len() as i32)
    .bind(req.seq2.len() as i32)
    .bind(Utc::now())
    .execute(&state.pool)
    .await
    .map_err(|_| StatusCode::INTERNAL_SERVER_ERROR)?;
    
    let result: AlignmentResult = if req.algorithm.to_lowercase() == "smith-waterman" {
        smith_waterman_with_config(&req.seq1, &req.seq2, &params, &mem_config)
    } else {
        needleman_wunsch_with_config(&req.seq1, &req.seq2, &params, &mem_config)
    };
    
    let result_json = serde_json::to_string(&result).map_err(|_| StatusCode::INTERNAL_SERVER_ERROR)?;
    
    sqlx::query(
        r#"
        UPDATE alignment_tasks 
        SET status = 'completed', score = ?, similarity = ?, result = ?, completed_at = ?
        WHERE id = ?
        "#,
    )
    .bind(result.score)
    .bind(result.similarity)
    .bind(result_json)
    .bind(Utc::now())
    .bind(&task_id)
    .execute(&state.pool)
    .await
    .map_err(|_| StatusCode::INTERNAL_SERVER_ERROR)?;
    
    Ok(Json(TaskResponse {
        task_id,
        status: "completed".to_string(),
    }))
}

async fn create_batch_tasks(
    State(state): State<Arc<AppState>>,
    Json(req): Json<BatchAlignmentRequest>,
) -> Result<Json<BatchResponse>, StatusCode> {
    let sequences = parse_fasta(&req.fasta_content);
    
    if sequences.len() < 2 {
        return Err(StatusCode::BAD_REQUEST);
    }
    
    let params = ScoringParams {
        match_score: req.match_score.unwrap_or(2),
        mismatch_penalty: req.mismatch_penalty.unwrap_or(-1),
        gap_penalty: req.gap_penalty.unwrap_or(-2),
    };
    
    let mem_config = MemoryConfig {
        use_linear_space: req.use_linear_space.unwrap_or(true),
        chunk_size: req.chunk_size.unwrap_or(1000),
        long_sequence_threshold: req.long_sequence_threshold.unwrap_or(2000),
    };
    
    let mut task_ids = Vec::new();
    
    for i in 0..sequences.len() {
        for j in (i + 1)..sequences.len() {
            let task_id = Uuid::new_v4().to_string();
            let (name1, seq1) = &sequences[i];
            let (name2, seq2) = &sequences[j];
            
            sqlx::query(
                r#"
                INSERT INTO alignment_tasks 
                (id, status, algorithm, seq1_name, seq2_name, seq1_length, seq2_length, created_at)
                VALUES (?, ?, ?, ?, ?, ?, ?, ?)
                "#,
            )
            .bind(&task_id)
            .bind("processing")
            .bind(&req.algorithm)
            .bind(name1)
            .bind(name2)
            .bind(seq1.len() as i32)
            .bind(seq2.len() as i32)
            .bind(Utc::now())
            .execute(&state.pool)
            .await
            .map_err(|_| StatusCode::INTERNAL_SERVER_ERROR)?;
            
            let result: AlignmentResult = if req.algorithm.to_lowercase() == "smith-waterman" {
                smith_waterman_with_config(seq1, seq2, &params, &mem_config)
            } else {
                needleman_wunsch_with_config(seq1, seq2, &params, &mem_config)
            };
            
            let result_json = serde_json::to_string(&result).map_err(|_| StatusCode::INTERNAL_SERVER_ERROR)?;
            
            sqlx::query(
                r#"
                UPDATE alignment_tasks 
                SET status = 'completed', score = ?, similarity = ?, result = ?, completed_at = ?
                WHERE id = ?
                "#,
            )
            .bind(result.score)
            .bind(result.similarity)
            .bind(result_json)
            .bind(Utc::now())
            .bind(&task_id)
            .execute(&state.pool)
            .await
            .map_err(|_| StatusCode::INTERNAL_SERVER_ERROR)?;
            
            task_ids.push(task_id);
        }
    }
    
    Ok(Json(BatchResponse {
        task_ids,
        count: sequences.len(),
    }))
}

async fn estimate_memory_handler(
    Json(req): Json<MemoryEstimateRequest>,
) -> Json<MemoryEstimateResponse> {
    let estimated_bytes = estimate_memory(req.seq1_length, req.seq2_length);
    let estimated_mb = estimated_bytes as f64 / (1024.0 * 1024.0);
    let threshold = MemoryConfig::default().long_sequence_threshold;
    let use_linear_space = req.seq1_length > threshold || req.seq2_length > threshold;
    
    let recommendation = if estimated_mb > 100.0 {
        "序列较长，强烈建议使用线性空间算法".to_string()
    } else if estimated_mb > 50.0 {
        "建议使用线性空间算法以节省内存".to_string()
    } else {
        "内存需求在合理范围内".to_string()
    };
    
    Json(MemoryEstimateResponse {
        estimated_bytes,
        estimated_mb,
        use_linear_space,
        recommendation,
    })
}

async fn build_phylo_tree_handler(
    Json(req): Json<PhyloTreeRequest>,
) -> Result<Json<PhyloTreeResponse>, StatusCode> {
    let sequences = parse_fasta(&req.fasta_content);
    if sequences.len() < 2 {
        return Err(StatusCode::BAD_REQUEST);
    }

    let algorithm = req.algorithm.as_deref().unwrap_or("neighbor-joining");
    let result = build_phylo_tree(&sequences, algorithm);

    let dm = compute_distance_matrix(&sequences);
    let phylip_format = to_phylip_distance(&dm);
    let tree_json = serde_json::to_value(&result.tree_json).map_err(|_| StatusCode::INTERNAL_SERVER_ERROR)?;

    Ok(Json(PhyloTreeResponse {
        newick: result.newick,
        tree_json,
        algorithm: result.algorithm,
        distance_matrix: result.distance_matrix,
        taxon_names: result.taxon_names,
        phylip_format,
    }))
}

async fn build_phylo_tree_from_phylip_handler(
    Json(req): Json<PhylipTreeRequest>,
) -> Result<Json<PhyloTreeResponse>, StatusCode> {
    let dm = parse_phylip_distance(&req.phylip_content).map_err(|_| StatusCode::BAD_REQUEST)?;
    if dm.size() < 2 {
        return Err(StatusCode::BAD_REQUEST);
    }

    let algorithm = req.algorithm.as_deref().unwrap_or("neighbor-joining");
    let tree = match algorithm {
        "upgma" => upgma(&dm),
        _ => neighbor_joining(&dm),
    };

    let newick = format!("{};", tree.to_newick());
    let tree_json = tree.to_json();
    let algo_name = match algorithm {
        "upgma" => "UPGMA",
        _ => "Neighbor-Joining",
    };
    let phylip_format = to_phylip_distance(&dm);
    let tree_json_val = serde_json::to_value(&tree_json).map_err(|_| StatusCode::INTERNAL_SERVER_ERROR)?;

    Ok(Json(PhyloTreeResponse {
        newick,
        tree_json: tree_json_val,
        algorithm: algo_name.to_string(),
        distance_matrix: dm.matrix.clone(),
        taxon_names: dm.names,
        phylip_format,
    }))
}

async fn compute_distance_matrix_handler(
    Json(req): Json<DistanceMatrixRequest>,
) -> Result<Json<DistanceMatrixResponse>, StatusCode> {
    let sequences = parse_fasta(&req.fasta_content);
    if sequences.is_empty() {
        return Err(StatusCode::BAD_REQUEST);
    }

    let dm = compute_distance_matrix(&sequences);
    let phylip_format = to_phylip_distance(&dm);

    Ok(Json(DistanceMatrixResponse {
        names: dm.names,
        matrix: dm.matrix,
        phylip_format,
    }))
}

async fn get_task(
    State(state): State<Arc<AppState>>,
    Path(task_id): Path<String>,
) -> Result<Json<AlignmentTask>, StatusCode> {
    let task = sqlx::query_as::<_, AlignmentTask>(
        r#"
        SELECT id, status, algorithm, seq1_name, seq2_name, seq1_length, seq2_length, 
               score, similarity, result, created_at, completed_at
        FROM alignment_tasks WHERE id = ?
        "#,
    )
    .bind(task_id)
    .fetch_optional(&state.pool)
    .await
    .map_err(|_| StatusCode::INTERNAL_SERVER_ERROR)?;
    
    match task {
        Some(task) => Ok(Json(task)),
        None => Err(StatusCode::NOT_FOUND),
    }
}

async fn list_tasks(State(state): State<Arc<AppState>>) -> Result<Json<Vec<AlignmentTask>>, StatusCode> {
    let tasks = sqlx::query_as::<_, AlignmentTask>(
        r#"
        SELECT id, status, algorithm, seq1_name, seq2_name, seq1_length, seq2_length, 
               score, similarity, result, created_at, completed_at
        FROM alignment_tasks ORDER BY created_at DESC LIMIT 100
        "#,
    )
    .fetch_all(&state.pool)
    .await
    .map_err(|_| StatusCode::INTERNAL_SERVER_ERROR)?;
    
    Ok(Json(tasks))
}

async fn health_check() -> &'static str {
    "OK"
}

#[tokio::main]
async fn main() -> Result<(), Box<dyn std::error::Error>> {
    let database_url = "sqlite:./alignment.db?mode=rwc";
    
    let pool = SqlitePoolOptions::new()
        .max_connections(5)
        .connect(database_url)
        .await?;
    
    init_db(&pool).await?;
    
    let shared_state = Arc::new(AppState { pool });
    
    let cors = CorsLayer::new()
        .allow_origin(Any)
        .allow_methods(Any)
        .allow_headers(Any);
    
    let app = Router::new()
        .route("/health", get(health_check))
        .route("/api/tasks", post(create_task).get(list_tasks))
        .route("/api/tasks/batch", post(create_batch_tasks))
        .route("/api/tasks/:id", get(get_task))
        .route("/api/estimate-memory", post(estimate_memory_handler))
        .route("/api/phylo-tree", post(build_phylo_tree_handler))
        .route("/api/phylo-tree/phylip", post(build_phylo_tree_from_phylip_handler))
        .route("/api/distance-matrix", post(compute_distance_matrix_handler))
        .layer(cors)
        .with_state(shared_state);
    
    let addr = std::net::SocketAddr::from(([127, 0, 0, 1], 8080));
    println!("Server running on http://{}", addr);
    
    axum::Server::bind(&addr)
        .serve(app.into_make_service())
        .await?;
    
    Ok(())
}
