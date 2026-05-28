# 🧬 DNA序列比对工具

高性能DNA序列比对工具，核心算法使用Rust实现，支持WebAssembly前端调用和REST API后端服务。

## 功能特性

- **核心算法**
  - ✅ Needleman-Wunsch 全局比对算法
  - ✅ Smith-Waterman 局部比对算法
  - ✅ FASTA格式文件解析

- **前端功能**
  - ✅ WebAssembly实时比对（无需后端）
  - ✅ FASTA文件上传
  - ✅ 比对结果可视化（相似性得分、比对路径）
  - ✅ 手动序列输入模式

- **后端功能**
  - ✅ REST API接口
  - ✅ 批量序列比对任务提交
  - ✅ SQLite数据库存储任务元数据
  - ✅ 任务状态查询和结果获取

## 项目结构

```
k92/
├── dna-alignment-core/      # 核心算法库（Rust）
│   ├── src/lib.rs
│   └── Cargo.toml
├── dna-alignment-wasm/      # WebAssembly绑定
│   ├── src/lib.rs
│   └── Cargo.toml
├── dna-alignment-server/    # REST API服务（Axum + SQLite）
│   ├── src/main.rs
│   └── Cargo.toml
├── frontend/                # 前端界面
│   ├── index.html
│   └── pkg/                 # WASM编译输出（build后生成）
├── examples/                # 示例文件
│   └── sample.fasta
├── build-wasm.ps1           # WASM构建脚本
└── Cargo.toml               # 工作空间配置
```

## 环境要求

### Windows环境设置

1. **安装Visual Studio Build Tools**（必需）
   ```
   下载并安装: https://visualstudio.microsoft.com/downloads/
   选择 "Desktop development with C++" 工作负载
   ```

2. **安装Rust**
   ```powershell
   winget install Rustlang.Rustup
   rustup default stable-x86_64-pc-windows-msvc
   ```

3. **安装wasm-pack**（用于构建WASM）
   ```powershell
   cargo install wasm-pack
   ```

## 构建和运行

### 1. 构建WebAssembly模块

```powershell
# 使用构建脚本
.\build-wasm.ps1

# 或手动执行
wasm-pack build dna-alignment-wasm --target web --out-dir ../frontend/pkg
```

### 2. 启动后端服务

```powershell
cd dna-alignment-server
cargo run --release
```

服务将在 `http://localhost:8080` 启动

### 3. 启动前端

```powershell
# 使用任意静态文件服务器，例如：
cd frontend
python -m http.server 8000

# 然后访问: http://localhost:8000
```

## REST API接口

### 提交单一对齐任务
```http
POST /api/tasks
Content-Type: application/json

{
  "algorithm": "needleman-wunsch",
  "seq1": "ATCGATCG",
  "seq2": "ATGGATCG",
  "match_score": 2,
  "mismatch_penalty": -1,
  "gap_penalty": -2
}
```

### 批量提交FASTA比对任务
```http
POST /api/tasks/batch
Content-Type: application/json

{
  "algorithm": "smith-waterman",
  "fasta_content": ">Seq1\nATCG\n>Seq2\nATGG\n..."
}
```

### 查询任务结果
```http
GET /api/tasks/{task_id}
```

### 获取所有任务列表
```http
GET /api/tasks
```

## 数据库结构

SQLite数据库 `alignment.db` 包含 `alignment_tasks` 表：

| 字段 | 类型 | 说明 |
|------|------|------|
| id | TEXT | 任务ID（UUID） |
| status | TEXT | 任务状态（processing/completed） |
| algorithm | TEXT | 使用的算法 |
| seq1_name | TEXT | 序列1名称 |
| seq2_name | TEXT | 序列2名称 |
| seq1_length | INTEGER | 序列1长度 |
| seq2_length | INTEGER | 序列2长度 |
| score | INTEGER | 比对得分 |
| similarity | REAL | 相似性百分比 |
| result | TEXT | 比对结果JSON |
| created_at | DATETIME | 创建时间 |
| completed_at | DATETIME | 完成时间 |

## 使用示例

### 1. 前端使用

1. 打开前端页面
2. 选择 "FASTA文件" 标签页
3. 上传 `examples/sample.fasta` 文件
4. 选择比对算法
5. 点击 "执行批量比对"

或选择 "手动输入" 标签页直接输入序列。

### 2. API使用示例

```javascript
// 提交比对任务
const response = await fetch('http://localhost:8080/api/tasks', {
  method: 'POST',
  headers: { 'Content-Type': 'application/json' },
  body: JSON.stringify({
    algorithm: 'needleman-wunsch',
    seq1: 'ATCGATCGATCG',
    seq2: 'ATCGATGGATCG'
  })
});

const result = await response.json();
console.log('Task ID:', result.task_id);

// 获取结果
const taskResponse = await fetch(`http://localhost:8080/api/tasks/${result.task_id}`);
const task = await taskResponse.json();
console.log('Score:', task.score);
console.log('Similarity:', task.similarity);
```

## 算法说明

### Needleman-Wunsch（全局比对）
- 适用于相似度较高、长度相近的序列
- 寻找整个序列范围内的最优比对

### Smith-Waterman（局部比对）
- 适用于寻找局部相似区域
- 可以找到序列中的保守区域

### 打分参数
- **匹配得分**：相同碱基的奖励（默认: +2）
- **错配惩罚**：不同碱基的惩罚（默认: -1）
- **空位惩罚**：插入/缺失的惩罚（默认: -2）

## 开发计划

- [ ] 优化算法性能（SIMD加速）
- [ ] 添加更多比对算法
- [ ] 支持多序列比对
- [ ] 添加比对结果可视化图表
- [ ] 支持任务异步处理和进度查询

## 许可证

MIT License
