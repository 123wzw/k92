# 构建WebAssembly模块
Write-Host "Building WebAssembly module..." -ForegroundColor Green

# 检查是否安装了wasm-pack
if (-not (Get-Command "wasm-pack" -ErrorAction SilentlyContinue)) {
    Write-Host "wasm-pack not found, installing..." -ForegroundColor Yellow
    cargo install wasm-pack
}

# 构建WASM
wasm-pack build dna-alignment-wasm --target web --out-dir ../frontend/pkg

Write-Host "WASM build completed!" -ForegroundColor Green
Write-Host "Output: frontend/pkg/" -ForegroundColor Cyan
