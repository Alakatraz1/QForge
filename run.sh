#!/usr/bin/env bash
set -euo pipefail

# ==============================================================================
#  QForge — One-Command Launcher (Linux / macOS)
#  Auto-detects NVIDIA CUDA GPU -> falls back seamlessly to multi-threaded CPU.
#  Zero external library dependencies. Just: git clone && ./run.sh
# ==============================================================================

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"

mkdir -p build

# Check if user explicitly asked for CPU-only mode
CPU_ONLY=0
for arg in "$@"; do
    if [[ "$arg" == "--cpu-only" ]]; then
        CPU_ONLY=1
    fi
done

CXX=""
if command -v g++ >/dev/null 2>&1; then
    CXX="g++"
elif command -v clang++ >/dev/null 2>&1; then
    CXX="clang++"
fi

SRCS=(
    "src/main.cpp"
    "src/kronecker_engine.cpp"
    "src/stride_engine.cpp"
    "src/algorithms.cpp"
    "src/visualizer.cpp"
    "src/live_server.cpp"
)

BIN="build/qforge"
BUILT_WITH="prebuilt"

build_cpu() {
    echo "[QForge] Building pure C++20 multi-threaded CPU engine with $CXX..."
    rm -f "$BIN"
    "$CXX" -O3 -std=c++20 -pthread -Iinclude "${SRCS[@]}" -o "$BIN"
    BUILT_WITH="CPU ($CXX)"
}

build_cuda_nvcc() {
    local nvcc_bin="$1"
    local sm_arch="$2"
    local cuda_root
    cuda_root="$(dirname "$(dirname "$nvcc_bin")")"
    local cuda_lib="$cuda_root/lib64"
    [[ ! -d "$cuda_lib" ]] && cuda_lib="$cuda_root/lib"

    local extra_flags=()
    if [[ "$CXX" == "g++" ]]; then
        local gcc_maj
        gcc_maj="$(g++ -dumpversion | cut -d. -f1)"
        if [[ "$gcc_maj" -ge 13 ]]; then
            extra_flags+=("-allow-unsupported-compiler")
        fi
    fi

    echo "[QForge] Trying CUDA build ($sm_arch) with nvcc..."
    rm -f build/cuda_backend.o "$BIN"
    "$nvcc_bin" -O3 -std=c++17 "${extra_flags[@]}" -arch="$sm_arch" \
        -DQFORGE_ENABLE_CUDA -Iinclude -c src/cuda_backend.cu -o build/cuda_backend.o >/dev/null 2>&1 || return 1
    "$CXX" -O3 -std=c++20 -pthread -DQFORGE_ENABLE_CUDA -Iinclude \
        "${SRCS[@]}" build/cuda_backend.o -L"$cuda_lib" -Wl,-rpath,"$cuda_lib" -lcudart -o "$BIN" || return 1
    BUILT_WITH="CUDA ($sm_arch) via nvcc + $CXX"
    return 0
}

build_cuda_clang() {
    local nvcc_bin="$1"
    local sm_arch="$2"
    local cuda_root
    cuda_root="$(dirname "$(dirname "$nvcc_bin")")"
    local cuda_lib="$cuda_root/lib64"
    [[ ! -d "$cuda_lib" ]] && cuda_lib="$cuda_root/lib"

    local clang_bin
    clang_bin="$(command -v clang++ || true)"
    [[ -z "$clang_bin" ]] && return 1

    local gcc_dir_flag=()
    for d in /usr/lib/gcc/x86_64-linux-gnu/13 /usr/lib/gcc/x86_64-linux-gnu/12 /usr/lib/gcc/x86_64-linux-gnu/11; do
        if [[ -d "$d" && -f "$d/crtbegin.o" ]]; then
            gcc_dir_flag=("--gcc-install-dir=$d")
            break
        fi
    done

    echo "[QForge] Trying CUDA build ($sm_arch) with clang++ native CUDA backend..."
    rm -f build/cuda_backend.o "$BIN"
    "$clang_bin" -O3 -std=c++20 -x cuda --cuda-gpu-arch="$sm_arch" --cuda-path="$cuda_root" \
        "${gcc_dir_flag[@]}" -DQFORGE_ENABLE_CUDA -Iinclude -c src/cuda_backend.cu -o build/cuda_backend.o || return 1
    "$CXX" -O3 -std=c++20 -pthread -DQFORGE_ENABLE_CUDA -Iinclude \
        "${SRCS[@]}" build/cuda_backend.o -L"$cuda_lib" -Wl,-rpath,"$cuda_lib" -lcudart -o "$BIN" || return 1
    BUILT_WITH="CUDA ($sm_arch) via clang++ + $CXX"
    return 0
}

if [[ -z "$CXX" ]]; then
    if [[ -x "bin/qforge-linux-x64" ]]; then
        echo "[QForge] No C++ compiler found — running portable prebuilt binary."
        BIN="bin/qforge-linux-x64"
    else
        echo "[QForge] ERROR: No C++20 compiler (g++ or clang++) found and no prebuilt binary available."
        echo "Install with: sudo apt install g++   (Ubuntu/Debian)  or  xcode-select --install (macOS)"
        exit 1
    fi
else
    USE_CUDA=0
    NVCC_BIN=""
    SM_ARCH=""
    if [[ "$CPU_ONLY" -eq 0 ]] && command -v nvidia-smi >/dev/null 2>&1 && command -v nvcc >/dev/null 2>&1; then
        GPU_CC="$(nvidia-smi --query-gpu=compute_cap --format=csv,noheader 2>/dev/null | head -n 1 | tr -d '[:space:]' || true)"
        if [[ -n "$GPU_CC" ]]; then
            SM_ARCH="sm_${GPU_CC/./}"
            NVCC_BIN="$(command -v nvcc)"
            USE_CUDA=1
        fi
    fi

    if [[ "$USE_CUDA" -eq 1 ]]; then
        echo "[QForge] NVIDIA GPU detected ($SM_ARCH)!"
        if ! build_cuda_nvcc "$NVCC_BIN" "$SM_ARCH"; then
            if ! build_cuda_clang "$NVCC_BIN" "$SM_ARCH"; then
                echo "[QForge] CUDA build unavailable with current toolkit/GCC — falling back to pure C++20 CPU engine."
                build_cpu
            fi
        fi
    else
        build_cpu
    fi
fi

echo "[QForge] Build complete [$BUILT_WITH]. Launching..."
echo ""

# Auto-enable Live C++/CUDA Testing Server for interactive full runs
AUTO_SERVE=()
if [[ -t 1 ]]; then
    SKIP_SERVE=0
    for arg in "$@"; do
        case "$arg" in
            --no-serve|--no-report|--verify|--demo|--bench|--qasm|--help|-h|--serve|--serve-only)
                SKIP_SERVE=1
                ;;
        esac
    done
    if [[ "$SKIP_SERVE" -eq 0 ]]; then
        AUTO_SERVE=("--serve" "--open-browser")
    fi
fi

"$BIN" "$@" "${AUTO_SERVE[@]}"
