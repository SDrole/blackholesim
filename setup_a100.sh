#!/usr/bin/env bash
# Setup + build + quick test on an A100 GPU pod (RunPod/Vast.ai, image
# nvidia/cuda:*-devel-ubuntu*). To be run once the repository is cloned on the pod:
#   bash setup_a100.sh
set -euo pipefail

echo "=== 1/4 : dependances ==="
apt-get update -qq
apt-get install -y -qq cmake build-essential

echo "=== 2/4 : verification GPU / CUDA ==="
nvcc --version
nvidia-smi --query-gpu=name,compute_cap --format=csv
echo "-> compute_cap must be 8.0 for an A100 (otherwise fix CUDA_ARCHITECTURES in CMakeLists.txt)"

echo "=== 3/4 : compilation (Release, CUDA auto-detecte) ==="
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j"$(nproc)"

echo "=== 4/4 : quick test render (480x270, must use the GPU backend) ==="
./build/blackholesim 480 270 1 0.9 output

echo ""
echo "OK -- build + GPU rendering working. Check the 'Backend' line above"
echo "in the program output: it must show GPU, not CPU."
