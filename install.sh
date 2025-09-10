#!/bin/bash
set -e  # Exit on error

# Colors for output
RED='\033[0;31m'
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
NC='\033[0m' # No Color

echo -e "${GREEN}━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━${NC}"
echo -e "${GREEN}     MMseqs2 with Metal GPU Support - Installation Script${NC}"
echo -e "${GREEN}━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━${NC}"
echo ""

# Define paths
SCRIPT_DIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" && pwd )"
MMSEQS_DIR="${SCRIPT_DIR}"
BUILD_DIR="${MMSEQS_DIR}/build"

# Step 1: Check if conda is available
echo -e "${YELLOW}Step 1: Checking conda installation...${NC}"
if ! command -v conda &> /dev/null; then
    echo -e "${RED}Error: conda not found. Please install conda first.${NC}"
    exit 1
fi
echo -e "${GREEN}✓ Conda found${NC}"
echo ""

# Step 2: Create or update conda environment
echo -e "${YELLOW}Step 2: Creating/updating conda environment 'forgeab'...${NC}"
if conda env list | grep -q "^forgeab "; then
    echo "Environment 'forgeab' already exists. Updating..."
else
    echo "Creating new environment 'forgeab' with Python 3.12.5..."
    conda create -n forgeab pip python=3.12.5 -y
fi
echo -e "${GREEN}✓ Conda environment ready${NC}"
echo ""

# Step 3: Build MMseqs2 with Metal support
echo -e "${YELLOW}Step 3: Building MMseqs2 with Metal support...${NC}"

# Check if build directory exists
if [ ! -d "${BUILD_DIR}" ]; then
    echo "Creating build directory..."
    mkdir -p "${BUILD_DIR}"
    cd "${BUILD_DIR}"
    cmake .. -DCMAKE_BUILD_TYPE=Release -DENABLE_METAL=1
else
    cd "${BUILD_DIR}"
    # Check if Metal is enabled in existing build
    if ! grep -q "ENABLE_METAL:BOOL=1" CMakeCache.txt 2>/dev/null; then
        echo "Reconfiguring with Metal support..."
        cmake .. -DCMAKE_BUILD_TYPE=Release -DENABLE_METAL=1
    fi
fi

echo "Compiling MMseqs2 (this may take a few minutes)..."
make -j $(sysctl -n hw.ncpu) 2>&1 | tail -20

echo -e "${GREEN}✓ Build complete${NC}"
echo ""

# Step 4: Verify build
echo -e "${YELLOW}Step 4: Verifying build...${NC}"
if [ ! -f "${BUILD_DIR}/src/mmseqs" ]; then
    echo -e "${RED}Error: MMseqs2 binary not found after build${NC}"
    echo "Build output files:"
    ls -la "${BUILD_DIR}/src/" | head -20
    exit 1
fi

# Check file size (should be > 1MB)
FILE_SIZE=$(stat -f%z "${BUILD_DIR}/src/mmseqs")
if [ $FILE_SIZE -lt 1000000 ]; then
    echo -e "${RED}Warning: MMseqs2 binary seems too small (${FILE_SIZE} bytes)${NC}"
fi

echo -e "${GREEN}✓ MMseqs2 binary found ($(echo "scale=2; $FILE_SIZE/1048576" | bc) MB)${NC}"
echo ""

# Step 5: Install in forgeab environment
echo -e "${YELLOW}Step 5: Installing MMseqs2 in forgeab environment...${NC}"

# Get conda environment path
CONDA_PREFIX_FORGEAB=$(conda info --envs | grep "^forgeab " | awk '{print $2}')
if [ -z "$CONDA_PREFIX_FORGEAB" ]; then
    echo -e "${RED}Error: Could not find forgeab environment path${NC}"
    exit 1
fi

# Create bin directory if it doesn't exist
mkdir -p "${CONDA_PREFIX_FORGEAB}/bin"

# Copy binary
echo "Installing to: ${CONDA_PREFIX_FORGEAB}/bin/mmseqs"
cp "${BUILD_DIR}/src/mmseqs" "${CONDA_PREFIX_FORGEAB}/bin/"
chmod +x "${CONDA_PREFIX_FORGEAB}/bin/mmseqs"

echo -e "${GREEN}✓ Installation complete${NC}"
echo ""

# Step 6: Verify installation
echo -e "${YELLOW}Step 6: Verifying installation...${NC}"

# Get version
VERSION=$(conda run -n forgeab mmseqs version 2>&1 || echo "Error getting version")
echo "MMseqs2 version: ${VERSION}"

# Check Metal library
if [ -f "${BUILD_DIR}/lib/libmetal/default.metallib" ]; then
    echo -e "${GREEN}✓ Metal GPU acceleration library found${NC}"
    
    # Copy Metal library to a location where mmseqs can find it
    METAL_LIB_DIR="${CONDA_PREFIX_FORGEAB}/lib/mmseqs"
    mkdir -p "${METAL_LIB_DIR}"
    cp "${BUILD_DIR}/lib/libmetal/default.metallib" "${METAL_LIB_DIR}/"
    echo "  Metal library installed to: ${METAL_LIB_DIR}/default.metallib"
else
    echo -e "${YELLOW}⚠ Metal library not found - GPU acceleration may not be available${NC}"
fi

echo ""
echo -e "${GREEN}━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━${NC}"
echo -e "${GREEN}Installation complete!${NC}"
echo ""
echo "To use MMseqs2 with Metal GPU support:"
echo -e "  ${YELLOW}conda activate forgeab${NC}"
echo -e "  ${YELLOW}mmseqs --help${NC}"
echo ""
echo "To test Metal GPU acceleration:"
echo -e "  ${YELLOW}${MMSEQS_DIR}/test_cpu_vs_metal${NC}"
echo ""
echo -e "${GREEN}━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━${NC}"