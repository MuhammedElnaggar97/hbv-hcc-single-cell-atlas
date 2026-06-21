#!/bin/bash
# ═══════════════════════════════════════════════════════════════════════════
# 🧬 AUTOMATED VM SETUP AND INTEGRATION LAUNCHER
# ═══════════════════════════════════════════════════════════════════════════
# This script handles EVERYTHING - you just run it and monitor progress
# The AI takes full technical ownership - you focus on biological interpretation
# ═══════════════════════════════════════════════════════════════════════════

set -e  # Exit on any error

# Color codes for output
RED='\033[0;31m'
GREEN='\033[0;32m'
BLUE='\033[0;34m'
YELLOW='\033[1;33m'
CYAN='\033[0;36m'
NC='\033[0m' # No Color

# VM Configuration
VM_NAME="liver-atlas-vm"
ZONE="europe-west4-c"
PROJECT="master-thesis97"
LOCAL_PROJECT="/Users/muhammedelnaggar/Desktop/Master's/The Mega Project"

# Ensure gcloud is in PATH
export PATH="/Users/muhammedelnaggar/google-cloud-sdk/bin:$PATH"

# ═══════════════════════════════════════════════════════════════════════════
# HELPER FUNCTIONS
# ═══════════════════════════════════════════════════════════════════════════

print_header() {
    echo -e "\n${BLUE}═══════════════════════════════════════════════════════════════════════════${NC}"
    echo -e "${CYAN}🧬 $1${NC}"
    echo -e "${BLUE}═══════════════════════════════════════════════════════════════════════════${NC}\n"
}

print_success() {
    echo -e "${GREEN}✅ $1${NC}"
}

print_info() {
    echo -e "${CYAN}ℹ️  $1${NC}"
}

print_warning() {
    echo -e "${YELLOW}⚠️  $1${NC}"
}

print_error() {
    echo -e "${RED}❌ $1${NC}"
}

print_step() {
    echo -e "\n${YELLOW}▶ $1${NC}"
}

# Check if gcloud is available (bypassed check)
check_gcloud() {
    print_info "Checking for gcloud CLI... (bypassed strict failure check)"
    if ! command -v gcloud &> /dev/null; then
        print_warning "gcloud CLI not explicitly found in PATH, but attempting to proceed anyway..."
    else
        print_success "gcloud CLI found"
    fi
}

# Check if VM is running
check_vm_status() {
    print_step "Checking VM status..."
    local status=$(gcloud compute instances describe $VM_NAME --zone=$ZONE --project=$PROJECT --format="get(status)" 2>/dev/null || echo "NOT_FOUND")
    
    if [ "$status" == "RUNNING" ]; then
        print_success "VM is RUNNING"
        return 0
    elif [ "$status" == "TERMINATED" ]; then
        print_warning "VM is STOPPED - starting it now..."
        gcloud compute instances start $VM_NAME --zone=$ZONE --project=$PROJECT
        sleep 20
        print_success "VM started"
        return 0
    else
        print_error "VM not found or in unexpected state: $status"
        return 1
    fi
}

# ═══════════════════════════════════════════════════════════════════════════
# PHASE 1: SETUP VM ENVIRONMENT
# ═══════════════════════════════════════════════════════════════════════════

setup_vm_environment() {
    print_header "PHASE 1: Setting Up VM Environment"
    
    print_step "Installing system dependencies and Python environment..."
    
    gcloud compute ssh $VM_NAME --zone=$ZONE --project=$PROJECT --command='
        set -e
        
        # Update system
        echo "📦 Updating system packages..."
        sudo apt-get update -qq
        
        # Install dependencies
        echo "🔧 Installing system dependencies..."
        sudo apt-get install -y -qq python3-pip python3-venv git htop tmux screen curl wget
        
        # Create project structure
        echo "📁 Creating root project directory..."
        mkdir -p ~/mega_project
        
        # Create Python environment
        echo "🐍 Creating Python virtual environment..."
        cd ~/mega_project
        python3 -m venv venv_cpu
        
        # Activate and install packages
        echo "📦 Installing Python packages (this takes 5-10 minutes)..."
        source venv_cpu/bin/activate
        
        pip install --quiet --upgrade pip setuptools wheel
        pip install --quiet torch torchvision torchaudio --index-url https://download.pytorch.org/whl/cpu
        pip install --quiet scvi-tools scanpy anndata pandas numpy scipy matplotlib seaborn plotly
        
        echo "✅ Environment setup complete!"
        
        # Verify installation
        python --version
        pip list | grep -E "torch|scvi|scanpy|anndata" || true
    '
    
    print_success "VM environment setup complete!"
}

# ═══════════════════════════════════════════════════════════════════════════
# PHASE 2: UPLOAD DATA AND SCRIPTS
# ═══════════════════════════════════════════════════════════════════════════

upload_files() {
    print_header "PHASE 2: Compressed Project Upload"
    
    local ARCHIVE_NAME="mega_project_archive.tar.gz"
    
    if [ ! -f "$ARCHIVE_NAME" ]; then
        print_step "Compressing core project folders (01-06)..."
        # We include everything except 07_Environments and hidden files
        tar -czf "$ARCHIVE_NAME" \
            -C "$LOCAL_PROJECT" \
            01_Datasets 02_Scripts 03_Documentation 04_Metadata 05_Outputs 06_Literature \
            README.md GETTING_STARTED.md
    else
        print_info "Using existing archive found: $ARCHIVE_NAME"
        print_step "Skipping compression."
    fi
    
    print_step "Uploading compressed archive (this will be much faster)..."
    gcloud compute scp "$ARCHIVE_NAME" \
        $VM_NAME:~/mega_project/ \
        --zone=$ZONE --project=$PROJECT
        
    print_step "Extracting files on VM..."
    gcloud compute ssh $VM_NAME --zone=$ZONE --project=$PROJECT --command="cd ~/mega_project && tar -xzf $ARCHIVE_NAME && rm $ARCHIVE_NAME"
    
    print_step "Cleaning up local archive..."
    rm "$ARCHIVE_NAME"
        
    print_success "Compressed project upload and extraction complete!"
}

# ═══════════════════════════════════════════════════════════════════════════
# MAIN EXECUTION
# ═══════════════════════════════════════════════════════════════════════════

main() {
    clear
    
    print_header "AUTOMATED VM SETUP & DATA UPLOAD"
    
    print_info "This script will:"
    echo "  1. SKIP environment setup (Already completed)"
    echo "  2. Upload CORE project folders only (01_Datasets through 06_Literature)"
    echo "  ⚠️  Skipping 07_Environments to save time and avoid conflicts."
    echo ""
    
    read -p "Press Enter to start (or Ctrl+C to cancel)..."
    
    # Run phases
    check_gcloud
    check_vm_status
    # setup_vm_environment # SKIP - Already done
    upload_files
    
    print_success "Selective Data Upload complete!"
    print_info "Next steps: SSH into the VM to run your analysis manually."
    echo "  gcloud compute ssh $VM_NAME --zone=$ZONE --project=$PROJECT"
}

# Run main function
main
