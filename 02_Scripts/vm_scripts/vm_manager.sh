#!/bin/bash
# ☁️ Quick Connect & Transfer Script for liver-atlas-vm
# Created: March 2026
# VM: liver-atlas-vm (e2-highmem-8, 64 GB RAM, CPU-only)

# ============================================================================
# VM INFORMATION
# ============================================================================
VM_NAME="liver-atlas-vm"
ZONE="europe-west4-c"
PROJECT="master-thesis97"
EXTERNAL_IP="34.6.20.221"

# ============================================================================
# CONFIGURATION
# ============================================================================
LOCAL_PROJECT_PATH="/Users/muhammedelnaggar/Desktop/Master's/The Mega Project"
REMOTE_PROJECT_PATH="~/mega_project"

# ============================================================================
# FUNCTIONS
# ============================================================================

# Color codes
GREEN='\033[0;32m'
BLUE='\033[0;34m'
YELLOW='\033[1;33m'
RED='\033[0;31m'
NC='\033[0m' # No Color

function print_header() {
    echo -e "${BLUE}╔════════════════════════════════════════════════════════════════╗${NC}"
    echo -e "${BLUE}║${NC}  $1"
    echo -e "${BLUE}╚════════════════════════════════════════════════════════════════╝${NC}"
}

function print_success() {
    echo -e "${GREEN}✅ $1${NC}"
}

function print_info() {
    echo -e "${BLUE}ℹ️  $1${NC}"
}

function print_warning() {
    echo -e "${YELLOW}⚠️  $1${NC}"
}

function print_error() {
    echo -e "${RED}❌ $1${NC}"
}

# ============================================================================
# COMMAND MENU
# ============================================================================

function show_menu() {
    clear
    print_header "🧬 Liver Atlas VM Manager - liver-atlas-vm"
    echo ""
    echo "  1) 🔌 Connect to VM (SSH)"
    echo "  2) 📤 Upload files to VM"
    echo "  3) 📥 Download results from VM"
    echo "  4) 🚀 Setup VM environment (first time)"
    echo "  5) ▶️  Run Phase 2 integration"
    echo "  6) 📊 Check VM status"
    echo "  7) 🛑 Stop VM (save costs)"
    echo "  8) ▶️  Start VM"
    echo "  9) 💰 Check estimated costs"
    echo "  10) 🔍 Monitor running processes"
    echo "  11) 📋 Show all commands (manual mode)"
    echo "  0) ❌ Exit"
    echo ""
    echo -n "Select option: "
}

# ============================================================================
# OPTION IMPLEMENTATIONS
# ============================================================================

function connect_vm() {
    print_header "Connecting to liver-atlas-vm"
    gcloud compute ssh $VM_NAME --zone=$ZONE --project=$PROJECT
}

function upload_files() {
    print_header "Uploading files to VM"
    
    echo "What would you like to upload?"
    echo "  1) Main data file only (Mega_Atlas_Raw.h5ad - 72 MB)"
    echo "  2) Scripts only"
    echo "  3) Everything (data + scripts + metadata)"
    echo "  4) Custom file/directory"
    echo -n "Select: "
    read upload_choice
    
    case $upload_choice in
        1)
            print_info "Uploading Mega_Atlas_Raw.h5ad..."
            gcloud compute scp "$LOCAL_PROJECT_PATH/05_Outputs/Mega_Atlas_Raw.h5ad" \
                $VM_NAME:$REMOTE_PROJECT_PATH/ --zone=$ZONE --project=$PROJECT
            print_success "Upload complete!"
            ;;
        2)
            print_info "Uploading scripts..."
            gcloud compute ssh $VM_NAME --zone=$ZONE --project=$PROJECT -- "mkdir -p $REMOTE_PROJECT_PATH/scripts"
            gcloud compute scp --recurse "$LOCAL_PROJECT_PATH/02_Scripts/original_scripts/"* \
                $VM_NAME:$REMOTE_PROJECT_PATH/scripts/ --zone=$ZONE --project=$PROJECT
            print_success "Scripts uploaded!"
            ;;
        3)
            print_info "Uploading everything (this may take a while)..."
            
            # Create remote directories
            gcloud compute ssh $VM_NAME --zone=$ZONE --project=$PROJECT -- \
                "mkdir -p $REMOTE_PROJECT_PATH/{data,scripts,metadata}"
            
            # Upload data
            print_info "Uploading data file..."
            gcloud compute scp "$LOCAL_PROJECT_PATH/05_Outputs/Mega_Atlas_Raw.h5ad" \
                $VM_NAME:$REMOTE_PROJECT_PATH/data/ --zone=$ZONE --project=$PROJECT
            
            # Upload scripts
            print_info "Uploading scripts..."
            gcloud compute scp --recurse "$LOCAL_PROJECT_PATH/02_Scripts/original_scripts/"* \
                $VM_NAME:$REMOTE_PROJECT_PATH/scripts/ --zone=$ZONE --project=$PROJECT
            
            # Upload metadata
            print_info "Uploading metadata..."
            gcloud compute scp --recurse "$LOCAL_PROJECT_PATH/04_Metadata/"* \
                $VM_NAME:$REMOTE_PROJECT_PATH/metadata/ --zone=$ZONE --project=$PROJECT
            
            print_success "All files uploaded!"
            ;;
        4)
            echo -n "Enter local file/directory path: "
            read local_path
            echo -n "Enter remote destination (relative to ~): "
            read remote_path
            gcloud compute scp --recurse "$local_path" \
                $VM_NAME:~/$remote_path --zone=$ZONE --project=$PROJECT
            print_success "Upload complete!"
            ;;
    esac
}

function download_results() {
    print_header "Downloading results from VM"
    
    # Create local output directory with timestamp
    timestamp=$(date +%Y%m%d_%H%M%S)
    local_output="$LOCAL_PROJECT_PATH/05_Outputs/vm_results_$timestamp"
    mkdir -p "$local_output"
    
    print_info "Downloading to: $local_output"
    
    # Download all .h5ad files from VM
    gcloud compute ssh $VM_NAME --zone=$ZONE --project=$PROJECT -- \
        "find $REMOTE_PROJECT_PATH -name '*.h5ad' -type f" | while read remote_file; do
        print_info "Downloading $(basename $remote_file)..."
        gcloud compute scp $VM_NAME:$remote_file "$local_output/" --zone=$ZONE --project=$PROJECT
    done
    
    # Download any plots/figures
    gcloud compute ssh $VM_NAME --zone=$ZONE --project=$PROJECT -- \
        "find $REMOTE_PROJECT_PATH -name '*.png' -o -name '*.pdf' 2>/dev/null" | while read plot_file; do
        print_info "Downloading plot: $(basename $plot_file)..."
        gcloud compute scp $VM_NAME:$plot_file "$local_output/" --zone=$ZONE --project=$PROJECT 2>/dev/null
    done
    
    print_success "Results downloaded to: $local_output"
    open "$local_output"
}

function setup_vm() {
    print_header "Setting up VM environment (first-time setup)"
    
    print_warning "NOTE: Your VM is CPU-only (no GPU). scVI will run but may be slower."
    echo "Estimated integration time: 12-24 hours for 554K cells"
    echo ""
    echo -n "Continue with setup? (y/n): "
    read confirm
    
    if [ "$confirm" != "y" ]; then
        return
    fi
    
    print_info "Connecting to VM and running setup..."
    
    gcloud compute ssh $VM_NAME --zone=$ZONE --project=$PROJECT << 'ENDSSH'
        set -e
        
        echo "🔧 Installing system dependencies..."
        sudo apt-get update
        sudo apt-get install -y python3-pip python3-venv git htop tmux screen
        
        echo "📁 Creating project directory..."
        mkdir -p ~/mega_project/{data,scripts,metadata,outputs,logs}
        
        echo "🐍 Creating Python virtual environment..."
        cd ~/mega_project
        python3 -m venv venv_cpu
        source venv_cpu/bin/activate
        
        echo "📦 Installing Python packages..."
        pip install --upgrade pip setuptools wheel
        pip install torch torchvision torchaudio --index-url https://download.pytorch.org/whl/cpu
        pip install scvi-tools scanpy anndata pandas numpy scipy matplotlib seaborn
        
        echo "✅ Setup complete!"
        echo ""
        echo "Environment details:"
        python --version
        pip list | grep -E 'torch|scvi|scanpy'
        
ENDSSH
    
    print_success "VM environment setup complete!"
}

function run_integration() {
    print_header "Running Phase 2 scVI Integration"
    
    print_warning "This will run scVI integration in a tmux session"
    print_info "You can safely disconnect - the process will continue running"
    echo ""
    echo -n "Start integration now? (y/n): "
    read confirm
    
    if [ "$confirm" != "y" ]; then
        return
    fi
    
    print_info "Starting integration in tmux session 'scvi_integration'..."
    
    gcloud compute ssh $VM_NAME --zone=$ZONE --project=$PROJECT << 'ENDSSH'
        cd ~/mega_project
        source venv_cpu/bin/activate
        
        # Create a run script
        cat > run_integration.sh << 'EOF'
#!/bin/bash
cd ~/mega_project
source venv_cpu/bin/activate

# Run with logging
python scripts/phase2_integration.py 2>&1 | tee logs/integration_$(date +%Y%m%d_%H%M%S).log
EOF
        
        chmod +x run_integration.sh
        
        # Start in tmux
        tmux new-session -d -s scvi_integration './run_integration.sh'
        
        echo "✅ Integration started in tmux session 'scvi_integration'"
        echo ""
        echo "To monitor progress:"
        echo "  tmux attach -t scvi_integration"
        echo ""
        echo "To detach from tmux: Ctrl+B, then D"
ENDSSH
    
    print_success "Integration started!"
    print_info "To check progress, use option 10 (Monitor processes)"
}

function check_status() {
    print_header "VM Status Check"
    
    echo "Instance Status:"
    gcloud compute instances describe $VM_NAME --zone=$ZONE --project=$PROJECT \
        --format="table(name,status,machineType,networkInterfaces[0].accessConfigs[0].natIP)"
    
    echo ""
    print_info "Checking disk usage..."
    gcloud compute ssh $VM_NAME --zone=$ZONE --project=$PROJECT -- "df -h | grep -E 'Filesystem|/dev/sda'"
    
    echo ""
    print_info "Checking running processes..."
    gcloud compute ssh $VM_NAME --zone=$ZONE --project=$PROJECT -- \
        "ps aux | grep -E 'python|PID' | grep -v grep"
}

function stop_vm() {
    print_header "Stopping VM"
    
    print_warning "This will stop the VM and reduce costs to storage only"
    echo "You can restart it anytime with option 8"
    echo ""
    echo -n "Stop VM now? (y/n): "
    read confirm
    
    if [ "$confirm" == "y" ]; then
        gcloud compute instances stop $VM_NAME --zone=$ZONE --project=$PROJECT
        print_success "VM stopped"
    fi
}

function start_vm() {
    print_header "Starting VM"
    
    gcloud compute instances start $VM_NAME --zone=$ZONE --project=$PROJECT
    
    print_success "VM started"
    print_info "Waiting for SSH to be ready..."
    sleep 10
    
    # Get new IP (might change after restart)
    NEW_IP=$(gcloud compute instances describe $VM_NAME --zone=$ZONE --project=$PROJECT \
        --format='get(networkInterfaces[0].accessConfigs[0].natIP)')
    print_info "New external IP: $NEW_IP"
}

function check_costs() {
    print_header "Cost Estimation"
    
    echo "VM Configuration:"
    echo "  Machine Type: e2-highmem-8 (8 vCPUs, 64 GB RAM)"
    echo "  Region: europe-west4 (Netherlands)"
    echo "  Disk: ~10 GB SSD"
    echo ""
    echo "💰 Estimated Costs (Standard pricing):"
    echo "  Running: ~\$0.48/hour = ~\$11.52/day"
    echo "  Stopped: ~\$0.02/hour (storage only)"
    echo ""
    echo "📊 For 24-hour integration run: ~\$11.52"
    echo ""
    echo "💡 Cost-saving tips:"
    echo "  • Stop VM when not in use (option 7)"
    echo "  • Use preemptible VMs for 60-80% discount (requires VM recreation)"
    echo "  • Delete VM after downloading results if not needed"
    echo ""
    print_info "Check actual usage: https://console.cloud.google.com/billing"
}

function monitor_processes() {
    print_header "Monitoring VM Processes"
    
    echo "Choose monitoring option:"
    echo "  1) Check if integration is running"
    echo "  2) View tmux session (live output)"
    echo "  3) View integration logs"
    echo "  4) Check system resources (htop)"
    echo -n "Select: "
    read mon_choice
    
    case $mon_choice in
        1)
            print_info "Checking running processes..."
            gcloud compute ssh $VM_NAME --zone=$ZONE --project=$PROJECT -- \
                "ps aux | grep -E 'python.*phase2|tmux' | grep -v grep"
            
            print_info "Tmux sessions:"
            gcloud compute ssh $VM_NAME --zone=$ZONE --project=$PROJECT -- "tmux ls 2>/dev/null || echo 'No tmux sessions'"
            ;;
        2)
            print_info "Attaching to tmux session (Ctrl+B, D to detach)..."
            gcloud compute ssh $VM_NAME --zone=$ZONE --project=$PROJECT -- -t "tmux attach -t scvi_integration"
            ;;
        3)
            print_info "Showing latest integration log..."
            gcloud compute ssh $VM_NAME --zone=$ZONE --project=$PROJECT -- \
                "tail -100 ~/mega_project/logs/integration_*.log 2>/dev/null | tail -50"
            ;;
        4)
            print_info "Opening htop (press Q to quit)..."
            gcloud compute ssh $VM_NAME --zone=$ZONE --project=$PROJECT -- -t "htop"
            ;;
    esac
}

function show_commands() {
    print_header "Manual Commands Reference"
    
    cat << EOF

🔌 SSH Connection:
   gcloud compute ssh $VM_NAME --zone=$ZONE --project=$PROJECT

📤 Upload file:
   gcloud compute scp LOCAL_FILE $VM_NAME:~/REMOTE_PATH --zone=$ZONE

📥 Download file:
   gcloud compute scp $VM_NAME:~/REMOTE_FILE ./LOCAL_PATH --zone=$ZONE

🛑 Stop VM:
   gcloud compute instances stop $VM_NAME --zone=$ZONE --project=$PROJECT

▶️  Start VM:
   gcloud compute instances start $VM_NAME --zone=$ZONE --project=$PROJECT

📊 VM Status:
   gcloud compute instances describe $VM_NAME --zone=$ZONE --project=$PROJECT

🔍 Monitor (on VM):
   tmux attach -t scvi_integration  # Attach to running session
   htop                             # System resources
   tail -f ~/mega_project/logs/integration_*.log  # Live logs

📁 File locations (on VM):
   Data:     ~/mega_project/data/Mega_Atlas_Raw.h5ad
   Scripts:  ~/mega_project/scripts/
   Output:   ~/mega_project/outputs/
   Logs:     ~/mega_project/logs/

EOF
}

# ============================================================================
# MAIN LOOP
# ============================================================================

while true; do
    show_menu
    read choice
    
    case $choice in
        1) connect_vm ;;
        2) upload_files ;;
        3) download_results ;;
        4) setup_vm ;;
        5) run_integration ;;
        6) check_status ;;
        7) stop_vm ;;
        8) start_vm ;;
        9) check_costs ;;
        10) monitor_processes ;;
        11) show_commands; read -p "Press Enter to continue..."; ;;
        0) print_info "Goodbye!"; exit 0 ;;
        *) print_error "Invalid option"; sleep 2 ;;
    esac
    
    echo ""
    read -p "Press Enter to continue..."
done
