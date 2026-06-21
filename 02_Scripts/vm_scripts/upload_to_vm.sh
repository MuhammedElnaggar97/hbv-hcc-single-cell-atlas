#!/usr/bin/env bash
# ─────────────────────────────────────────────────────────────────────────────
# upload_to_vm.sh  —  Resumable upload of mega_project_upload.tar.gz to GCP VM
#
# Strategy: split archive into 500 MB chunks → upload each with retry → reassemble
# A dropped connection only loses the current chunk, not the whole 15 GB.
#
# Usage:
#   bash 02_Scripts/upload_to_vm.sh
# ─────────────────────────────────────────────────────────────────────────────

set -euo pipefail

VM="liver-atlas-vm"
ZONE="europe-west1-b"
PROJECT="master-thesis97"
ARCHIVE="mega_project_upload.tar.gz"
CHUNK_DIR="/tmp/mega_chunks"
CHUNK_PREFIX="mega_chunk_"
CHUNK_SIZE="500m"          # 500 MB per chunk — small enough to survive a drop
MAX_RETRIES=10
RETRY_WAIT=30              # seconds between retries

RED='\033[0;31m'; GREEN='\033[0;32m'; YELLOW='\033[1;33m'; BLUE='\033[0;34m'; NC='\033[0m'
log()  { echo -e "${BLUE}[$(date +%H:%M:%S)]${NC} $*"; }
ok()   { echo -e "${GREEN}[$(date +%H:%M:%S)] ✓${NC} $*"; }
warn() { echo -e "${YELLOW}[$(date +%H:%M:%S)] ⚠${NC} $*"; }
err()  { echo -e "${RED}[$(date +%H:%M:%S)] ✗${NC} $*"; }

# ── 0. Pre-flight ─────────────────────────────────────────────────────────────
if [ ! -f "$ARCHIVE" ]; then
    err "Archive not found: $ARCHIVE"
    err "Run from The Mega Project root directory."
    exit 1
fi

ARCHIVE_SIZE=$(du -sh "$ARCHIVE" | cut -f1)
log "Archive: $ARCHIVE ($ARCHIVE_SIZE)"

# ── 1. Start VM ───────────────────────────────────────────────────────────────
log "Starting VM $VM ..."
gcloud compute instances start "$VM" --zone="$ZONE" --project="$PROJECT" --quiet 2>/dev/null || true

log "Waiting for SSH to become available..."
for i in $(seq 1 30); do
    if gcloud compute ssh "$VM" --zone="$ZONE" --project="$PROJECT" \
        --command="echo ok" --quiet 2>/dev/null; then
        ok "SSH ready."
        break
    fi
    sleep 5
done

# ── 2. Split archive into chunks ──────────────────────────────────────────────
mkdir -p "$CHUNK_DIR"
EXISTING_CHUNKS=$(ls "$CHUNK_DIR"/${CHUNK_PREFIX}* 2>/dev/null | wc -l | tr -d ' ')

if [ "$EXISTING_CHUNKS" -gt 0 ]; then
    warn "$EXISTING_CHUNKS chunk(s) already exist in $CHUNK_DIR — reusing them."
    warn "Delete $CHUNK_DIR to force re-split."
else
    log "Splitting archive into $CHUNK_SIZE chunks..."
    split -b "$CHUNK_SIZE" -d "$ARCHIVE" "$CHUNK_DIR/$CHUNK_PREFIX"
    ok "Split complete."
fi

CHUNKS=($(ls "$CHUNK_DIR"/${CHUNK_PREFIX}* | sort))
TOTAL=${#CHUNKS[@]}
log "Total chunks: $TOTAL"

# ── 3. Prepare remote directory ───────────────────────────────────────────────
log "Creating remote chunk directory..."
gcloud compute ssh "$VM" --zone="$ZONE" --project="$PROJECT" \
    --command="mkdir -p ~/upload_chunks" --quiet

# ── 4. Upload each chunk with retry ───────────────────────────────────────────
UPLOADED=0
SKIPPED=0

for CHUNK in "${CHUNKS[@]}"; do
    CHUNK_NAME=$(basename "$CHUNK")
    CHUNK_NUM=$((UPLOADED + SKIPPED + 1))

    # Check if this chunk already exists and has the right size on the VM
    LOCAL_SIZE=$(wc -c < "$CHUNK")
    REMOTE_SIZE=$(gcloud compute ssh "$VM" --zone="$ZONE" --project="$PROJECT" \
        --command="stat -c%s ~/upload_chunks/$CHUNK_NAME 2>/dev/null || echo 0" \
        --quiet 2>/dev/null || echo 0)

    if [ "$REMOTE_SIZE" = "$LOCAL_SIZE" ]; then
        ok "[$CHUNK_NUM/$TOTAL] $CHUNK_NAME already uploaded ($LOCAL_SIZE bytes) — skipping"
        SKIPPED=$((SKIPPED + 1))
        continue
    fi

    # Upload with retry
    SUCCESS=false
    for ATTEMPT in $(seq 1 $MAX_RETRIES); do
        log "[$CHUNK_NUM/$TOTAL] Uploading $CHUNK_NAME (attempt $ATTEMPT/$MAX_RETRIES)..."
        if gcloud compute scp "$CHUNK" \
            "$VM:~/upload_chunks/$CHUNK_NAME" \
            --zone="$ZONE" --project="$PROJECT" \
            --compress --quiet 2>/dev/null; then
            ok "[$CHUNK_NUM/$TOTAL] $CHUNK_NAME uploaded."
            SUCCESS=true
            break
        else
            warn "Upload failed. Waiting ${RETRY_WAIT}s before retry..."
            sleep $RETRY_WAIT
        fi
    done

    if [ "$SUCCESS" = false ]; then
        err "Failed to upload $CHUNK_NAME after $MAX_RETRIES attempts. Exiting."
        exit 1
    fi

    UPLOADED=$((UPLOADED + 1))
done

ok "All $TOTAL chunks on VM ($UPLOADED uploaded, $SKIPPED skipped)."

# ── 5. Reassemble and extract on VM ───────────────────────────────────────────
log "Reassembling archive on VM and extracting..."
gcloud compute ssh "$VM" --zone="$ZONE" --project="$PROJECT" --quiet << 'ENDSSH'
set -e
cd ~
echo "[VM] Reassembling chunks..."
cat ~/upload_chunks/mega_chunk_* > ~/mega_project_upload.tar.gz
echo "[VM] Archive size: $(du -sh ~/mega_project_upload.tar.gz | cut -f1)"

echo "[VM] Extracting..."
mkdir -p ~/mega_project
tar -xzf ~/mega_project_upload.tar.gz -C ~/mega_project --strip-components=1

echo "[VM] Cleaning up chunks..."
rm -rf ~/upload_chunks ~/mega_project_upload.tar.gz

echo "[VM] Directory layout:"
ls -lh ~/mega_project/

echo "[VM] Disk usage:"
df -h / | tail -1
ENDSSH

ok "Extraction complete."

# ── 6. Clean up local chunks ──────────────────────────────────────────────────
log "Cleaning up local chunk files..."
rm -rf "$CHUNK_DIR"
ok "Done. Local chunks removed."

echo ""
echo -e "${GREEN}══════════════════════════════════════════════════════${NC}"
echo -e "${GREEN}  Upload complete. Next steps on the VM:${NC}"
echo -e "${GREEN}══════════════════════════════════════════════════════${NC}"
echo ""
echo "  1. SSH in:"
echo "     gcloud compute ssh $VM --zone=$ZONE --project=$PROJECT"
echo ""
echo "  2. Start tmux session:"
echo "     tmux new -s qc_run"
echo ""
echo "  3. Activate environment and run QC:"
echo "     cd ~/mega_project"
echo "     source venv_cpu/bin/activate   # or venv_gpu if GPU VM"
echo "     python 02_Scripts/original_scripts/rerun_qc_per_dataset.py"
echo ""
echo "  4. Detach safely: Ctrl+B then D"
echo ""
