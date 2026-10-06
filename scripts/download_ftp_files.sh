#!/bin/bash

###############################################################################
# Download a list of FTP or HTTP files, with retries and MD5 verification.
#
# Usage:
#   ./download_ftp_files.sh <list file> <download directory>
#
# List file format, one file per line:
#   URL [TAB] MD5_CHECKSUM
#   ftp://example.com/file1.tar.gz	d41d8cd98f00b204e9800998ecf8427e
#
# A line may hold the URL alone when there is no MD5. Blank lines and lines
# starting with # are skipped.
#
# A file already in the download directory whose MD5 matches the listed one is
# not downloaded again. Without an MD5 nothing says an existing file is
# complete, so it is downloaded again and replaced.
#
# Environment (optional):
#   DOWNLOAD_MAX_RETRIES  attempts per file (default 3)
#   DOWNLOAD_TIMEOUT      wget's --timeout, in seconds (default 300)
#   DOWNLOAD_RETRY_DELAY  seconds between attempts (default 5)
###############################################################################

set -o pipefail

# Colours for the console.
RED='\033[0;31m'
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
NC='\033[0m' # No colour

# Settings.
MAX_RETRIES="${DOWNLOAD_MAX_RETRIES:-3}"
TIMEOUT="${DOWNLOAD_TIMEOUT:-300}"
RETRY_DELAY="${DOWNLOAD_RETRY_DELAY:-5}"

# Bookkeeping.
declare -a FAILED_FILES=()
declare -a FAILED_URLS=()
declare -a FAILED_ERRORS=()
# URLs whose file failed to download: the final check does not count them again.
declare -A FAILED_DOWNLOADS=()
# Files whose MD5 was verified during this run: the final check does not hash
# them twice.
declare -A VERIFIED_FILES=()
TOTAL_FILES=0
DOWNLOADED_FILES=0
SKIPPED_FILES=0
FAILED_COUNT=0

###############################################################################
# Functions
###############################################################################

print_usage() {
    echo "Usage: $0 <list file> <download directory>"
    echo ""
    echo "Arguments:"
    echo "  list file             File of URLs, each optionally followed by a TAB and its MD5"
    echo "  download directory    Directory the files are saved to (created if absent)"
    echo ""
    echo "List file format:"
    echo "  URL [TAB] MD5"
    echo "  e.g. ftp://example.com/file.tar.gz	d41d8cd98f00b204e9800998ecf8427e"
    echo ""
    echo "A file already present with the listed MD5 is not downloaded again."
    echo "DOWNLOAD_MAX_RETRIES (3), DOWNLOAD_TIMEOUT (300 s) and DOWNLOAD_RETRY_DELAY (5 s)"
    echo "override the defaults."
    exit 1
}

log_info() {
    echo -e "${GREEN}[INFO]${NC} $1"
}

log_warn() {
    echo -e "${YELLOW}[WARN]${NC} $1"
}

log_error() {
    echo -e "${RED}[ERROR]${NC} $1"
}

# The file name a URL is saved under: its last component, without a query string.
get_filename_from_url() {
    local url="$1"
    basename "$url" | cut -d'?' -f1
}

md5_of() {
    md5sum "$1" | awk '{print $1}'
}

record_failure() {
    FAILED_FILES+=("$1")
    FAILED_URLS+=("$2")
    FAILED_ERRORS+=("$3")
    FAILED_COUNT=$((FAILED_COUNT + 1))
}

# Download one file, with retries: download_file <url> <directory> <md5 or empty>.
download_file() {
    local url="$1"
    local output_dir="$2"
    local expected_md5="$3"
    local filename
    filename=$(get_filename_from_url "$url")
    local output_path="$output_dir/$filename"
    local attempt=1
    local temp_file calculated_md5 exit_code

    while [ "$attempt" -le "$MAX_RETRIES" ]; do
        log_info "Downloading: $filename (attempt $attempt/$MAX_RETRIES)"
        # A temporary file with a unique name, beside the destination.
        temp_file="${output_path}.tmp.${RANDOM}"

        if wget -q --timeout="$TIMEOUT" -O "$temp_file" "$url" 2>/dev/null; then
            if [ -s "$temp_file" ]; then
                if [ -n "$expected_md5" ]; then
                    calculated_md5=$(md5_of "$temp_file")
                    if [ "$calculated_md5" = "$expected_md5" ]; then
                        mv "$temp_file" "$output_path"
                        VERIFIED_FILES["$filename"]=1
                        log_info "✓ Downloaded: $filename (MD5 valid)"
                        return 0
                    fi
                    log_warn "Invalid MD5 on attempt $attempt: $filename"
                    log_warn "  Expected: $expected_md5"
                    log_warn "  Got:      $calculated_md5"
                    rm -f "$temp_file"
                else
                    # No checksum: accept the download.
                    mv "$temp_file" "$output_path"
                    log_info "✓ Downloaded: $filename"
                    return 0
                fi
            else
                log_warn "The download is empty (attempt $attempt): $filename"
                rm -f "$temp_file"
            fi
        else
            exit_code=$?
            log_warn "Download failed (attempt $attempt): $filename (wget exit status: $exit_code)"
            rm -f "$temp_file"
        fi

        attempt=$((attempt + 1))
        if [ "$attempt" -le "$MAX_RETRIES" ]; then
            log_warn "Retrying in ${RETRY_DELAY} seconds..."
            sleep "$RETRY_DELAY"
        fi
    done

    log_error "✗ Download failed after $MAX_RETRIES attempts: $filename"
    return 1
}

# Check every listed file once more: present, and matching its MD5 when one is
# given. A file whose download already failed was counted then, not again.
verify_downloads() {
    local output_dir="$1"
    local list_file="$2"
    local url md5 filename filepath calculated_md5

    log_info "Verifying the downloaded files..."

    while IFS=$'\t' read -r url md5 <&3; do
        # Skip blank lines and comments.
        [[ -z "$url" || "$url" == \#* ]] && continue

        # Strip surrounding whitespace.
        url=$(echo "$url" | xargs)
        md5=$(echo "$md5" | xargs)

        [[ -n "${FAILED_DOWNLOADS[$url]:-}" ]] && continue

        filename=$(get_filename_from_url "$url")
        filepath="$output_dir/$filename"

        if [ ! -f "$filepath" ]; then
            log_error "File not found: $filename"
            record_failure "$filename" "$url" "File not found after download"
        elif [ -n "$md5" ] && [ -z "${VERIFIED_FILES[$filename]:-}" ]; then
            calculated_md5=$(md5_of "$filepath")
            if [ "$calculated_md5" = "$md5" ]; then
                log_info "✓ Verified: $filename"
            else
                log_error "Invalid MD5: $filename"
                log_error "  Expected: $md5"
                log_error "  Got:      $calculated_md5"
                record_failure "$filename" "$url" "MD5 checksum mismatch"
            fi
        elif [ -n "$md5" ]; then
            log_info "✓ Verified: $filename (MD5 checked when it was downloaded or found)"
        else
            log_info "✓ Present: $filename (no MD5 to verify)"
        fi
    done 3< "$list_file"
}

print_summary() {
    local i
    echo ""
    echo "=========================================="
    echo "DOWNLOAD SUMMARY"
    echo "=========================================="
    echo "Total files: $TOTAL_FILES"
    echo -e "Downloaded: ${GREEN}$DOWNLOADED_FILES${NC}"
    echo -e "Already present with a valid MD5: ${GREEN}$SKIPPED_FILES${NC}"
    echo -e "Errors: ${RED}$FAILED_COUNT${NC}"
    echo ""

    if [ "$FAILED_COUNT" -gt 0 ]; then
        echo -e "${RED}FILES NOT DOWNLOADED OR INVALID:${NC}"
        for i in "${!FAILED_FILES[@]}"; do
            echo "  - ${FAILED_FILES[$i]}"
            echo "    URL: ${FAILED_URLS[$i]}"
            echo "    Error: ${FAILED_ERRORS[$i]}"
        done
        echo ""
        return 1
    fi
    echo -e "${GREEN}✓ Every file downloaded and verified${NC}"
    return 0
}

###############################################################################
# Main
###############################################################################

if [ $# -ne 2 ]; then
    print_usage
fi

LIST_FILE="$1"
DOWNLOAD_DIR="$2"

if [ ! -f "$LIST_FILE" ]; then
    log_error "List file not found: $LIST_FILE"
    exit 1
fi

if [ ! -d "$DOWNLOAD_DIR" ]; then
    log_info "Creating directory: $DOWNLOAD_DIR"
    if ! mkdir -p "$DOWNLOAD_DIR"; then
        log_error "Cannot create directory: $DOWNLOAD_DIR"
        exit 1
    fi
fi

log_info "Starting downloads..."
log_info "List file: $LIST_FILE"
log_info "Destination: $DOWNLOAD_DIR"
log_info "Attempts per file: $MAX_RETRIES"
echo ""

# Count the files listed.
while IFS=$'\t' read -r url md5; do
    [[ -z "$url" || "$url" == \#* ]] && continue
    TOTAL_FILES=$((TOTAL_FILES + 1))
done < "$LIST_FILE"

log_info "Files listed: $TOTAL_FILES"
echo ""

# Read the list on its own descriptor, so nothing a download runs can consume it.
while IFS=$'\t' read -r url md5 <&3; do
    # Skip blank lines and comments.
    [[ -z "$url" || "$url" == \#* ]] && continue

    # Strip surrounding whitespace.
    url=$(echo "$url" | xargs)
    md5=$(echo "$md5" | xargs)
    filename=$(get_filename_from_url "$url")

    # Already here and matching its MD5: nothing to download. Without an MD5,
    # nothing says the file is complete, so it is downloaded again.
    if [ -n "$md5" ] && [ -s "$DOWNLOAD_DIR/$filename" ] \
        && [ "$(md5_of "$DOWNLOAD_DIR/$filename")" = "$md5" ]; then
        VERIFIED_FILES["$filename"]=1
        SKIPPED_FILES=$((SKIPPED_FILES + 1))
        log_info "✓ Already present with a valid MD5: $filename"
        echo ""
        continue
    fi

    if download_file "$url" "$DOWNLOAD_DIR" "$md5"; then
        DOWNLOADED_FILES=$((DOWNLOADED_FILES + 1))
    else
        FAILED_DOWNLOADS["$url"]=1
        record_failure "$filename" "$url" "Not downloaded after $MAX_RETRIES attempts"
    fi

    echo ""
done 3< "$LIST_FILE"

verify_downloads "$DOWNLOAD_DIR" "$LIST_FILE"

print_summary
exit $?
