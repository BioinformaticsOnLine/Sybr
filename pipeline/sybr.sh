#!/bin/bash
# sybr1.sh — Snakemake runner with spinner, flags, logging, and clean Ctrl+C handling

set -euo pipefail

# Private temp folder for this run. Several runs can share a node (e.g. SLURM
# jobs), so never clean up by wildcard in /tmp.
SYBR_TMP="$(mktemp -d "${TMPDIR:-/tmp}/sybr.XXXXXX")"
export SYBR_TMP

# Kill every descendant of a process, children first.
kill_tree() {
    local child
    for child in $(pgrep -P "$1" 2>/dev/null); do
        kill_tree "$child" "$2"
    done
    kill "-$2" "$1" 2>/dev/null || true
}

#######################################
# Trap for Ctrl+C / termination
#######################################
cleanup() {
    echo >&2
    echo -e "${YELLOW}[INFO] Interrupted. Cleaning up...${NC}" >&2

    # Kill spinner first
    [[ -n "${SPINNER_PID:-}" ]] && kill "$SPINNER_PID" 2>/dev/null || true
    
    # Kill snakemake and all its children
    if [[ -n "${SNAKEMAKE_PID:-}" ]]; then
        # Kill the entire process group
        # Get the process group ID
        PGID=$(ps -o pgid= -p "$SNAKEMAKE_PID" 2>/dev/null | grep -o '[0-9]*' || true)
        
        if [[ -n "$PGID" ]]; then
            # Kill the entire process group (negative PGID kills the whole group)
            kill -TERM -"$PGID" 2>/dev/null || true
            sleep 1
            # Force kill if still running
            kill -KILL -"$PGID" 2>/dev/null || true
        else
            # Fallback: kill the process and its children
            kill -TERM "$SNAKEMAKE_PID" 2>/dev/null || true
            sleep 1
            kill -KILL "$SNAKEMAKE_PID" 2>/dev/null || true
        fi
        
        # Anything of this run still alive (e.g. tools that left the process
        # group). Only our own descendants: other SYBR runs on the same node
        # must not be touched.
        kill_tree "$SNAKEMAKE_PID" KILL
        local child
        for child in $(pgrep -P $$ 2>/dev/null); do
            kill_tree "$child" KILL
        done
    fi

    # Remove temporary files
    rm -rf "$SYBR_TMP" 2>/dev/null || true

    # Restore cursor
    tput cnorm >&2 2>/dev/null || true

    # Exit with interrupt code
    exit 130
}
trap cleanup INT TERM

#######################################
# Cleanup on normal exit
#######################################
normal_exit_cleanup() {
    # Remove temporary files on normal exit
    rm -rf "$SYBR_TMP" 2>/dev/null || true
}
trap normal_exit_cleanup EXIT

#######################################
# Color codes (non-bold)
#######################################
RED='\033[0;31m'
GREEN='\033[0;32m'
YELLOW='\033[0;33m'
BLUE='\033[0;34m'
WHITE='\033[0;37m'
Bright_violet='\033[0;95m'
LIGHT_VIOLET='\033[0;95m'
NC='\033[0m'

#######################################
# Defaults
#######################################
get_cpu_count() {
    if command -v nproc > /dev/null; then
        nproc
    elif command -v sysctl > /dev/null; then
        sysctl -n hw.ncpu
    else
        echo 1
    fi
}

CONFIG_FILE="run_sybr_config.yaml"
PATHS_FILE="pipeline_paths.yaml"
CORES=$(get_cpu_count)
TARGET="all"
LOG_FILE=""
UNLOCK=false
DRY_RUN=false
KEEP_GOING=false
VERBOSE=false
SKIP_VALIDATION=false
AUTO_YES=false
CLEAN=false

# New parameters for synteny assignment
WINDOW_SIZES=""  # Empty string means use defaults
STEP_SIZE=""     # Empty string means use defaults
CUSTOM_RESOLUTIONS=false  # Flag to track if custom resolutions were provided

#######################################
# Logging helpers
#######################################
log_info()    { echo -e "${BLUE}[INFO]${NC} $1"; }
log_success() { echo -e "${GREEN}[SUCCESS]${NC} $1"; }
log_error()   { echo -e "${RED}[ERROR]${NC} $1" >&2; }
log_warning() { echo -e "${YELLOW}[WARNING]${NC} $1"; }

#######################################
# Header / Usage
#######################################
print_header() {
    echo -e "${YELLOW}"
    cat <<'EOF'

┏━┓╻ ╻┏┓ ┏━┓
┗━┓┗┳┛┣┻┓┣┳┛
┗━┛ ╹ ┗━┛╹┗╸
============
EOF
    echo -e "${NC}"
    echo "========================================"
    echo "    Snakemake Pipeline"
    echo "========================================"
}

usage() {
    print_header
    cat <<EOF

Usage: $0 [OPTIONS]

Options:
  -c, --config FILE      Configuration file (default: run_sybr_config.yaml)
  -P, --paths FILE       Static paths file (default: pipeline_paths.yaml)
  -j, --cores N          Number of cores (default: all available)
  -t, --target RULE      Target rule (default: all)
  -l, --log FILE         Log output to file
  -u, --unlock           Unlock working directory
  -n, --dry-run          Dry run (simulate pipeline)
  -k, --keep-going       Keep going on independent job failures
  -v, --verbose          Verbose Snakemake output
  -s, --skip-validation  Skip input correction and validation
  -y, --yes              Apply input corrections without asking (batch jobs)
  -C, --clean            Remove intermediate files after successful completion
  -w, --window-sizes     Comma-separated window sizes in bp (e.g., 100000,300000,500000)
  -p, --step-size        Step size in bp for synteny assignment (default: 30000)
  -h, --help             Show this help

Examples:
  $0 -c config.yaml -j 8                         # Run with default settings
  $0 --window-sizes 200000,400000 --step-size 50000  # Custom window sizes and step size
  $0 --window-sizes 100000                        # Single window size
  $0 --step-size 25000                           # Custom step size with default windows
  $0 --clean                                      # Delete intermediate files after run

Note: Window sizes and step size only affect synteny_assign rules. If not specified,
      defaults are: window sizes = 100000,300000,500000 and step size = 30000.

EOF
    exit 0
}

#######################################
# Argument parsing
#######################################
while [[ $# -gt 0 ]]; do
    case "$1" in
        -c|--config) CONFIG_FILE="$2"; shift 2 ;;
        -P|--paths) PATHS_FILE="$2"; shift 2 ;;
        -j|--cores) CORES="$2"; shift 2 ;;
        -t|--target) TARGET="$2"; shift 2 ;;
        -l|--log) LOG_FILE="$2"; shift 2 ;;
        -u|--unlock) UNLOCK=true; shift ;;
        -n|--dry-run) DRY_RUN=true; shift ;;
        -k|--keep-going) KEEP_GOING=true; shift ;;
        -s|--skip-validation) SKIP_VALIDATION=true; shift ;;
        -y|--yes) AUTO_YES=true; shift ;;
        -C|--clean) CLEAN=true; shift ;;
        -v|--verbose) VERBOSE=true; shift ;;
        -w|--window-sizes) 
            WINDOW_SIZES="$2"
            CUSTOM_RESOLUTIONS=true
            shift 2 
            ;;
        -p|--step-size) 
            STEP_SIZE="$2"
            CUSTOM_RESOLUTIONS=true
            shift 2 
            ;;
        -h|--help) usage ;;
        --) shift; break ;;
        -*) log_error "Invalid argument: $1"; usage ;;
        *) 
            # Capture positional arguments as targets if needed, 
            # though the script seems to prefer -t.
            # For now, just break or handle as error.
            log_error "Unsupported positional argument: $1"; usage
            ;;
    esac
done

#######################################
# Validation
#######################################
[ -f "$CONFIG_FILE" ] || { log_error "Config file not found: $CONFIG_FILE"; exit 1; }
[ -f "$PATHS_FILE"  ] || { log_error "Paths file not found: $PATHS_FILE"; exit 1; }
[[ "$CORES" =~ ^[0-9]+$ && "$CORES" -gt 0 ]] || { log_error "Invalid core count"; exit 1; }

# Validate window sizes if provided
if [ -n "$WINDOW_SIZES" ]; then
    # Remove any whitespace
    WINDOW_SIZES=$(echo "$WINDOW_SIZES" | tr -d '[:space:]')
    
    # Split by comma and validate each is a positive integer
    IFS=',' read -ra WINDOWS <<< "$WINDOW_SIZES"
    for window in "${WINDOWS[@]}"; do
        if ! [[ "$window" =~ ^[0-9]+$ && "$window" -gt 0 ]]; then
            log_error "Invalid window size: $window. Must be a positive integer"
            exit 1
        fi
    done
    
    log_info "Using custom window sizes: $WINDOW_SIZES"
else
    # Use default window sizes
    WINDOW_SIZES="100000,300000,500000"
fi

# Validate step size if provided
if [ -n "$STEP_SIZE" ]; then
    if ! [[ "$STEP_SIZE" =~ ^[0-9]+$ && "$STEP_SIZE" -gt 0 ]]; then
        log_error "Invalid step size: $STEP_SIZE. Must be a positive integer"
        exit 1
    fi
    log_info "Using custom step size: $STEP_SIZE"
else
    # Use default step size
    STEP_SIZE="30000"
    log_info "Using default step size: $STEP_SIZE"
fi

#######################################
# Logging redirection
#######################################
if [ -n "$LOG_FILE" ]; then
    exec > >(tee -a "$LOG_FILE") 2>&1
fi

#######################################
# Get script base directory from config
#######################################
get_script_base() {
    # Merge both config files (paths file first, user config overrides)
    if command -v python3 &> /dev/null; then
        local script_base
        script_base=$(python3 - "$PATHS_FILE" "$CONFIG_FILE" <<'PYEOF2'
import yaml, sys, os

def load(path):
    try:
        with open(path, "r") as f:
            return yaml.safe_load(f) or {}
    except Exception:
        return {}

config = load(sys.argv[1])   # pipeline_paths.yaml
for _k, _v in load(sys.argv[2]).items():  # run_sybr_config.yaml wins, section by section
    config[_k] = {**config[_k], **_v} if isinstance(_v, dict) and isinstance(config.get(_k), dict) else _v

scripts = config.get("scripts", "script_base")
if not os.path.isabs(scripts):
    scripts = os.path.join(os.getcwd(), scripts)
print(scripts)
PYEOF2
)
        echo "$script_base"
    else
        echo "script_base"
    fi
}

#######################################
# Create parameter file for Snakemake
#######################################
create_param_file() {
    local param_file
    param_file=$(mktemp "$SYBR_TMP/sybr_synteny_params_XXXXXX.yaml")

    cat > "$param_file" <<EOF
# Synteny assignment parameters
# This file is auto-generated by the runner script
# Custom parameters: $([ "$CUSTOM_RESOLUTIONS" = true ] && echo "YES" || echo "NO")

synteny_params:
  # Window sizes in base pairs (comma-separated)
  window_sizes: [$WINDOW_SIZES]
  
  # Step size in base pairs
  step_size: $STEP_SIZE
  
  # Flag to indicate custom parameters were provided
  custom_resolutions: $CUSTOM_RESOLUTIONS
EOF
    
    echo "$param_file"
}

#######################################
# Merge both YAML configs into one temp file
#######################################
merge_configs() {
    python3 - "$PATHS_FILE" "$CONFIG_FILE" <<'PYEOF2'
import yaml, sys, os, tempfile

def load(path):
    try:
        with open(path, "r") as f:
            return yaml.safe_load(f) or {}
    except Exception:
        return {}

def deep_merge(base, override):
    """Merge override into base; sub-dicts are merged key-by-key."""
    result = dict(base)
    for k, v in override.items():
        if isinstance(v, dict) and isinstance(result.get(k), dict):
            result[k] = {**result[k], **v}
        else:
            result[k] = v
    return result

def rebase_paths(cfg, in_base, out_base):
    """Replace inputs/ and outputs/ prefixes with the configured base dirs."""
    if isinstance(cfg, dict):
        return {k: rebase_paths(v, in_base, out_base) for k, v in cfg.items()}
    if isinstance(cfg, list):
        return [rebase_paths(v, in_base, out_base) for v in cfg]
    if isinstance(cfg, str) and not os.path.isabs(cfg):
        if cfg.startswith("inputs/") or cfg == "inputs":
            return os.path.join(in_base, cfg[len("inputs/"):])
        if cfg.startswith("outputs/") or cfg == "outputs":
            return os.path.join(out_base, cfg[len("outputs/"):])
    return cfg

# pipeline_paths.yaml is the base; run_sybr_config.yaml wins on conflict
config = deep_merge(load(sys.argv[1]), load(sys.argv[2]))

# Apply base_input_dir / base_output_dir if set
in_base  = config.get("base_input_dir",  "inputs")
out_base = config.get("base_output_dir", "outputs")
if in_base != "inputs" or out_base != "outputs":
    config = rebase_paths(config, in_base, out_base)

tmp = tempfile.NamedTemporaryFile(mode="w", suffix=".yaml",
                                   prefix="sybr_merged_", delete=False,
                                   dir=os.environ.get("SYBR_TMP"))
yaml.dump(config, tmp)
tmp.close()
print(tmp.name)
PYEOF2
}

#######################################
# Rename folders that older releases spelled "Ancestor_seq_recunstruction"
#######################################
migrate_old_names() {
    python3 - "$PATHS_FILE" "$CONFIG_FILE" <<'PYEOF_MV' || true
import os, sys, yaml
cfg = {}
for path in sys.argv[1:]:
    try:
        with open(path) as f:
            cfg.update(yaml.safe_load(f) or {})
    except Exception:
        pass
for base in (cfg.get("base_input_dir", "inputs"), cfg.get("base_output_dir", "outputs")):
    old = os.path.join(base, "Ancestor_seq_recunstruction")
    new = os.path.join(base, "Ancestor_seq_reconstruction")
    if not os.path.isdir(old):
        continue
    if not os.path.exists(new):
        os.rename(old, new)
        print(f"\033[0;34m[INFO]\033[0m Renamed {old} -> {new} (spelling corrected)", file=sys.stderr)
        continue
    # both exist (e.g. `sybr init` made the new one, old data unpacked next
    # to it): move every file the new folder lacks; never overwrite
    moved, kept = 0, []
    for root, dirs, files in os.walk(old):
        for f in files:
            src = os.path.join(root, f)
            dst = os.path.join(new, os.path.relpath(src, old))
            if os.path.exists(dst):
                kept.append(os.path.relpath(src, base))
                continue
            os.makedirs(os.path.dirname(dst), exist_ok=True)
            os.rename(src, dst)
            moved += 1
    for root, dirs, files in os.walk(old, topdown=False):
        if not os.listdir(root):
            os.rmdir(root)
    print(f"\033[0;34m[INFO]\033[0m Moved {moved} file(s) from {old} into {new} (spelling corrected)",
          file=sys.stderr)
    if kept:
        print(f"\033[1;33m[WARNING]\033[0m Not moved, a file of that name is already in {new}: "
              + ", ".join(kept), file=sys.stderr)
PYEOF_MV
}

#######################################
# Input correction (script_base/prepare_inputs.py, also `sybr prepare`):
# checks every input, shows the corrections it can make and asks before
# applying them; stops the run if something can't be corrected or the
# corrections are declined.
#######################################
correct_inputs() {
    local script
    script="$(get_script_base)/prepare_inputs.py"
    if [ ! -f "$script" ]; then
        log_warning "Input correction script not found: $script - skipping input correction"
        return 0
    fi
    local args=(--project . --config "$CONFIG_FILE" --from-run)
    if $DRY_RUN; then
        args+=(--check)          # a dry run never changes input files
    elif $AUTO_YES; then
        args+=(--yes)
    fi
    log_info "Checking input files (input correction)..."
    local rc=0
    python3 "$script" "${args[@]}" || rc=$?
    case "$rc" in
        0) return 0 ;;
        1) log_error "Input files have problems that can't be corrected automatically (see ERROR above)."
           log_error "Pipeline stopped. Fix the files listed, then run again." ;;
        2) log_error "Input corrections were not applied - pipeline stopped."
           log_error "Accept them with 'sybr prepare' (or run with --yes), or correct the files yourself." ;;
        *) log_error "Input correction failed (exit status $rc) - pipeline stopped." ;;
    esac
    exit 1
}

#######################################
# Input Validation Function
#######################################
validate_inputs() {
    log_info "Validating input files..."

    # Check if Python is available
    if ! command -v python3 &> /dev/null; then
        log_warning "python3 not found, skipping validation"
        return 0
    fi

    # Merge both configs into a single temp file that validate script can read
    MERGED_CONFIG=$(merge_configs)
    if [ -z "$MERGED_CONFIG" ] || [ ! -f "$MERGED_CONFIG" ]; then
        log_warning "Could not merge config files, skipping validation"
        return 0
    fi

    # Get script_base directory from merged configs
    SCRIPT_BASE=$(get_script_base)

    # Check if script_base directory exists
    if [ ! -d "$SCRIPT_BASE" ]; then
        log_warning "Script base directory not found: $SCRIPT_BASE"
        log_warning "Skipping validation."
        rm -f "$MERGED_CONFIG"
        return 0
    fi

    # Check for validation script in script_base
    VALIDATION_SCRIPT="$SCRIPT_BASE/validate_satsuma_files.py"
    if [ ! -f "$VALIDATION_SCRIPT" ]; then
        log_warning "Validation script not found: $VALIDATION_SCRIPT"
        log_warning "Skipping validation. Please ensure validate_satsuma_files.py is in $SCRIPT_BASE"
        rm -f "$MERGED_CONFIG"
        return 0
    fi

    # Run validation against the single merged config file
    if python3 "$VALIDATION_SCRIPT" --config "$MERGED_CONFIG" --verbose; then
        log_success "Input validation passed"
        rm -f "$MERGED_CONFIG"
        return 0
    else
        log_error "Input validation failed - pipeline stopped."
        rm -f "$MERGED_CONFIG"
        # --keep-going is for independent job failures, not for bad inputs
        log_error "Fix the input files listed above (or run 'sybr prepare'), then run again."
        exit 1
    fi
}

#######################################
# Spinner (stderr, PID-controlled)
#######################################
start_spinner() {
    [[ -t 2 ]] || return

    SPINNER_FRAMES=("◐" "◓" "◑" "◒")
    SPINNER_INDEX=0

    tput civis >&2 2>/dev/null || true

    (
        while kill -0 "$SNAKEMAKE_PID" 2>/dev/null; do
            frame=${SPINNER_FRAMES[$SPINNER_INDEX]}
            SPINNER_INDEX=$(( (SPINNER_INDEX + 1) % ${#SPINNER_FRAMES[@]} ))
            printf "\r${LIGHT_VIOLET}Sybr is Running... ${YELLOW}%s${NC}" "$frame" >&2
            sleep 0.1
        done
    ) &
    SPINNER_PID=$!
}

stop_spinner() {
    [[ -n "${SPINNER_PID:-}" ]] && wait "$SPINNER_PID" 2>/dev/null || true
    printf "\r\033[K" >&2
    tput cnorm >&2 2>/dev/null || true
}

#######################################
# Build Snakemake command (array-safe)
#######################################
build_snakemake_cmd() {
    CMD=(snakemake --configfile "$PATHS_FILE" --configfile "$CONFIG_FILE" -j "$CORES" --rerun-incomplete)

    # Add parameters file if custom resolutions were specified
    if [ "$CUSTOM_RESOLUTIONS" = true ]; then
        PARAM_FILE=$(create_param_file)
        CMD+=(--configfiles "$PARAM_FILE")
        log_info "Using custom synteny parameters from: $PARAM_FILE"
    fi

    # If run_satsuma_alignment is on, pass the max_parallel token pool so
    # Snakemake enforces the concurrency limit set in pipeline_paths.yaml.
    local run_satsuma max_parallel
    run_satsuma=$(python3 - "$PATHS_FILE" "$CONFIG_FILE" <<'PYEOF_SA'
import yaml, sys
def load(p):
    try:
        with open(p) as f: return yaml.safe_load(f) or {}
    except Exception: return {}
cfg = load(sys.argv[1])
for _k, _v in load(sys.argv[2]).items():  # merge sections key by key
    cfg[_k] = {**cfg[_k], **_v} if isinstance(_v, dict) and isinstance(cfg.get(_k), dict) else _v
print(str(cfg.get("run_stages", {}).get("run_satsuma_alignment", False)).lower())
PYEOF_SA
)
    if [ "$run_satsuma" = "true" ]; then
        max_parallel=$(python3 - "$PATHS_FILE" "$CONFIG_FILE" <<'PYEOF_MP'
import yaml, sys
def load(p):
    try:
        with open(p) as f: return yaml.safe_load(f) or {}
    except Exception: return {}
cfg = load(sys.argv[1])
for _k, _v in load(sys.argv[2]).items():  # merge sections key by key
    cfg[_k] = {**cfg[_k], **_v} if isinstance(_v, dict) and isinstance(cfg.get(_k), dict) else _v
print(cfg.get("satsuma_align", {}).get("max_parallel", 1))
PYEOF_MP
)
        CMD+=("--resources=satsuma_jobs=${max_parallel}")
        log_info "Satsuma alignment: max ${max_parallel} job(s) in parallel (${max_parallel} × $(python3 - "$PATHS_FILE" "$CONFIG_FILE" <<'PYEOF_TH'
import yaml, sys
def load(p):
    try:
        with open(p) as f: return yaml.safe_load(f) or {}
    except Exception: return {}
cfg = load(sys.argv[1])
for _k, _v in load(sys.argv[2]).items():  # merge sections key by key
    cfg[_k] = {**cfg[_k], **_v} if isinstance(_v, dict) and isinstance(cfg.get(_k), dict) else _v
print(cfg.get("satsuma_align", {}).get("threads", 40))
PYEOF_TH
) threads each)"
    fi

    # If run_lastz_alignment is on, pass the lastz_jobs token pool so
    # Snakemake enforces the concurrency limit set in pipeline_paths.yaml.
    local run_lastz lastz_parallel
    run_lastz=$(python3 - "$PATHS_FILE" "$CONFIG_FILE" <<'PYEOF_LZ'
import yaml, sys
def load(p):
    try:
        with open(p) as f: return yaml.safe_load(f) or {}
    except Exception: return {}
cfg = load(sys.argv[1])
for _k, _v in load(sys.argv[2]).items():  # merge sections key by key
    cfg[_k] = {**cfg[_k], **_v} if isinstance(_v, dict) and isinstance(cfg.get(_k), dict) else _v
print(str(cfg.get("run_stages", {}).get("run_lastz_alignment", False)).lower())
PYEOF_LZ
)
    if [ "$run_lastz" = "true" ]; then
        lastz_parallel=$(python3 - "$PATHS_FILE" "$CONFIG_FILE" <<'PYEOF_LP'
import yaml, sys
def load(p):
    try:
        with open(p) as f: return yaml.safe_load(f) or {}
    except Exception: return {}
cfg = load(sys.argv[1])
for _k, _v in load(sys.argv[2]).items():  # merge sections key by key
    cfg[_k] = {**cfg[_k], **_v} if isinstance(_v, dict) and isinstance(cfg.get(_k), dict) else _v
print(cfg.get("lastz_align", {}).get("max_parallel", 2))
PYEOF_LP
)
        CMD+=("--resources=lastz_jobs=${lastz_parallel}")
        log_info "LastZ alignment: max ${lastz_parallel} job(s) in parallel (${lastz_parallel} × $(python3 - "$PATHS_FILE" "$CONFIG_FILE" <<'PYEOF_LT'
import yaml, sys
def load(p):
    try:
        with open(p) as f: return yaml.safe_load(f) or {}
    except Exception: return {}
cfg = load(sys.argv[1])
for _k, _v in load(sys.argv[2]).items():  # merge sections key by key
    cfg[_k] = {**cfg[_k], **_v} if isinstance(_v, dict) and isinstance(cfg.get(_k), dict) else _v
print(cfg.get("lastz_align", {}).get("threads", 8))
PYEOF_LT
) threads each)"
    fi

    $DRY_RUN && CMD+=(-n)
    $KEEP_GOING && CMD+=(-k)
    ! $VERBOSE && CMD+=(--quiet)

    # Use -- to terminate option parsing so $TARGET is treated as a positional
    # target rule, not as another value for --configfile (which is nargs='+'
    # in Snakemake 8+ and would otherwise swallow the target).
    CMD+=("--" "$TARGET")
}


#######################################
# Output cleanup (--clean flag)
#######################################
cleanup_outputs() {
    # Resolve base_output_dir from config files
    local out_base
    out_base=$(python3 - "$PATHS_FILE" "$CONFIG_FILE" <<'PYEOF3'
import yaml, sys, os

def load(p):
    try:
        with open(p) as f: return yaml.safe_load(f) or {}
    except Exception: return {}

cfg = load(sys.argv[1])
for _k, _v in load(sys.argv[2]).items():  # merge sections key by key
    cfg[_k] = {**cfg[_k], **_v} if isinstance(_v, dict) and isinstance(cfg.get(_k), dict) else _v
print(cfg.get("base_output_dir", "outputs"))
PYEOF3
)

    if [ -z "$out_base" ]; then
        log_warning "--clean: could not determine base_output_dir — skipping cleanup"
        return 0
    fi

    log_info "--clean: removing intermediate files under $out_base"

    # ── Patterns to remove ──────────────────────────────────────────────────
    # Exact file/dir names matched anywhere under base_output_dir
    local EXACT_NAMES=(
        "2bit"
        "chainNet"
        "chainPreNet"
        "clean_axt.done"
        "config.SFs"
        "deschrambler.done"
        "fasize"
        "Makefile.SFs"
        "netFiles.done"
        "netSyntenic.done"
        "params.txt"
        "tree.txt"
        "EBA_results"
        "pre-EBA"
        "brkfile2"
        "brkfile3"
        "EBR_configs_cloned.txt"
        "ebrs_processed.marker"
        "EBRs_split_done.txt"
        "EBRs_subdirs_overlap_done.txt"
        "ebr_stats.log"
        "getENRICH_lineages.log"
        "config2.json"
        "getENRICH_done.txt"
        "all_align.txt"
        "getENRICH_msHSBs.log"
        "inter-msHSBs.txt"
        "msHSBs_done.txt"
        "msHSBs_fasta_done.txt"
        "msHSBs_regions.bed"
        "jobs"
        "logs"
        "synteny_assign_done"
        "st_input"
        "Rplots.pdf"
    )

    # Glob patterns matched anywhere under base_output_dir
    # NOTE: "*_out" is intentionally NOT listed here — it is handled below
    # with path-aware logic so that only {synteny_results}/{sample}_out dirs
    # are removed, while {synteny_results}/{window_size}/{sample}_out dirs
    # (which are needed for downstream steps) are preserved.
    local GLOB_PATTERNS=(
        "all_nonoverlap_combined_*_reformatted.txt"
        "all_nonoverlap_combined_*.txt"
    )

    local removed=0
    local failed=0

    # ── Remove exact-name matches ────────────────────────────────────────────
    for name in "${EXACT_NAMES[@]}"; do
        while IFS= read -r -d '' target; do
            if rm -rf "$target" 2>/dev/null; then
                (( removed++ )) || true
            else
                (( failed++ )) || true
            fi
        done < <(find "$out_base" -name "$name" -print0 2>/dev/null)
    done

    # ── Remove glob-pattern matches ──────────────────────────────────────────
    for pattern in "${GLOB_PATTERNS[@]}"; do
        while IFS= read -r -d '' target; do
            if rm -rf "$target" 2>/dev/null; then
                (( removed++ )) || true
            else
                (( failed++ )) || true
            fi
        done < <(find "$out_base" -name "$pattern" -print0 2>/dev/null)
    done

    # ── Remove *_out dirs that are direct children of synteny_results only ───
    # This avoids removing {window_size}/{sample}_out subdirs, which must be
    # kept, while still cleaning up {synteny_results}/{sample}_out dirs.
    local synteny_results
    synteny_results=$(python3 - "$PATHS_FILE" "$CONFIG_FILE" <<'PYEOF_SR'
import yaml, sys, os

def load(p):
    try:
        with open(p) as f: return yaml.safe_load(f) or {}
    except Exception: return {}

cfg = load(sys.argv[1])
for _k, _v in load(sys.argv[2]).items():  # merge sections key by key
    cfg[_k] = {**cfg[_k], **_v} if isinstance(_v, dict) and isinstance(cfg.get(_k), dict) else _v
out_base = cfg.get("base_output_dir", "outputs")
sr = cfg.get("synteny_results", "outputs/synteny_processing")
# sr may already be absolute, or relative — resolve against out_base if relative
if not os.path.isabs(sr):
    # Strip a leading "outputs/" prefix if present, then join with out_base
    if sr.startswith("outputs/"):
        sr = os.path.join(out_base, sr[len("outputs/"):])
    else:
        sr = os.path.join(out_base, sr)
print(sr)
PYEOF_SR
)
    if [ -n "$synteny_results" ] && [ -d "$synteny_results" ]; then
        # -maxdepth 1 ensures we only match immediate children, not deeper paths
        while IFS= read -r -d '' target; do
            if rm -rf "$target" 2>/dev/null; then
                (( removed++ )) || true
            else
                (( failed++ )) || true
            fi
        done < <(find "$synteny_results" -maxdepth 1 -name "*_out" -print0 2>/dev/null)
    else
        log_warning "--clean: synteny_results dir not found ($synteny_results) — skipping *_out cleanup"
    fi

    # ── Remove chain/net only as direct children of Ancestor_seq_reconstruction ──
    # These names also appear deeper in the tree (e.g. data/vaga/habrotrocha/chain,
    # data/vaga/habrotrocha/net) and must be preserved, so we cannot use a global
    # find. Only the top-level siblings are intermediate outputs safe to delete.
    local ancestor_dir
    ancestor_dir=$(python3 - "$PATHS_FILE" "$CONFIG_FILE" <<'PYEOF_AN'
import yaml, sys, os

def load(p):
    try:
        with open(p) as f: return yaml.safe_load(f) or {}
    except Exception: return {}

cfg = load(sys.argv[1])
for _k, _v in load(sys.argv[2]).items():  # merge sections key by key
    cfg[_k] = {**cfg[_k], **_v} if isinstance(_v, dict) and isinstance(cfg.get(_k), dict) else _v
out_base = cfg.get("base_output_dir", "outputs")
an = cfg.get("chainNet", {}).get("output_dir", "outputs/Ancestor_seq_reconstruction")
if not os.path.isabs(an):
    if an.startswith("outputs/"):
        an = os.path.join(out_base, an[len("outputs/"):])
    else:
        an = os.path.join(out_base, an)
print(an)
PYEOF_AN
)
    if [ -n "$ancestor_dir" ] && [ -d "$ancestor_dir" ]; then
        for name in chain net; do
            target="$ancestor_dir/$name"
            if [ -e "$target" ]; then
                if rm -rf "$target" 2>/dev/null; then
                    (( removed++ )) || true
                else
                    (( failed++ )) || true
                fi
            fi
        done
    else
        log_warning "--clean: Ancestor_seq_reconstruction dir not found ($ancestor_dir) — skipping chain/net cleanup"
    fi

    echo
    log_success "Cleanup complete — $removed item(s) removed, $failed could not be removed"
}

#######################################
# Main
#######################################
main() {
    print_header
    echo

    migrate_old_names

    # Input correction, then validation; either stops the run on failure
    if ! $SKIP_VALIDATION; then
        correct_inputs
        validate_inputs
    else
        log_warning "Skipping input correction and validation (--skip-validation)"
    fi
    
    build_snakemake_cmd

    # Unlock with the run's own command (window sizes etc.): the config is
    # evaluated during --unlock too, and must match the run.
    if $UNLOCK; then
        log_info "Unlocking working directory..."
        # CMD ends with "-- <target>"; options must come before the "--"
        "${CMD[@]:0:${#CMD[@]}-2}" --unlock || true
        echo
    fi

    start_time=$(date +%s)

    ###################################
    # Run Snakemake
    ###################################
    # Temp file captures all snakemake output so we can show it on failure
    SNAKEMAKE_LOG=$(mktemp "$SYBR_TMP/sybr_snakemake_XXXX.log")
    # Don't set trap EXIT here - we have a global trap

    set +e
    # Run snakemake in a process group so we can kill the whole group later
    setsid "${CMD[@]}" > >(
        declare -A seen_warn=()
        tee "$SNAKEMAKE_LOG" | while IFS= read -r line; do
            if [[ "$line" == *Completed* ]]; then
                printf "\n${GREEN}✔ %s${NC}\n" "$line"
            elif [[ "$line" == *"[config] WARNING"* && -z "${seen_warn[$line]:-}" ]]; then
                # config warnings (e.g. eba.ebr_extension > 5 kb), once each
                seen_warn[$line]=1
                printf "\n${YELLOW}⚠ %s${NC}\n" "$line"
            fi
        done
    ) 2>&1 &

    SNAKEMAKE_PID=$!
    echo "$SNAKEMAKE_PID" > "$SYBR_TMP/snakemake_pid"

    start_spinner
    wait "$SNAKEMAKE_PID"
    exit_status=$?
    set -e

    stop_spinner

    end_time=$(date +%s)
    duration=$((end_time - start_time))

    echo
    if [ "$exit_status" -eq 0 ]; then
        log_success "Pipeline completed successfully in ${duration}s"
        if $CLEAN; then
            echo
            cleanup_outputs
        fi
    else
        log_error "Pipeline failed after ${duration}s — Snakemake output:"
        echo "────────────────────────────────────────────────" >&2
        cat "$SNAKEMAKE_LOG" >&2
        echo "────────────────────────────────────────────────" >&2
        exit 1
    fi
}

main "$@"
