# Configuration handling module

import os
import glob
import sys
import subprocess
import tempfile
import math

# Load static paths first, then user config.
# Snakemake does a SHALLOW merge of top-level keys, so dict-valued keys like
# "eba:" that appear in both files would be overwritten entirely.
# We fix this below with an explicit deep-merge after both files are loaded.
_PATHS_CONFIG_FILE = os.getenv("SYBR_PIPELINE_PATHS_CONFIG", "pipeline_paths.yaml")
_RUN_CONFIG_FILE = os.getenv("SYBR_RUN_CONFIG", "run_sybr_config.yaml")

configfile: _PATHS_CONFIG_FILE
configfile: _RUN_CONFIG_FILE

# Deep-merge any top-level dicts that are intentionally split across both files.
# pipeline_paths.yaml is loaded first so run_sybr_config.yaml wins on conflict.
def _deep_merge(base, override):
    """Recursively merge override into base dict, returning a new dict.
    Nested dicts are merged recursively; all other types are overwritten.
    """
    result = dict(base)
    for k, v in override.items():
        if isinstance(v, dict) and isinstance(result.get(k), dict):
            result[k] = _deep_merge(result[k], v)
        else:
            result[k] = v
    return result

def _deep_merge_from_files(cfg, *yaml_files):
    """Re-read each yaml file and deep-merge its dict keys into cfg."""
    import yaml as _yaml
    layers = []
    for path in yaml_files:
        try:
            with open(path) as _f:
                layers.append(_yaml.safe_load(_f) or {})
        except Exception:
            layers.append({})
    for layer in layers:
        cfg = _deep_merge(cfg, layer)
    return cfg

config = _deep_merge_from_files(config, _PATHS_CONFIG_FILE, _RUN_CONFIG_FILE)

# Rebase all "inputs/..." and "outputs/..." paths in the config using
# base_input_dir and base_output_dir from run_sybr_config.yaml.
# This lets users set a single pair of absolute dirs and have every
# downstream path automatically point to the right place.
def _rebase_paths(cfg, in_base, out_base):
    """
    Walk every string value in cfg (recursively).
    - Values starting with "inputs/"  → replace that prefix with in_base
    - Values starting with "outputs/" → replace that prefix with out_base
    Already-absolute paths are left untouched.
    """
    if isinstance(cfg, dict):
        return {k: _rebase_paths(v, in_base, out_base) for k, v in cfg.items()}
    if isinstance(cfg, list):
        return [_rebase_paths(v, in_base, out_base) for v in cfg]
    if isinstance(cfg, str) and not os.path.isabs(cfg):
        if cfg.startswith("inputs/") or cfg == "inputs":
            return os.path.join(in_base, cfg[len("inputs/"):])
        if cfg.startswith("outputs/") or cfg == "outputs":
            return os.path.join(out_base, cfg[len("outputs/"):])
    return cfg

# Always resolve the base dirs to absolute paths (relative ones are taken
# relative to the workflow working directory) and rebase everything onto
# them. Several rules `cd` into a working directory and then write their
# output/marker paths, which only works if those paths are absolute.
_in_base  = os.path.abspath(config.get("base_input_dir",  "inputs"))
_out_base = os.path.abspath(config.get("base_output_dir", "outputs"))
config["base_input_dir"]  = _in_base
config["base_output_dir"] = _out_base
config = _rebase_paths(config, _in_base, _out_base)

# Older releases spelled the ancestor stage "Ancestor_seq_recunstruction":
# accept that run_stages key and rename old-spelled project folders.
_OLD_ANCESTOR, _NEW_ANCESTOR = "Ancestor_seq_recunstruction", "Ancestor_seq_reconstruction"
_stages = config.setdefault("run_stages", {})
if _OLD_ANCESTOR in _stages:
    _stages.setdefault(_NEW_ANCESTOR, _stages.pop(_OLD_ANCESTOR))
for _base in (_in_base, _out_base):
    _old, _new = os.path.join(_base, _OLD_ANCESTOR), os.path.join(_base, _NEW_ANCESTOR)
    if not os.path.isdir(_old):
        continue
    if not os.path.exists(_new):
        os.rename(_old, _new)
        print(f"[config] renamed {_old} -> {_new}", file=sys.stderr)
        continue
    # both exist: move the files the new folder lacks, never overwrite
    for _root, _dirs, _files in os.walk(_old):
        for _f in _files:
            _src = os.path.join(_root, _f)
            _dst = os.path.join(_new, os.path.relpath(_src, _old))
            if not os.path.exists(_dst):
                os.makedirs(os.path.dirname(_dst), exist_ok=True)
                os.rename(_src, _dst)
    for _root, _dirs, _files in os.walk(_old, topdown=False):
        if not os.listdir(_root):
            os.rmdir(_root)
    print(f"[config] merged {_old} into {_new}", file=sys.stderr)

# ── Determine whether the de-novo alignment module is active ────────────────
_RUN_SATSUMA_ALIGNMENT = config.get("run_stages", {}).get("run_satsuma_alignment", False)

try:
    # When run_satsuma_alignment is ON, satsuma_alignments points to the
    # *output* of SatsumaSynteny2, so it won't exist yet at config time — that
    # is expected and not an error.  We therefore only require the key to be
    # present (it still needs to be defined as a path for the sort rule), but
    # we do not require the directory to already exist.
    required_keys = [
        "synteny_results", "scripts", "reference_name", "reference_species", "run_stages"
    ]
    # satsuma_alignments is always required as a config key (used in sort rule),
    # but when run_satsuma_alignment is active its value is overridden below.
    if not _RUN_SATSUMA_ALIGNMENT:
        required_keys.append("satsuma_alignments")

    for key in required_keys:
        if key not in config:
            raise ValueError(f"Missing required config key: {key}")

    # When de-novo alignment is active, satsuma_align section must be present
    if _RUN_SATSUMA_ALIGNMENT:
        if "satsuma_align" not in config:
            raise ValueError(
                "run_stages.run_satsuma_alignment is true but 'satsuma_align' "
                "section is missing from pipeline_paths.yaml"
            )
        for _sub in ("fasta_dir", "output_dir", "tool_path"):
            if _sub not in config["satsuma_align"]:
                raise ValueError(
                    f"Missing required key satsuma_align.{_sub} in pipeline_paths.yaml"
                )

    # When de-novo LastZ alignment is active, lastz_align section must be present.
    # Also requires satsuma_align.fasta_dir since FASTA files are shared.
    _RUN_LASTZ_ALIGNMENT = config.get("run_stages", {}).get("run_lastz_alignment", False)
    if _RUN_LASTZ_ALIGNMENT:
        if "lastz_align" not in config:
            raise ValueError(
                "run_stages.run_lastz_alignment is true but 'lastz_align' "
                "section is missing from pipeline_paths.yaml"
            )
        if "tool_path" not in config["lastz_align"]:
            raise ValueError(
                "Missing required key lastz_align.tool_path in pipeline_paths.yaml"
            )
        if "satsuma_align" not in config or "fasta_dir" not in config.get("satsuma_align", {}):
            raise ValueError(
                "run_stages.run_lastz_alignment is true but satsuma_align.fasta_dir "
                "is missing from pipeline_paths.yaml — lastz_alignment.smk reads "
                "FASTA files from the same directory as satsuma_alignment.smk"
            )

    # Handle optional scaffolds_file
    if "eba_format" in config:
        if "scaffolds_file" not in config["eba_format"]:
            config["eba_format"]["scaffolds_file"] = "ALL_CHROMOSOMES"
        elif config["eba_format"]["scaffolds_file"] == "Chromosomes":
            config["eba_format"]["scaffolds_file"] = "ALL_CHROMOSOMES"

except Exception as e:
    raise ValueError(f"Error loading config: {str(e)}")

# Function to resolve relative paths
def resolve_path(path, base_dir=None):
    """Resolve relative paths to absolute paths relative to workflow directory"""
    if path is None:
        return None
    if isinstance(path, str):
        if os.path.isabs(path):
            return path
        if path in ["ALL_CHROMOSOMES", "Chromosomes"]:
            return path
        if base_dir:
            return os.path.join(base_dir, path)
        return os.path.join(workflow.basedir, path)
    return path

def resolve_config_paths(config_dict, base_key=None):
    """Recursively resolve all paths in config dictionary"""
    resolved_config = {}
    for key, value in config_dict.items():
        if isinstance(value, dict):
            resolved_config[key] = resolve_config_paths(value, base_key=key)
        elif isinstance(value, str) and any(path_term in key.lower() for path_term in ['dir', 'file', 'path', 'results', 'alignments', 'input']):
            if base_key == 'eba_tools' and key == 'eba_script_path':
                resolved_config[key] = resolve_path(value, workflow.basedir)
            else:
                resolved_config[key] = resolve_path(value)
        else:
            resolved_config[key] = value
    return resolved_config

# Path resolution is handled by _rebase_paths above using base_input_dir /
# base_output_dir.  The resolve_config_paths pass below is intentionally
# removed because it re-anchored every path to workflow.basedir, which
# silently overrode the user-supplied base_input_dir / base_output_dir values.


# ── Global variables accessible in all modules ──────────────────────────────

# When run_satsuma_alignment is active, SATSUMA_ALIGNMENTS points to the
# output_dir of the alignment module so the sort rule can find the .txt files
# produced by SatsumaSynteny2.  Otherwise it uses the static pre-computed dir.
if _RUN_SATSUMA_ALIGNMENT:
    SATSUMA_ALIGNMENTS = config["satsuma_align"]["output_dir"]
    # Ensure the output directory exists so downstream glob won't fail before
    # the alignment rules have created it.
    try:
        os.makedirs(SATSUMA_ALIGNMENTS, exist_ok=True)
    except PermissionError:
        raise ValueError(
            f"[config] Cannot create Satsuma alignment output directory: {SATSUMA_ALIGNMENTS}\n"
            f"Check that base_output_dir in run_sybr_config.yaml points to a writable location."
        )
    print(
        f"[config] run_satsuma_alignment = ON  "
        f"→ alignments will be written to: {SATSUMA_ALIGNMENTS}"
    )
else:
    SATSUMA_ALIGNMENTS = config["satsuma_alignments"]
    print(
        f"[config] run_satsuma_alignment = OFF "
        f"→ using pre-computed alignments from: {SATSUMA_ALIGNMENTS}"
    )

# ── LastZ alignment dir — redirect when run_lastz_alignment is active ────────
_RUN_LASTZ_ALIGNMENT = config.get("run_stages", {}).get("run_lastz_alignment", False)
if _RUN_LASTZ_ALIGNMENT:
    LASTZ_ALIGNMENTS = config["lastz_align"]["output_dir"]
    try:
        os.makedirs(LASTZ_ALIGNMENTS, exist_ok=True)
    except PermissionError:
        raise ValueError(
            f"[config] Cannot create LastZ alignment output directory: {LASTZ_ALIGNMENTS}\n"
            f"Check that base_output_dir in run_sybr_config.yaml points to a writable location."
        )
    # Redirect chainNet.lastZ_alignments so alignment_processing.smk reads
    # from the correct location automatically
    config["chainNet"]["lastZ_alignments"] = LASTZ_ALIGNMENTS
    print(
        f"[config] run_lastz_alignment  = ON  "
        f"→ .axt files will be written to: {LASTZ_ALIGNMENTS}"
    )
else:
    LASTZ_ALIGNMENTS = config["chainNet"]["lastZ_alignments"]
    print(
        f"[config] run_lastz_alignment  = OFF"
        f" → using pre-computed .axt files from: {LASTZ_ALIGNMENTS}"
    )

SYNTENY_RESULTS = config["synteny_results"]
SCRIPTS         = config["scripts"]
REFERENCE       = config["reference_species"]
RUN_STAGES      = config["run_stages"]

# HGT overlap is an optional add-on: without inputs/HGTs/hgt.txt skip it
# with a warning instead of failing the whole run with MissingInputException.
if RUN_STAGES.get("hgt_overlap_analysis", False):
    _hgt_txt = os.path.join(
        config.get("hgt_overlap", {}).get(
            "hgt_dir", os.path.join(config.get("base_input_dir", "inputs"), "HGTs")),
        "hgt.txt")
    if not os.path.isfile(_hgt_txt):
        RUN_STAGES["hgt_overlap_analysis"] = False
        print(f"[config] WARNING: hgt_overlap_analysis is on but {_hgt_txt} does not exist"
              " -> HGT overlap analysis skipped (add hgt.txt, or set"
              " hgt_overlap_analysis: false to silence this)", file=sys.stderr)

# ── Chr-FASTA preparation ─────────────────────────────────────────────────────
# Modules run_satsuma_alignment, chainNet_generation, and
# Ancestor_seq_reconstruction need FASTA files with:
#   • filename  : genus prefix stripped  → sps1.fa  (not Genus_sps1.fa)
#   • headers   : plain numbers prefixed → >chr1    (not >1)
# The original fasta_dir is kept intact; converted copies go to chr_fasta_dir.
# chr-FASTA (short filenames + >chr* headers) is only needed by the
# chainNet / LastZ / Ancestor modules.  Satsuma, synteny_processing,
# eba_analysis, and enrichment_analysis use the original FASTA files
# (Genus_sps1.fa with plain numeric headers like >1, >2 …).
_NEEDS_CHR_FASTA = (
    RUN_STAGES.get("run_lastz_alignment", False)
    or RUN_STAGES.get("chainNet_generation", False)
    or RUN_STAGES.get("Ancestor_seq_reconstruction", False)
)

# chr_fasta_dir: read from config (set in pipeline_paths.yaml).
# The value in pipeline_paths.yaml uses "outputs/fasta_chr" so _rebase_paths
# will have already mapped it to base_output_dir/fasta_chr.
# Fallback (safety net): place it inside base_output_dir, never inside inputs/.
_raw_chr_fasta_dir = config.get("satsuma_align", {}).get(
    "chr_fasta_dir",
    os.path.join(_out_base, "fasta_chr")
)
CHR_FASTA_DIR = _raw_chr_fasta_dir

if _NEEDS_CHR_FASTA:
    try:
        os.makedirs(CHR_FASTA_DIR, exist_ok=True)
    except PermissionError:
        raise ValueError(
            f"[config] Cannot create chr-FASTA directory: {CHR_FASTA_DIR}\n"
            f"Check that base_input_dir in run_sybr_config.yaml points to a writable location."
        )
    print(
        f"[config] chr-FASTA preparation = ON\n"
        f"  source : {config.get('satsuma_align', {}).get('fasta_dir', 'inputs/fasta')}\n"
        f"  dest   : {CHR_FASTA_DIR}"
    )

    # ── Rule: convert one FASTA file ─────────────────────────────────────────
    # Input:  Genus_sps1.fa  with headers like  >1  >2  …
    # Output: sps1.fa        with headers like  >chr1  >chr2  …
    #
    # Wildcard {sps_stem} = species-only part of the filename (e.g. "sps1").
    # The rule discovers the source file by globbing for *_{sps_stem}.fa[sta].
    # For the reference (e.g. Genus_sps1.fa) sps_stem == reference_species.

    _ORIG_FASTA_DIR = config["satsuma_align"]["fasta_dir"]

    # Build a map:  sps_stem (short) → original FASTA path
    # Convention: the short name is everything after the first underscore,
    # lowercased.  If no underscore, the full stem is used as-is.
    #   Genus_sps1.fa  → sps1
    #   sps1.fa        → sps1   (already short, nothing to strip)
    _orig_fasta_map = {}   # sps_stem → original path
    for _ext in (".fa", ".fna", ".fasta"):
        for _f in glob.glob(os.path.join(_ORIG_FASTA_DIR, f"*{_ext}")):
            _full_stem = os.path.splitext(os.path.basename(_f))[0]
            _short     = _full_stem.split("_", 1)[-1]   # "Genus_sps1" → "sps1"
            _orig_fasta_map[_short] = _f

    _CHR_FASTA_SPECIES = sorted(_orig_fasta_map.keys())

    rule prepare_chr_fasta:
        """Copy one FASTA from fasta_dir to chr_fasta_dir.

        Transformations applied:
          1. Filename: strip Genus_ prefix  →  sps1.fa
          2. Headers:  prepend 'chr' to bare numeric IDs  →  >chr1, >chr2 …
             Headers that already start with 'chr' are left unchanged.
        """
        input:
            orig = lambda wildcards: _orig_fasta_map[wildcards.sps_stem]
        output:
            chr_fa = CHR_FASTA_DIR + "/{sps_stem}.fa"
        log:
            CHR_FASTA_DIR + "/logs/{sps_stem}_prepare.log"
        shell:
            r"""
            set -euo pipefail
            mkdir -p "$(dirname {log})"
            echo "=== prepare_chr_fasta ===" | tee {log}
            echo "Source : {input.orig}"     | tee -a {log}
            echo "Dest   : {output.chr_fa}"  | tee -a {log}

            # Rewrite headers: ">1" → ">chr1", ">chr1" left as-is
            awk '
                /^>/ {{
                    header = substr($0, 2)          # strip leading >
                    if (header !~ /^chr/) {{
                        # bare numeric or any non-chr name: prepend chr
                        print ">chr" header
                    }} else {{
                        print $0
                    }}
                    next
                }}
                {{ print }}
            ' "{input.orig}" > "{output.chr_fa}"

            NSEQ=$(grep -c "^>" "{output.chr_fa}" || true)
            echo "Headers rewritten ($NSEQ sequences)." | tee -a {log}
            echo -e "\e[32;1m✔\e[0m \e[33;1mPrepared\e[0m chr-FASTA: \e[36;1m{wildcards.sps_stem}\e[0m" >&2
            """

    # ── Aggregate marker: all chr-FASTAs ready ───────────────────────────────
    rule prepare_chr_fasta_all:
        input:
            expand(CHR_FASTA_DIR + "/{sps_stem}.fa", sps_stem=_CHR_FASTA_SPECIES)
        output:
            touch(CHR_FASTA_DIR + "/.chr_fasta_done")
        shell:
            """
            echo "All chr-FASTA files prepared."
            ls -lh {input}
            echo -e "\e[32;1m✔\e[0m \e[33;1mCompleted\e[0m all chr-FASTA preparations" >&2
            """

    # ── Cleanup: remove fasta_chr once all consumers have finished ────────────
    # The .fa files in fasta_chr/ are read only by fasta_to_2bit and
    # generate_chrom_sizes, which produce .2bit and .size files respectively.
    # Everything downstream (axt_to_chain, chainPreNet, chainNet, netSyntenic,
    # reorganize_data, deschrambler) uses only those derived files, so it is
    # safe to delete fasta_chr/ as soon as all .2bit and .size files exist.
    # Only defined when chainNet_generation is active (it owns those rules).
    if RUN_STAGES.get("chainNet_generation", False):
        _CHAIN_OUT = config["chainNet"].get("output_dir", ".")

        rule cleanup_chr_fasta:
            """Delete fasta_chr/ after all consumers have finished.

            Waits for:
              • all .2bit files  (fasta_to_2bit)
              • all .size files  (generate_chrom_sizes)
              • lastz_alignment_all marker (run_lastz reads .fa files directly)
              • satsuma_alignment_all marker (run_satsuma reads .fa files directly)
            Only the markers that correspond to active modules are included.
            """
            input:
                twobit = expand(_CHAIN_OUT + "/2bit/{species}.2bit",
                                species=_CHR_FASTA_SPECIES),
                sizes  = expand(_CHAIN_OUT + "/fasize/{species}.size",
                                species=_CHR_FASTA_SPECIES),
                # Wait for LastZ / Satsuma alignments to finish — those rules
                # read the .fa files directly and must complete before deletion.
                # run_lastz reads .fa files directly; wait for it to finish
                lastz_done = (
                    [os.path.join(config["lastz_align"]["output_dir"], ".lastz_alignment_done")]
                    if RUN_STAGES.get("run_lastz_alignment", False)
                    else []
                )
                # Note: run_satsuma_alignment uses the ORIGINAL fasta_dir, not
                # CHR_FASTA_DIR, so no dependency on satsuma_done needed here.
            output:
                touch(_CHAIN_OUT + "/.chr_fasta_cleanup_done")
            params:
                chr_fasta_dir = CHR_FASTA_DIR
            shell:
                r"""
                set -euo pipefail
                echo -e "\e[33;1mCleaning up\e[0m chr-FASTA directory: {params.chr_fasta_dir}" >&2

                # Safety: confirm all derived files exist before deleting anything
                MISSING=0
                for f in {input.twobit} {input.sizes}; do
                    if [ ! -f "$f" ]; then
                        echo "  ERROR: expected derived file missing: $f" >&2
                        MISSING=1
                    fi
                done
                if [ "$MISSING" -eq 1 ]; then
                    echo "  Aborting cleanup — some derived files are missing." >&2
                    exit 1
                fi

                rm -rf "{params.chr_fasta_dir}"
                echo -e "\e[32;1m✔\e[0m \e[33;1mRemoved\e[0m chr-FASTA directory: {params.chr_fasta_dir}" >&2
                """

# Define ebrs_dir globally
ebrs_dir = config["eba_format"].get("ebrs_dir", "EBRs")

# Get synteny parameters if provided
if "synteny_params" in config:
    WINDOW_SIZES       = config["synteny_params"]["window_sizes"]
    STEP_SIZE          = config["synteny_params"]["step_size"]
    CUSTOM_RESOLUTIONS = config["synteny_params"].get("custom_resolutions", False)
else:
    WINDOW_SIZES       = [100000, 300000, 500000]
    STEP_SIZE          = 30000
    CUSTOM_RESOLUTIONS = False

# Create output directory if it doesn't exist
try:
    os.makedirs(SYNTENY_RESULTS, exist_ok=True)
except PermissionError:
    raise ValueError(
        f"[config] Cannot create synteny results directory: {SYNTENY_RESULTS}\n"
        f"Check that base_output_dir in run_sybr_config.yaml points to a writable location.\n"
        f"Current value: {config.get('base_output_dir', '(not set)')}"
    )

# ── Pre-flight input validation ──────────────────────────────────────────────
# Calls validate_satsuma_files.py with the fully merged + rebased config so
# every required input file/directory is checked before the DAG is built.
def _run_input_validation(cfg):
    validator = os.path.join(workflow.basedir, "script_base", "validate_satsuma_files.py")
    if not os.path.isfile(validator):
        print(f"[config] WARNING: Input validator not found at {validator} — skipping pre-flight check")
        return

    try:
        import yaml as _yaml_val
    except ImportError:
        print("[config] WARNING: PyYAML not available — skipping pre-flight input check")
        return

    # Dump the merged + rebased config to a temp file so the validator can read it
    with tempfile.NamedTemporaryFile(mode="w", suffix=".yaml", delete=False) as _tmp:
        _yaml_val.dump(dict(cfg), _tmp)
        _tmp_path = _tmp.name

    try:
        result = subprocess.run(
            [sys.executable, validator, "--config", _tmp_path]
        )
        if result.returncode != 0:
            raise ValueError(
                "[config] Pre-flight input validation failed.\n"
                "Resolve the missing files / directories listed above, then re-run."
            )
    finally:
        try:
            os.unlink(_tmp_path)
        except OSError:
            pass

_run_input_validation(config)

# ── Sample discovery ─────────────────────────────────────────────────────────
if RUN_STAGES.get("synteny_processing", True):
    try:
        if _RUN_SATSUMA_ALIGNMENT:
            # Samples are derived from the FASTA files in fasta_dir.
            # The alignment module names its output files as
            # {query}_{reference_name}.txt, so we discover from FASTA stems.
            _fasta_dir = config["satsuma_align"]["fasta_dir"]
            _ref_name  = config["reference_name"]
            _fasta_stems = []
            for _ext in (".fa", ".fna", ".fasta"):
                _fasta_stems.extend(
                    os.path.splitext(os.path.basename(f))[0]
                    for f in glob.glob(os.path.join(_fasta_dir, f"*{_ext}"))
                )
            # Query species = all stems except the reference
            _query_stems = sorted(s for s in _fasta_stems if s != _ref_name)
            # Sample name = just the query species name, matching the
            # {query}.txt output file from run_satsuma
            SAMPLES = _query_stems
            if not SAMPLES:
                raise ValueError(
                    f"[config] run_satsuma_alignment is ON but no query FASTA "
                    f"files found in {_fasta_dir} (excluding reference '{_ref_name}')"
                )
            print(f"[config] Samples derived from FASTA files: {SAMPLES}")
        else:
            # Original behaviour: discover from existing alignment .txt files
            sample_files = glob.glob(f"{SATSUMA_ALIGNMENTS}/*_*.txt")
            SAMPLES = sorted(
                os.path.splitext(os.path.basename(f))[0]
                for f in sample_files
            )
            if not SAMPLES:
                raise ValueError(
                    f"No sample files found in {SATSUMA_ALIGNMENTS}"
                )
            print(f"Discovered {len(SAMPLES)} samples: {SAMPLES}")

    except ValueError:
        raise
    except Exception as e:
        raise ValueError(f"Error discovering samples: {str(e)}")
else:
    SAMPLES = []

# ── Sequence lengths file ────────────────────────────────────────────────────
# Every module reads the lengths file from one canonical location in the
# output folder. Rule prepare_sequence_lengths fills it:
#   - "user":     copy the file at config["sequence_lengths_file"]
#                 (default inputs/synteny_processing/all_sequence_lengths.txt)
#                 if the user supplied one
#   - "generate": otherwise build it from the FASTAs with genome_length_maker.sh,
#                 for exactly this run's window sizes and samples
def window_tag(window_size):
    """Resolution label used in plot dirs and the lengths file - must match
    how script_base/script.sh names resolution directories."""
    ws = int(window_size)
    return f"{ws // 1000}k" if ws % 1000 == 0 else str(ws)

def _find_fasta(fasta_dir, stem):
    for _ext in (".fa", ".fasta", ".fna"):
        _f = os.path.join(fasta_dir, stem + _ext)
        if os.path.isfile(_f):
            return _f
    return None

SEQUENCE_LENGTHS_FILE  = os.path.join(SYNTENY_RESULTS, "all_sequence_lengths.txt")
SEQUENCE_LENGTHS_USER  = config.get("sequence_lengths_file", "")
SEQUENCE_LENGTHS_TAGS  = [window_tag(w) for w in WINDOW_SIZES]
SEQUENCE_LENGTHS_FASTA_DIR = config.get("satsuma_align", {}).get("fasta_dir", "")
SEQUENCE_LENGTHS_INPUTS = []

if SEQUENCE_LENGTHS_USER and os.path.isfile(SEQUENCE_LENGTHS_USER):
    SEQUENCE_LENGTHS_MODE = "user"
else:
    SEQUENCE_LENGTHS_MODE = "generate"

_SEQUENCE_LENGTHS_MISMATCH = ""
if RUN_STAGES.get("synteny_processing", True):
    if SEQUENCE_LENGTHS_MODE == "user":
        # A supplied file only works if it has reference rows for every window
        # size of this run. If it doesn't, generate a matching one from the
        # FASTAs instead (the supplied file is left as it is).
        _found_tags = set()
        with open(SEQUENCE_LENGTHS_USER) as _lf:
            for _line in _lf:
                _cols = _line.rstrip("\n").split("\t")
                if len(_cols) >= 3 and ":" in _cols[2]:
                    _found_tags.add(_cols[2].rsplit(":", 1)[1])
        _missing_tags = [t for t in SEQUENCE_LENGTHS_TAGS if t not in _found_tags]
        if _missing_tags:
            _SEQUENCE_LENGTHS_MISMATCH = (
                f"{SEQUENCE_LENGTHS_USER} has no reference rows for window size(s) "
                f"{', '.join(_missing_tags)} used by this run "
                f"(it has: {', '.join(sorted(_found_tags)) or 'none'})")
            print(f"[config] sequence lengths: {_SEQUENCE_LENGTHS_MISMATCH} - "
                  f"generating a matching file from the FASTA files instead")
            SEQUENCE_LENGTHS_MODE = "generate"
        else:
            SEQUENCE_LENGTHS_INPUTS = [SEQUENCE_LENGTHS_USER]
            print(f"[config] sequence lengths: using user-supplied {SEQUENCE_LENGTHS_USER}")
    if SEQUENCE_LENGTHS_MODE == "generate":
        _ref_fa = _find_fasta(SEQUENCE_LENGTHS_FASTA_DIR, config["reference_name"])
        _sample_fas = {s: _find_fasta(SEQUENCE_LENGTHS_FASTA_DIR, s) for s in SAMPLES}
        _missing_fa = ([config["reference_name"]] if _ref_fa is None else []) + \
                      [s for s, f in _sample_fas.items() if f is None]
        if _missing_fa:
            _why = (_SEQUENCE_LENGTHS_MISMATCH if _SEQUENCE_LENGTHS_MISMATCH else
                    f"all_sequence_lengths.txt was not supplied "
                    f"({SEQUENCE_LENGTHS_USER or 'sequence_lengths_file not set'})")
            raise ValueError(
                f"[config] {_why} and a matching one cannot be generated: no FASTA "
                f"(.fa/.fasta/.fna) in {SEQUENCE_LENGTHS_FASTA_DIR} "
                f"for: {', '.join(_missing_fa)}.\n"
                f"Add those FASTA files, or supply a lengths file for these window sizes."
            )
        SEQUENCE_LENGTHS_INPUTS = [_ref_fa] + [_sample_fas[s] for s in SAMPLES]
        print(f"[config] sequence lengths: will generate {SEQUENCE_LENGTHS_FILE} "
              f"from {SEQUENCE_LENGTHS_FASTA_DIR} (windows: {', '.join(SEQUENCE_LENGTHS_TAGS)})")

# ── EBA parameters derived from the run ─────────────────────────────────────
# eba.n = number of (query) species EBA works on = number of alignment files.
# eba.p = EBA's primary resolution, in kb; the EBA-input/<p> folder only
#         exists for the run's window sizes, so p must be one of them.
# eba.r = reference species.
# Any may be "auto": n -> number of samples, p -> the middle window size,
# r -> reference_name.
if RUN_STAGES.get("eba_analysis", True):
    _eba = config.setdefault("eba", {})
    if str(_eba.get("r", "auto")).lower() == "auto":
        _eba["r"] = config["reference_name"]
    if str(_eba.get("n", "auto")).lower() == "auto":
        if not SAMPLES:
            raise ValueError("[config] eba.n is 'auto' but no samples were found - set eba.n explicitly")
        _eba["n"] = len(SAMPLES)
        print(f"[config] eba.n: auto -> {_eba['n']} (number of species)")
    elif SAMPLES and int(_eba["n"]) != len(SAMPLES):
        print(f"[config] WARNING: eba.n is {_eba['n']} but {len(SAMPLES)} species were found "
              f"({', '.join(SAMPLES)}) - eba.n should normally equal that count (or use 'auto')")

    # eba.ebr_extension: bp added to both sides of every EBA breakpoint when
    # EBRs.txt is written (process_ebrs); 0 keeps EBA's breakpoints as they are
    try:
        _ext = int(_eba.get("ebr_extension", 0) or 0)
    except (TypeError, ValueError):
        raise ValueError(f"[config] eba.ebr_extension must be a whole number of bp (0 or more), "
                         f"not {_eba.get('ebr_extension')!r}")
    if _ext < 0:
        raise ValueError(f"[config] eba.ebr_extension must be 0 or more, not {_ext}")
    if _ext > 5000:
        print(f"[config] WARNING: eba.ebr_extension is {_ext} bp - each EBR in EBRs.txt is "
              f"{2 * _ext:,} bp wider than EBA's breakpoint; extensions above 5 kb can merge "
              f"nearby breakpoints and blur their positions", file=sys.stderr)
    _eba["ebr_extension"] = _ext

    # eba.min_probability: a breakpoint enters EBRs.txt only if the probability of
    # EBA's best lineage is at least this (process_ebrs / script5.py)
    try:
        _mp = float(_eba.get("min_probability", 0.85))
    except (TypeError, ValueError):
        raise ValueError(f"[config] eba.min_probability must be a number between 0 and 1, "
                         f"not {_eba.get('min_probability')!r}")
    if not 0 < _mp <= 1:
        raise ValueError(f"[config] eba.min_probability must be above 0 and at most 1, not {_mp}")
    if _mp < 0.7:
        print(f"[config] WARNING: eba.min_probability is {_mp} - EBRs.txt will include breakpoints "
              f"whose lineage EBA finds unlikely", file=sys.stderr)
    _eba["min_probability"] = _mp

    _valid_p = [window_tag(w).rstrip("k") for w in WINDOW_SIZES]
    if str(_eba.get("p", "auto")).lower() == "auto":
        _eba["p"] = int(_valid_p[len(_valid_p) // 2])
        print(f"[config] eba.p: auto -> {_eba['p']} (middle window size, kb)")
    elif str(_eba["p"]) not in _valid_p:
        raise ValueError(
            f"[config] eba.p is {_eba['p']} but this run's window sizes are "
            f"{', '.join(_valid_p)} (kb). eba.p must be one of them - set it to one "
            f"of those values, or to 'auto'."
        )

# ── Conditional inputs for the top-level 'all' rule ─────────────────────────
def get_conditional_inputs():
    inputs = []

    # NOTE: CHR_FASTA_DIR/.chr_fasta_done is intentionally NOT listed here.
    # It is an intermediate marker used only for rule-to-rule dependency
    # chaining (via chr_ready inputs in fasta_to_2bit / run_satsuma /
    # run_lastz).  The cleanup rule deletes the whole fasta_chr/ directory
    # (including that marker), so listing it here would cause a MissingFiles
    # error in the final 'all' rule.  The cleanup marker below already proves
    # the full preparation + consumption chain completed successfully.

    # If de-novo alignment is active, require its completion marker first
    if RUN_STAGES.get("run_satsuma_alignment", False):
        _align_out = config["satsuma_align"]["output_dir"]
        inputs.append(os.path.join(_align_out, ".satsuma_alignment_done"))

    # Synteny processing outputs (only if enabled)
    if RUN_STAGES.get("synteny_processing", True) and SAMPLES:
        inputs.extend([
            expand(
                f"{SYNTENY_RESULTS}/{{sample}}_out/{{window_size}}/st_input",
                sample=SAMPLES,
                window_size=WINDOW_SIZES
            ),
        ])

        # Add outputs for each window size dynamically
        for window_size in WINDOW_SIZES:
            inputs.extend(
                expand(
                    f"{SYNTENY_RESULTS}/synteny_results/{window_size}/{{sample}}_out/synteny_assign_done",
                    sample=SAMPLES
                )
            )

        # Add EBA format and overlap resolution output markers
        if config.get("out_final"):
            inputs.extend([
                os.path.join(SYNTENY_RESULTS, config["out_final"], ".done_marker"),
                os.path.join(SYNTENY_RESULTS, config["out_final"], ".overlap_resolve_done"),
                os.path.join(SYNTENY_RESULTS, ".concatenation_done"),
                os.path.join(SYNTENY_RESULTS, ".reformatting_done"),
                os.path.join(SYNTENY_RESULTS, ".plots_generated_done"),
                os.path.join(SYNTENY_RESULTS, ".split_by_species_done"),
                os.path.join(SYNTENY_RESULTS, ".linear_synteny_plots_done")
            ])

    # EBA analysis outputs (only if enabled)
    if RUN_STAGES.get("eba_analysis", True):
        if config.get("eba_format", {}).get("pre_EBA_dir"):
            pre_EBA_dir = os.path.join(workflow.basedir, config["eba_format"]["pre_EBA_dir"])
            inputs.extend([
                os.path.join(pre_EBA_dir, "EBA-input", ".copy_complete"),
                os.path.join(pre_EBA_dir, "EBA_WORKING/eba_complete.marker"),
                os.path.join(pre_EBA_dir, "EBA_WORKING/EBA_OUT/Merge/Result_Merge.final")
            ])

        if config.get("eba_format", {}).get("mshsbs_dir"):
            mshsbs_dir = os.path.join(workflow.basedir, config["eba_format"]["mshsbs_dir"])
            inputs.extend([
                os.path.join(mshsbs_dir, "msHSBs.txt"),
                os.path.join(mshsbs_dir, "msHSBs_done.txt"),
                os.path.join(mshsbs_dir, "msHSBs_sequences.fasta"),
                os.path.join(mshsbs_dir, "msHSBs_fasta_done.txt"),
            ])

        if config.get("eba_format", {}).get("ebrs_dir"):
            ebrs_dir = os.path.join(workflow.basedir, config["eba_format"]["ebrs_dir"])
            inputs.extend([
                os.path.join(ebrs_dir, "EBRs.txt"),
                os.path.join(ebrs_dir, "ebrs_processed.marker"),
                os.path.join(ebrs_dir, "EBRs_stats.txt"),
                os.path.join(ebrs_dir, "EBRs_stats.html"),
            ])

    # Enrichment analysis outputs (only if enabled)
    if RUN_STAGES.get("enrichment_analysis", True):
        msHSBs_dir = config["enrichment"].get("msHSBs_dir", config["eba_format"].get("mshsbs_dir", "msHSBs"))
        msHSBs_dir = os.path.join(workflow.basedir, msHSBs_dir)

        enrichment_inputs = [
            os.path.join(msHSBs_dir, "msHSBs_NCBI_genes_overlap.txt"),
            os.path.join(msHSBs_dir, "foreground.txt"),
            os.path.join(msHSBs_dir, "background.txt"),
        ]

##        if config["getenrich"]["r"] == "ko":
##            enrichment_inputs.append(os.path.join(msHSBs_dir, "3kegg_annotationTOgenes.txt"))

        if RUN_STAGES.get("eba_analysis", True) and config.get("eba_format", {}).get("ebrs_dir"):
            ebrs_dir = os.path.join(workflow.basedir, config["eba_format"]["ebrs_dir"])
            all_ebrs_dir = os.path.join(ebrs_dir, "EBRs_Enrichment_results")
            enrichment_inputs.extend([
                os.path.join(all_ebrs_dir, "EBRs_NCBI_genes_overlap.txt"),
                os.path.join(all_ebrs_dir, "foreground.txt"),
                os.path.join(all_ebrs_dir, "background.txt"),
                os.path.join(ebrs_dir, "EBRs_split_done.txt"),
                os.path.join(ebrs_dir, "EBRs_subdirs_overlap_done.txt"),
                
#                expand(
#                    os.path.join(ebrs_dir, "{lineage}_lineage", "getENRICH_done.txt"),
#                    lineage=[
#                        os.path.basename(d).replace("_lineage", "")
#                        for d in glob.glob(f"{ebrs_dir}/*_lineage")
#                    ]
#                ),
            ])

##            if config["getenrich"]["r"] == "ko":
##                enrichment_inputs.append(os.path.join(all_ebrs_dir, "3kegg_annotationTOgenes.txt"))

        inputs.extend(enrichment_inputs)

    # If de-novo LastZ alignment is active, require its completion marker
    # before chainNet_generation rules start.
    if RUN_STAGES.get("run_lastz_alignment", False):
        inputs.append(os.path.join(LASTZ_ALIGNMENTS, ".lastz_alignment_done"))

    # Alignment processing outputs (only if enabled)
    if RUN_STAGES.get("chainNet_generation", True):
        ALIGN_OUTPUT = config["chainNet"].get("output_dir", ".")
        inputs.extend([
            expand(f"{ALIGN_OUTPUT}/2bit/{{species}}.2bit", species=get_fasta_species()),
            f"{ALIGN_OUTPUT}/clean_axt.done",
            expand(f"{ALIGN_OUTPUT}/chain/{{species}}.chain", species=get_alignment_species()),
            expand(f"{ALIGN_OUTPUT}/chain/{{species}}-chainSplit", species=get_alignment_species()),
            expand(f"{ALIGN_OUTPUT}/fasize/{{species}}.size", species=get_fasta_species()),
            f"{ALIGN_OUTPUT}/chainPreNet/processing_done.txt",
            f"{ALIGN_OUTPUT}/netFiles.done",
            f"{ALIGN_OUTPUT}/netSyntenic.done",
            f"{ALIGN_OUTPUT}/data/{REFERENCE}/reorganized.done"
        ])

    # Deschrambler outputs (only if enabled)
    if RUN_STAGES.get("Ancestor_seq_reconstruction", True):
        ALIGN_OUTPUT = config["chainNet"].get("output_dir", ".")
        inputs.extend([
            f"{ALIGN_OUTPUT}/deschrambler.done"
        ])
    # HGT overlap outputs — each sub-analysis is gated on its upstream stage
    if RUN_STAGES.get("hgt_overlap_analysis", True):
        _hgt_out_dir = config.get("hgt_overlap", {}).get(
            "output_dir",
            os.path.join(config.get("base_output_dir", "outputs"), "hgt_overlap")
        )
        # msHSBs and EBRs overlaps require eba_analysis
        if RUN_STAGES.get("eba_analysis", True):
            inputs.extend([
                os.path.join(_hgt_out_dir, "hgt_overlapping_msHSBs.txt"),
                os.path.join(_hgt_out_dir, "hgt_msHSBs_overlap_summary.txt"),
                os.path.join(_hgt_out_dir, "hgt_overlapping_EBRs.txt"),
                os.path.join(_hgt_out_dir, "hgt_EBRs_overlap_summary.txt"),
            ])
        # ancestral_genes overlap requires Ancestor_seq_reconstruction (deschrambler)
        if RUN_STAGES.get("Ancestor_seq_reconstruction", True):
            inputs.extend([
                os.path.join(_hgt_out_dir, "hgt_overlapping_ancestral_genes.txt"),
                os.path.join(_hgt_out_dir, "hgt_ancestral_genes_overlap_summary.txt"),
            ])
        # Interactive HTML tree requires both eba_analysis and Ancestor_seq_reconstruction
        if RUN_STAGES.get("eba_analysis", True) and RUN_STAGES.get("Ancestor_seq_reconstruction", True):
            inputs.append(os.path.join(_hgt_out_dir, "hgt_tree.html"))


    # chr-FASTA cleanup (only when chainNet_generation is active and chr-FASTA
    # was prepared — cleanup_chr_fasta deletes fasta_chr/ after all .2bit and
    # .size files exist, so it must come after deschrambler in this list to
    # ensure Snakemake sees it as a required final target)
    if _NEEDS_CHR_FASTA and RUN_STAGES.get("chainNet_generation", False):
        ALIGN_OUTPUT = config["chainNet"].get("output_dir", ".")
        inputs.append(f"{ALIGN_OUTPUT}/.chr_fasta_cleanup_done")

    return inputs

# Helper functions for other modules
def get_fasta_species():
    """Get species list for fasta_to_2bit and fasize rules.

    When run_lastz_alignment is ON, .axt files don't exist at DAG-build time
    so globbing LASTZ_ALIGNMENTS returns [].  In that case we derive the query
    species list from the original fasta_dir (always present) using the same
    short-name convention as lastz_alignment.smk, then add the reference.

    When run_lastz_alignment is OFF, pre-computed .axt files exist and we use
    their stems as before.
    """
    if not RUN_STAGES.get("chainNet_generation", True):
        return []

    if RUN_STAGES.get("run_lastz_alignment", False):
        # Derive from original FASTA stems — .axt files don't exist yet
        _orig_dir = config.get("satsuma_align", {}).get("fasta_dir", "")
        _stems = []
        for _ext in (".fa", ".fna", ".fasta"):
            for _f in glob.glob(os.path.join(_orig_dir, f"*{_ext}")):
                _full = os.path.splitext(os.path.basename(_f))[0]
                _short = _full.split("_", 1)[-1]
                _stems.append(_short)
        return sorted(set(_stems))   # includes reference short name
    else:
        axt_files = glob.glob(f"{LASTZ_ALIGNMENTS}/*.axt")
        query_species = [
            os.path.splitext(os.path.basename(f))[0]
            for f in axt_files
            if os.path.splitext(os.path.basename(f))[0] != REFERENCE
        ]
        ref_short = REFERENCE
        return sorted(set(query_species + [ref_short]))

def get_alignment_species():
    """Get list of query species (excludes reference).

    When run_lastz_alignment is ON, derives from original fasta_dir stems
    (same logic as get_fasta_species but excludes the reference).
    When OFF, uses existing .axt file stems.
    """
    if not RUN_STAGES.get("chainNet_generation", True):
        return []

    if RUN_STAGES.get("run_lastz_alignment", False):
        _orig_dir = config.get("satsuma_align", {}).get("fasta_dir", "")
        _stems = []
        for _ext in (".fa", ".fna", ".fasta"):
            for _f in glob.glob(os.path.join(_orig_dir, f"*{_ext}")):
                _full = os.path.splitext(os.path.basename(_f))[0]
                _short = _full.split("_", 1)[-1]
                if _short != REFERENCE:
                    _stems.append(_short)
        return sorted(set(_stems))
    else:
        axt_files = glob.glob(f"{LASTZ_ALIGNMENTS}/*.axt")
        return [
            os.path.splitext(os.path.basename(f))[0]
            for f in axt_files
            if os.path.splitext(os.path.basename(f))[0] != REFERENCE
        ]

# Conditional rule function
def should_run_rule(condition_key):
    """Check if a rule should run based on configuration"""
    return RUN_STAGES.get(condition_key, True)

# ── DESCHRAMBLER block resolution ────────────────────────────────────────────
# Minimum size (bp) of the syntenic blocks DESCHRAMBLER builds the ancestor
# from. "auto" (the default) scales DESCHRAMBLER's 300 kb for mammalian
# genomes (~3 Gb) with the square root of the reference genome size and
# rounds to 1/2/3/5 steps: ~20 kb for a 14 Mb yeast, ~50 kb for 100 Mb,
# 300 kb for 3 Gb. A fixed 300 kb leaves small genomes with few or no
# conserved blocks. Results go to APCFs.<res>/ (e.g. APCFs.20K).
def _auto_deschrambler_resolution():
    ref_fa = _find_fasta(config.get("satsuma_align", {}).get("fasta_dir", ""),
                         config.get("reference_name", ""))
    if ref_fa is None:
        return 300000, "reference FASTA not found - DESCHRAMBLER's default"
    genome = os.path.getsize(ref_fa) * 60 / 61          # ~bases (60 bp lines)
    raw = 300000 * (genome / 3.0e9) ** 0.5
    steps = [m * 10 ** e for e in range(3, 6) for m in (1, 2, 3, 5)]
    res = min(steps, key=lambda v: abs(math.log(v / raw)))
    res = max(5000, min(300000, res))
    return res, f"auto, reference genome ~{genome / 1e6:.0f} Mb"

_dres = config.get("deschrambler", {}).get("resolution", "auto")
if str(_dres).strip().lower() == "auto":
    DESCHRAMBLER_RESOLUTION, _dres_why = _auto_deschrambler_resolution()
else:
    try:
        DESCHRAMBLER_RESOLUTION = int(_dres)
    except (TypeError, ValueError):
        raise ValueError(f"[config] deschrambler.resolution must be 'auto' or a number of bp "
                         f"(e.g. 50000), got '{_dres}'")
    _dres_why = "set in the config"
if DESCHRAMBLER_RESOLUTION < 1000:
    raise ValueError(f"[config] deschrambler.resolution is {DESCHRAMBLER_RESOLUTION} bp - use at least 1000")
APCF_DIR = "APCFs." + (f"{DESCHRAMBLER_RESOLUTION // 1000}K"
                       if DESCHRAMBLER_RESOLUTION % 1000 == 0 else str(DESCHRAMBLER_RESOLUTION))
if RUN_STAGES.get("Ancestor_seq_reconstruction", False):
    print(f"[config] deschrambler.resolution: {DESCHRAMBLER_RESOLUTION} bp ({_dres_why}) -> {APCF_DIR}/")
