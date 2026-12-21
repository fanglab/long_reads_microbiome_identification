#!/usr/bin/env bash
###############################################################################
# check_env.sh
#
# Preflight for the long_reads_microbiome_identification pipeline.
#
# Verifies that every database, reference, and tool the pipeline needs is
# actually READABLE BY YOU before any job is submitted. Run this first on a new
# account: a missing permission surfaces here in seconds instead of as a failed
# LSF job an hour into the queue.
#
# Usage:
#   bash check_env.sh [-c config.yaml] [run_dir]
#
#   -c FILE   your site config (a filled-in snakemake/config.template.yaml).
#             Database paths are read from it; a PIPELINE_* environment
#             variable, if set, wins -- the same order the pipeline uses.
#   run_dir   optional; if given, also checks that you can write there and that
#             it contains per-sample subdirs of the form <sample>/<sample>.bam
#
# Exit status: 0 = all good, 1 = at least one blocking problem.
###############################################################################
set -uo pipefail

PASS=0; FAIL=0; WARN=0
ok()   { printf '  \033[32m[ OK ]\033[0m %s\n' "$*"; PASS=$((PASS+1)); }
bad()  { printf '  \033[31m[FAIL]\033[0m %s\n' "$*"; FAIL=$((FAIL+1)); }
warn() { printf '  \033[33m[WARN]\033[0m %s\n' "$*"; WARN=$((WARN+1)); }
hdr()  { printf '\n\033[1m%s\033[0m\n' "$*"; }

# --- arguments ---------------------------------------------------------------
CONFIG=""
if [[ "${1:-}" == "-c" || "${1:-}" == "--config" ]]; then
    CONFIG="${2:?-c needs a config file}"; shift 2
fi

# Read a top-level `key: "value"` from the config file (simple YAML only).
cfg() {
    [[ -n "$CONFIG" && -r "$CONFIG" ]] || return 0
    sed -n "s/^$1:[[:space:]]*\"\{0,1\}\([^\"#]*\)\"\{0,1\}.*/\1/p" "$CONFIG" | head -1 | sed 's/[[:space:]]*$//'
}
# Environment variable wins, else the config value (same order as the pipeline).
setting() { local v="${!1:-}"; [[ -n "$v" ]] && echo "$v" || cfg "$2"; }

ENV_BIN="${PIPELINE_ENV_BIN:-}"
TOOLS_DIR="${PIPELINE_TOOLS:-}"

hdr "Identity"
echo "  user   : $(id -un)  (uid $(id -u))"
echo "  groups : $(id -Gn)"
if [[ -n "$CONFIG" ]]; then
    [[ -r "$CONFIG" ]] && ok "config: $CONFIG" || bad "config not readable: $CONFIG"
else
    warn "no -c config given — database paths come only from PIPELINE_* variables"
fi

hdr "Tool locations"
for pair in "PIPELINE_ENV_BIN:$ENV_BIN" "PIPELINE_TOOLS:$TOOLS_DIR"; do
    name="${pair%%:*}"; dir="${pair#*:}"
    if [[ -z "$dir" ]]; then echo "  $name not set — using PATH as is"
    elif [[ -r "$dir" && -x "$dir" ]]; then ok "$name readable: $dir"
    else bad "$name NOT readable: $dir"; fi
done

# ORDER MATTERS: load modules FIRST, then prepend our PATH. `module load
# anaconda3` pulls in miniforge3, which prepends its own bin and would otherwise
# shadow myenv's python 3.7 with python 3.13 (and lose pandas 1.3.5).
# This mirrors the ordering in snakefile shell.prefix and run_snakemake.sh.
module load anaconda3 seqkit >/dev/null 2>&1 || warn "'module load anaconda3 seqkit' failed"
[[ -n "$TOOLS_DIR" ]] && PATH="$TOOLS_DIR:$PATH"
[[ -n "$ENV_BIN"   ]] && PATH="$ENV_BIN:$PATH"
export PATH

# Resolve the remaining tools through the SAME helper the pipeline uses, with
# the same module names. Loading them here by hand would make this preflight
# more capable than the pipeline and hide a missing load_tool call -- which is
# exactly how an unguarded `ml blast/2.13.0+` in megablast.sh went unnoticed.
source "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/lib/hpc_modules.sh"
load_tool samtools samtools/1.21
load_tool minimap2 minimap2
load_tool blastn   blast/2.13.0+
load_tool seqkit   seqkit

hdr "Tools on PATH"
check_tool() {  # name, version-cmd, expected-substring (optional)
    local name="$1" vcmd="$2" want="${3:-}"
    local path; path="$(command -v "$name" 2>/dev/null)"
    if [[ -z "$path" ]]; then bad "$name: NOT FOUND"; return; fi
    local ver; ver="$(eval "$vcmd" 2>&1 | head -1 | tr -d '\r')"
    if [[ -n "$want" && "$ver" != *"$want"* ]]; then
        warn "$name: $ver  (expected to contain '$want')  [$path]"
    else
        ok "$name: ${ver:-present}  [$path]"
    fi
}
check_tool krakenuniq "krakenuniq --version" "1.0.4"
check_tool taxonkit   "taxonkit version"     "0.14.1"
check_tool python     "python --version"     "3.7"
check_tool samtools   "samtools --version"
check_tool minimap2   "minimap2 --version"
check_tool blastn     "blastn -version"
check_tool seqkit     "seqkit version"
check_tool snakemake  "snakemake --version"

if command -v python >/dev/null 2>&1; then
    pv="$(python -c 'import pandas; print(pandas.__version__)' 2>/dev/null)"
    if [[ -z "$pv" ]]; then bad "pandas: not importable"
    elif [[ "$pv" == 1.3.5 ]]; then ok "pandas: $pv"
    else warn "pandas: $pv — published results used 1.3.5; 2.x changes groupby/median behaviour"
    fi
fi

hdr "Databases and references"
check_path() {  # label, path, [one expected file inside]
    local label="$1" p="$2" probe="${3:-}"
    if [[ ! -e "$p" ]]; then bad "$label: does not exist ($p)"; return; fi
    if [[ ! -r "$p" ]]; then bad "$label: EXISTS BUT NOT READABLE ($p)"; return; fi
    if [[ -n "$probe" && ! -r "$p/$probe" ]]; then bad "$label: missing/unreadable $probe in $p"; return; fi
    ok "$label ($(du -sh "$p" 2>/dev/null | cut -f1))"
}
check_db() {   # label, env-var, config-key
    local label="$1" var="$2" key="$3"
    local p; p="$(setting "$var" "$key")"
    if [[ -z "$p" ]]; then bad "$label: not set (\$$var or '$key' in the config)"; return; fi
    if [[ ! -e "$p" ]]; then bad "$label: does not exist ($p)"; return; fi
    if [[ ! -r "$p" ]]; then bad "$label: EXISTS BUT NOT READABLE ($p)"; return; fi
    ok "$label ($(du -sh "$p" 2>/dev/null | cut -f1))  $p"
}

check_db "kraken MicrobialDB" PIPELINE_KRAKEN_DB       kraken_db
check_db "kraken suppl VF DB" PIPELINE_KRAKEN_DB_SUPPL kraken_db_suppl
check_db "host .mmi (T2T)"    PIPELINE_T2T_REF         t2t_ref

TAXDUMP="$(setting PIPELINE_TAXONKIT_DB taxonkit_data_dir)"
if [[ -z "$TAXDUMP" ]]; then
    bad "taxdump: not set (\$PIPELINE_TAXONKIT_DB or 'taxonkit_data_dir' in the config)"
else
    for f in nodes.dmp names.dmp merged.dmp delnodes.dmp; do
        [[ -r "$TAXDUMP/$f" ]] && ok "taxdump/$f" || bad "taxdump/$f unreadable (dir: $TAXDUMP)"
    done
fi

# blastdb is a prefix (…/nt), not a path that exists.
BLASTDB="$(setting PIPELINE_BLASTDB blastdb)"
if [[ -z "$BLASTDB" ]]; then
    bad "BLAST nt: not set (\$PIPELINE_BLASTDB or 'blastdb' in the config)"
elif [[ -r "$(dirname "$BLASTDB")" ]] && compgen -G "$BLASTDB.*" >/dev/null; then
    ok "BLAST nt ($(ls "$BLASTDB".*.nin 2>/dev/null | wc -l) volumes)"
    if command -v blastdbcmd >/dev/null 2>&1; then
        if blastdbcmd -db "$BLASTDB" -info >/dev/null 2>&1; then ok "BLAST nt opens cleanly"
        else bad "BLAST nt present but blastdbcmd cannot open it"; fi
    fi
else
    bad "BLAST nt unreadable: $BLASTDB"
fi

hdr "LSF"
if command -v bsub >/dev/null 2>&1; then
    ok "bsub present"
    ACC="${LSF_ACCOUNT:-}"
    if [[ -n "$ACC" ]]; then echo "  LSF_ACCOUNT=$ACC"
    else warn "LSF_ACCOUNT not set: if your site requires an account, set it or pass -A"
    fi
else
    echo "  bsub not found — fine for --local runs or another scheduler"
fi

hdr "Scratch"
SCRATCH="${TMPDIR:-/tmp}"
if [[ -d "$SCRATCH" && -w "$SCRATCH" ]]; then ok "scratch writable: $SCRATCH"
else warn "scratch missing or not writable: $SCRATCH (set TMPDIR)"; fi

if [[ $# -ge 1 ]]; then
    hdr "Run directory: $1"
    if [[ ! -d "$1" ]]; then bad "not a directory"
    elif [[ ! -w "$1" ]]; then bad "not writable by you"
    else
        ok "exists and is writable"
        n=$(find "$1" -mindepth 2 -maxdepth 2 -name '*.bam' 2>/dev/null | wc -l)
        [[ "$n" -gt 0 ]] && ok "found $n sample BAM(s) as <sample>/<sample>.bam" \
                         || warn "no <sample>/<sample>.bam found — nothing to run"
    fi
fi

hdr "Summary"
printf '  passed %d   warnings %d   failures %d\n' "$PASS" "$WARN" "$FAIL"
if [[ "$FAIL" -gt 0 ]]; then
    printf '\n\033[31mNOT ready to run.\033[0m Fix the [FAIL] items above.\n'
    exit 1
fi
printf '\n\033[32mReady to run.\033[0m Next: bash snakemake/run_snakemake.sh <run_dir> -n\n'
