#!/usr/bin/env bash
# =============================================================================
# scripts/07_meta_analysis.sh  —  Step VII: MANTA meta-analysis across cohorts
# =============================================================================
# Combines the per-cohort summary files written by Step IV
# (<cohort_dir>/meta/<stratum>/<label>.mvsumstats.tsv.gz and <label>.rescor.tsv)
# for every cohort run listed in META_INPUTS, and writes one multivariate
# p-value per variant (P_manta_meta) to
#   OUTPUT_DIR/meta_analysis/<stratum>/meta_manta.tsv.gz
# then, as Step IV for a cohort: top_<N>_snps.tsv, top_<N>_snps_rsid.tsv and
# plots/{manhattan,qq,regional}_<label>.png (07b_meta_postprocess.R). An existing
# meta_manta.tsv.gz is reused, so rerunning Step VII only redoes the plots.
# Then, as Step V: GWAS Catalog lookup of the lead loci (gwas_catalog/) and MAGMA
# gene and gene-set analysis (magma/), unless META_SKIP_ENRICHMENT=true.
# Only summary files are read: no individual-level data leaves a cohort run.
# =============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "${SCRIPT_DIR}/lib/logger.sh"
source "${SCRIPT_DIR}/lib/utils.sh"

META="${OUTPUT_DIR}/${RUN_NAME}_run_metadata.txt"
if [ -f "${META}" ]; then
    while IFS='=' read -r key val; do
        [[ "${key}" =~ ^# ]] && continue; [[ -z "${key}" ]] && continue
        export "${key}=${val}"
    done < "${META}"
fi

MIN_COH="${META_MIN_COHORTS:-2}"
MIN_MAF="${META_MIN_MAF:-0.05}"   # per cohort: a cohort's estimate is used only if MAF >= this
[ -n "${META_INPUTS:-}" ] || die "Step VII: META_INPUTS is empty. List the cohort OUTPUT_DIRs, comma-separated."
IFS=',' read -ra COHORT_DIRS <<< "${META_INPUTS}"
[ "${#COHORT_DIRS[@]}" -ge 2 ] || die "Step VII: META_INPUTS lists ${#COHORT_DIRS[@]} cohort(s); at least 2 are needed."

# ── 7A. Check every cohort run: folder, Step IV export, genome build ─────────
log_section "[Step VII] Checking cohort runs"
BUILDS=()
for d in "${COHORT_DIRS[@]}"; do
    [ -d "${d}" ] || die "Step VII: cohort folder not found: ${d}"
    [ -d "${d}/meta" ] || die "Step VII: no meta/ folder in ${d}. Run that cohort's Steps III-IV with PER_TRAIT_STATS=true first."
    md=$(ls "${d}"/*_run_metadata.txt 2>/dev/null | head -1 || true)
    b=""
    [ -n "${md}" ] && b=$(grep "^GENOME_BUILD=" "${md}" | tail -1 | cut -d= -f2-)
    BUILDS+=("${b:-unknown}")
    log_info "  ${d}  (genome build: ${b:-unknown})"
done
if [ "$(printf '%s\n' "${BUILDS[@]}" | grep -v '^unknown$' | sort -u | wc -l)" -gt 1 ]; then
    die "Step VII: cohorts use different genome builds (${BUILDS[*]}). Variants are matched by CHR:POS:A1:A2, so all cohorts must be on the same build."
fi

# ── 7B. One meta-analysis per stratum present in every cohort ────────────────
read -ra STRATA_ARR <<< "${STRATA:-combined}"
N_DONE=0; DONE_STRATA=(); DONE_DIRS=(); DONE_LBLS=()
for STRATUM in "${STRATA_ARR[@]}"; do
    log_section "[Step VII] Stratum: ${STRATUM}"
    SS=(); RC=(); OK=true
    for d in "${COHORT_DIRS[@]}"; do
        s=( "${d}/meta/${STRATUM}"/*.mvsumstats.tsv.gz )
        r=( "${d}/meta/${STRATUM}"/*.rescor.tsv )
        if [ ! -f "${s[0]}" ] || [ ! -f "${r[0]}" ]; then
            log_warn "  ${d}: no Step IV export for stratum '${STRATUM}' — stratum skipped"
            OK=false; break
        fi
        if [ "${#s[@]}" -ne 1 ] || [ "${#r[@]}" -ne 1 ]; then
            die "Step VII: expected one *.mvsumstats.tsv.gz and one *.rescor.tsv in ${d}/meta/${STRATUM}"
        fi
        SS+=("${s[0]}"); RC+=("${r[0]}")
    done
    [ "${OK}" = "true" ] || continue

    OUT_DIR="${OUTPUT_DIR}/meta_analysis/${STRATUM}"
    mkdir -p "${OUT_DIR}"
    {
        echo -e "cohort_dir\tsumstats\trescor"
        for i in "${!COHORT_DIRS[@]}"; do
            echo -e "${COHORT_DIRS[$i]}\t${SS[$i]}\t${RC[$i]}"
        done
    } > "${OUT_DIR}/meta_inputs.tsv"

    mkdir -p "${OUTPUT_DIR}/logs"
    MLOG="${OUTPUT_DIR}/logs/meta_analysis_${STRATUM}.log"
    if [ -s "${OUT_DIR}/meta_manta.tsv.gz" ]; then
        # as Step IV's "already exists — skipping": delete the file to recompute
        log_info "  ${OUT_DIR}/meta_manta.tsv.gz exists — reused (delete it to recompute)"
    else
        # written under a temporary name, so a run that stops halfway is not reused
        run_cmd "  meta_manta.R on ${#SS[@]} cohorts [${STRATUM}]" \
            Rscript "${SCRIPT_DIR}/scripts/meta_manta.R" \
            --sumstats    "$(IFS=,; echo "${SS[*]}")" \
            --rescor      "$(IFS=,; echo "${RC[*]}")" \
            --min-cohorts "${MIN_COH}" \
            --min-maf     "${MIN_MAF}" \
            --out         "${OUT_DIR}/meta_manta.partial.tsv.gz" \
            2>&1 | tee -a "${MLOG}"
        mv "${OUT_DIR}/meta_manta.partial.tsv.gz" "${OUT_DIR}/meta_manta.tsv.gz"
    fi

    STRATUM_UC=$(echo "${STRATUM}" | tr 'a-z' 'A-Z')
    echo "META_RESULT_${STRATUM_UC}=${OUT_DIR}/meta_manta.tsv.gz" >> "${META}"
    log_ok "  [${STRATUM}] ${OUT_DIR}/meta_manta.tsv.gz"

    # ── 7C. Top variants, rsIDs and plots, as Step IV does for each cohort ───
    # Label from the cohort labels: meta_ALFA-AMYPAD, meta_ALFA-AMYPAD_male, ...
    LBLS=()
    for s in "${SS[@]}"; do
        l=$(basename "${s}" .mvsumstats.tsv.gz)
        [ "${STRATUM}" = "combined" ] || l="${l%_"${STRATUM}"}"
        LBLS+=("${l}")
    done
    META_LBL="${META_RUN_LABEL:-meta_$(IFS=-; echo "${LBLS[*]}")}"
    [ "${STRATUM}" = "combined" ] || META_LBL="${META_LBL}_${STRATUM}"
    run_cmd "  Top ${TOP_N_SNPS:-1000} variants, rsIDs and plots [${STRATUM}]" \
        Rscript "${SCRIPT_DIR}/scripts/07b_meta_postprocess.R" \
        --input           "${OUT_DIR}/meta_manta.tsv.gz" \
        --out-dir         "${OUT_DIR}" \
        --run-name        "${META_LBL}" \
        --dbsnp           "${DBSNP_VCF:-}" \
        --top-n           "${TOP_N_SNPS:-1000}" \
        --genome-build    "${GENOME_BUILD:-GRCh38}" \
        --gw-thresh       "${GW_THRESH:-5e-8}" \
        --sug-thresh      "${SUG_THRESH:-1e-5}" \
        --top-label-n     "${TOP_LABEL_N:-20}" \
        --regional-window "${REGIONAL_WINDOW:-2000000}" \
        2>&1 | tee -a "${MLOG}"
    for t in manhattan qq regional; do
        p="${OUT_DIR}/plots/${t}_${META_LBL}.png"
        if [ -f "${p}" ]; then log_ok "  ${t}: ${p}"; else log_warn "  ${t} plot not found — see ${MLOG}"; fi
    done
    echo "META_PLOTS_${STRATUM_UC}=${OUT_DIR}/plots" >> "${META}"
    DONE_STRATA+=("${STRATUM}"); DONE_DIRS+=("${OUT_DIR}"); DONE_LBLS+=("${META_LBL}")
    N_DONE=$((N_DONE + 1))
done

[ "${N_DONE}" -gt 0 ] || die "Step VII: no stratum could be meta-analysed (see warnings above)."
record_stat "meta_strata" "${N_DONE}"

# ── 7F. Sex-difference test: H0 beta_female = beta_male (meta_sexdiff.R) ─────
# Needs the female and male strata (SEX_STRATIFIED=true in every cohort run).
# Pools each sex's cohorts as meta_manta.R, then tests d = beta_F - beta_M with
# Cov(d) = C_F + C_M: P_manta_diff (MANTA-type, primary), P_wald_diff, and
# P_DIFF_<trait>. Writes meta_analysis/sex_difference/sexdiff.tsv.gz (genome-wide),
# sexdiff_leads.tsv (lead loci of the combined/female/male meta-analyses with
# P_manta_meta < META_SEXDIFF_LEAD_THRESH, Bonferroni over the leads), and the
# top variants + plots ranked by P_manta_diff. META_SEXDIFF=false skips it.
HAS_F=false; HAS_M=false
for s in "${DONE_STRATA[@]}"; do
    [ "${s}" = "female" ] && HAS_F=true
    [ "${s}" = "male" ]   && HAS_M=true
done
if [ "${META_SEXDIFF:-true}" != "true" ]; then
    log_info "  Sex-difference test skipped (META_SEXDIFF=false)"
elif [ "${HAS_F}" != "true" ] || [ "${HAS_M}" != "true" ]; then
    log_info "  Sex-difference test skipped: needs both female and male strata (SEX_STRATIFIED=true in every cohort)"
else
    log_section "[Step VII] Sex-difference test (female vs male)"
    SD_DIR="${OUTPUT_DIR}/meta_analysis/sex_difference"
    mkdir -p "${SD_DIR}"
    SDLOG="${OUTPUT_DIR}/logs/meta_sexdiff.log"
    # Same per-cohort files as the female and male meta-analyses (7B)
    col() { awk -F'\t' -v c="$2" 'NR>1{printf "%s%s", (n++ ? "," : ""), $c}' "$1"; }
    F_SS=$(col "${OUTPUT_DIR}/meta_analysis/female/meta_inputs.tsv" 2)
    F_RC=$(col "${OUTPUT_DIR}/meta_analysis/female/meta_inputs.tsv" 3)
    M_SS=$(col "${OUTPUT_DIR}/meta_analysis/male/meta_inputs.tsv" 2)
    M_RC=$(col "${OUTPUT_DIR}/meta_analysis/male/meta_inputs.tsv" 3)
    LEADS=()
    for s in combined female male; do
        f="${OUTPUT_DIR}/meta_analysis/${s}/top_${TOP_N_SNPS:-1000}_snps.tsv"
        [ -f "${f}" ] && LEADS+=("${f}")
    done
    if [ -s "${SD_DIR}/sexdiff.tsv.gz" ]; then
        log_info "  ${SD_DIR}/sexdiff.tsv.gz exists — reused (delete it to recompute, lead table included)"
    else
        LEAD_ARGS=()
        [ "${#LEADS[@]}" -gt 0 ] && LEAD_ARGS=(--leads "$(IFS=,; echo "${LEADS[*]}")" \
            --lead-thresh "${META_SEXDIFF_LEAD_THRESH:-${SUG_THRESH:-1e-5}}" \
            --clump-kb "${GWAS_CATALOG_CLUMP_KB:-500}" --leads-out "${SD_DIR}/sexdiff_leads.tsv")
        run_cmd "  meta_sexdiff.R [female vs male]" \
            Rscript "${SCRIPT_DIR}/scripts/meta_sexdiff.R" \
            --female-sumstats "${F_SS}" --female-rescor "${F_RC}" \
            --male-sumstats   "${M_SS}" --male-rescor   "${M_RC}" \
            --min-cohorts     "${MIN_COH}" \
            --min-maf         "${MIN_MAF}" \
            --out             "${SD_DIR}/sexdiff.partial.tsv.gz" \
            ${LEAD_ARGS[@]+"${LEAD_ARGS[@]}"} \
            2>&1 | tee -a "${SDLOG}"
        mv "${SD_DIR}/sexdiff.partial.tsv.gz" "${SD_DIR}/sexdiff.tsv.gz"
    fi
    [ -f "${SD_DIR}/sexdiff_leads.tsv" ] && echo "META_SEXDIFF_LEADS=${SD_DIR}/sexdiff_leads.tsv" >> "${META}"
    # Label: the female meta-analysis label without its _female suffix
    SD_LBL=""
    for i in "${!DONE_STRATA[@]}"; do
        [ "${DONE_STRATA[$i]}" = "female" ] && SD_LBL="${DONE_LBLS[$i]%_female}_sexdiff"
    done
    run_cmd "  Top ${TOP_N_SNPS:-1000} variants, rsIDs and plots [sex difference]" \
        Rscript "${SCRIPT_DIR}/scripts/07b_meta_postprocess.R" \
        --input           "${SD_DIR}/sexdiff.tsv.gz" \
        --out-dir         "${SD_DIR}" \
        --run-name        "${SD_LBL}" \
        --pval-col        P_manta_diff \
        --dbsnp           "${DBSNP_VCF:-}" \
        --top-n           "${TOP_N_SNPS:-1000}" \
        --genome-build    "${GENOME_BUILD:-GRCh38}" \
        --gw-thresh       "${GW_THRESH:-5e-8}" \
        --sug-thresh      "${SUG_THRESH:-1e-5}" \
        --top-label-n     "${TOP_LABEL_N:-20}" \
        --regional-window "${REGIONAL_WINDOW:-2000000}" \
        2>&1 | tee -a "${SDLOG}"
    echo "META_SEXDIFF_RESULT=${SD_DIR}/sexdiff.tsv.gz" >> "${META}"
    log_ok "  [sex difference] ${SD_DIR}/sexdiff.tsv.gz"
fi

# ── 7D–7E. Enrichment, as Step V for a cohort: GWAS Catalog + MAGMA ─────────
# META_SKIP_ENRICHMENT=true skips both. Each part is skipped with a warning when
# its reference files are not configured (GWAS_CATALOG_FILE; MAGMA_REF_DIR and
# DBSNP_FULL_VCF, the full dbSNP for genome-wide rsIDs).
if [ "${META_SKIP_ENRICHMENT:-false}" = "true" ]; then
    log_info "  Enrichment skipped (META_SKIP_ENRICHMENT=true)"
else
    log_section "[Step VII] Enrichment: GWAS Catalog + MAGMA"
    for i in "${!DONE_STRATA[@]}"; do
        s="${DONE_STRATA[$i]}"; d="${DONE_DIRS[$i]}"; l="${DONE_LBLS[$i]}"
        if [ -n "${GWAS_CATALOG_FILE:-}" ] && [ -f "${GWAS_CATALOG_FILE}" ]; then
            run_cmd "  [7D] GWAS Catalog [${s}]" \
                python3 "${SCRIPT_DIR}/scripts/05_gwas_catalog.py" \
                --top-snps   "${d}/top_${TOP_N_SNPS:-1000}_snps_rsid.tsv" \
                --catalog    "${GWAS_CATALOG_FILE}" \
                --output-dir "${d}/gwas_catalog" \
                --run-name   "${l}" \
                --stratum    "${s}" \
                --pval-col   P_manta_meta \
                --max-p      "${SUG_THRESH:-1e-5}" \
                --clump-kb   "${GWAS_CATALOG_CLUMP_KB:-500}" \
                --window-kb  "${GWAS_CATALOG_WINDOW_KB:-250}" \
                2>&1 | tee -a "${OUTPUT_DIR}/logs/meta_gwas_catalog_${s}.log"
            echo "META_GWAS_CATALOG_$(echo "${s}" | tr 'a-z' 'A-Z')=${d}/gwas_catalog/gwas_catalog_${s}.md" >> "${META}"
        else
            log_warn "  [7D] GWAS_CATALOG_FILE not set or not found — GWAS Catalog skipped"
        fi
    done

    if [ -z "${MAGMA_REF_DIR:-}" ] || [ ! -d "${MAGMA_REF_DIR}" ]; then
        log_warn "  [7E] MAGMA_REF_DIR not set or not found — MAGMA skipped"
    elif [ -z "${DBSNP_FULL_VCF:-}" ] || [ ! -f "${DBSNP_FULL_VCF}" ]; then
        log_warn "  [7E] DBSNP_FULL_VCF (full dbSNP, for genome-wide rsIDs) not set or not found — MAGMA skipped"
    else
        # Genome-wide rsIDs for all strata in one pass over dbSNP (reused if present)
        IN=(); OUT=()
        for i in "${!DONE_STRATA[@]}"; do
            f="${DONE_DIRS[$i]}/magma/meta_rsid.tsv.gz"
            [ -s "${f}" ] && continue
            IN+=("${DONE_DIRS[$i]}/meta_manta.tsv.gz"); OUT+=("${f}")
        done
        if [ "${#IN[@]}" -gt 0 ]; then
            run_cmd "  [7E] Genome-wide rsIDs from ${DBSNP_FULL_VCF}" \
                Rscript "${SCRIPT_DIR}/scripts/07c_meta_rsid.R" \
                --inputs  "$(IFS=,; echo "${IN[*]}")" \
                --outputs "$(IFS=,; echo "${OUT[*]}")" \
                --dbsnp   "${DBSNP_FULL_VCF}" \
                --threads "${SLURM_CPUS_PER_TASK:-4}" \
                2>&1 | tee -a "${OUTPUT_DIR}/logs/meta_magma_rsid.log"
        fi
        for i in "${!DONE_STRATA[@]}"; do
            s="${DONE_STRATA[$i]}"; d="${DONE_DIRS[$i]}"
            run_cmd "  [7E] MAGMA [${s}]" \
                bash "${SCRIPT_DIR}/scripts/05_magma.sh" "${s}" \
                --input    "${d}/magma/meta_rsid.tsv.gz" \
                --pval-col P_manta_meta --id-col rsID --n-col N \
                --out-dir  "${d}/magma" \
                --label    "${DONE_LBLS[$i]}" \
                2>&1 | tee -a "${OUTPUT_DIR}/logs/meta_magma_${s}.log"
            echo "META_MAGMA_DIR_$(echo "${s}" | tr 'a-z' 'A-Z')=${d}/magma" >> "${META}"
        done
    fi
fi
