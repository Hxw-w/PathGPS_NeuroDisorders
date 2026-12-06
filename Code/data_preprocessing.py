#%%
import pandas as pd
import os
import numpy as np
import re
import glob
import gzip
import hashlib
import json
import gc
from datetime import datetime, timezone

#%%
#################################################
# Audit / provenance records
#################################################
AUDIT_OUTPUT = "data_preprocessing_audit.xlsx"
input_file_records = []
conversion_records = []
run_records = [{
    "run_started_utc": datetime.now(timezone.utc).isoformat(),
    "data_root": os.path.abspath("../data"),
    "audit_output": os.path.abspath(AUDIT_OUTPUT)
}]

#%%
# -----------------------------------------
# Record the QC SNP counts in a separate sheet of the audit workbook.
# -----------------------------------------
# Stages that are recorded separately for each trait. This also lets us
# correctly migrate older QC sheets without reruning the data loading 
# and harmonization.
TRAIT_QC_STAGES = {
    "standardized_before_allele_harmonization",
    "after_allele_harmonization",
    "loaded_ready_for_downstream",
    "after_add_snp_rs",
    "after_integer_chr_filter",
    "after_genome_build_harmonization"
}

def _as_bool(value):
    """Convert Excel/Python boolean-like values to bool."""
    if pd.isna(value):
        return False
    if isinstance(value, str):
        return value.strip().lower() in {"true", "1", "yes", "y", "t"}
    return bool(value)

def _load_existing_qc_records(path=AUDIT_OUTPUT):
    """
    Load an existing qc_snp_counts sheet and keep only its latest record per key.

    Key rule:
    - trait-level QC: (stage, object_name)
    - global QC: stage only

    Older sheets are migrated using TRAIT_QC_STAGES.
    """
    # By default, read the exisiting file specified by AUDIT_OUTPUT.
    if not os.path.exists(path):
        return []
    try:
        old_qc = pd.read_excel(path, sheet_name="qc_snp_counts")
    except (ValueError, FileNotFoundError):
        return []
    if old_qc.empty:
        return []

    records = old_qc.to_dict("records")
    cleaned = []
    for rec in records:
        # Standardize missing values to None.
        stage = rec.get("stage")
        object_name = rec.get("object_name")
        stage = None if pd.isna(stage) else stage
        object_name = None if pd.isna(object_name) else object_name
        rec["stage"] = stage
        rec["object_name"] = object_name

        # Known trait stages always remain trait-level, including legacy rows
        # whose by_trait field was missing or incorrectly stored as False.
        if stage in TRAIT_QC_STAGES:
            by_trait = True
        elif "by_trait" in rec and not pd.isna(rec.get("by_trait")):
            by_trait = _as_bool(rec.get("by_trait"))
        else:
            by_trait = False
        rec["by_trait"] = by_trait

        # remove any older record with the same key (stage, object_name) or stage only
        if by_trait:
            cleaned = [old for old in cleaned
                if not (_as_bool(old.get("by_trait", False))
                    and old.get("stage") == stage
                    and old.get("object_name") == object_name)]
        else:
            cleaned = [old for old in cleaned
                if not (not _as_bool(old.get("by_trait", False))
                    and old.get("stage") == stage)]
        cleaned.append(rec)

    print(f"Loaded {len(cleaned)} existing QC records from {path}")
    return cleaned

qc_records = _load_existing_qc_records()

def _qc_table():
    """Return the current QC table in pipeline execution order."""
    table = pd.DataFrame(qc_records)
    if not table.empty:
        preferred = ["stage", "object_name", "by_trait", "rows",
            "nonmissing_snp", "unique_snp", "unique_chr",
            "n_p_columns", "mean_p_missing_fraction", "notes"]
        table = table[[c for c in preferred if c in table.columns] +
            [c for c in table.columns if c not in preferred]]
        stage_order = [
            "standardized_before_allele_harmonization",
            "after_allele_harmonization",
            "after_genome_build_harmonization",
            "loaded_ready_for_downstream",
            "after_add_snp_rs",
            "after_integer_chr_filter",
            "master_chr_bp_snp_skeleton",
            "after_merge_all_traits",
            "light_missing_split",
            "light_missing_snps_for_plink",
            "final_after_plink_pruning"
        ]
        stage_rank = {stage: i for i, stage in enumerate(stage_order)}
        table["_stage_order"] = (table["stage"].map(stage_rank).fillna(len(stage_order)))
        table = (table.sort_values(
            ["_stage_order", "stage", "by_trait", "object_name"],
                na_position="first")
                .drop(columns="_stage_order")
                .reset_index(drop=True))
    return table

def _write_qc_sheet(path=AUDIT_OUTPUT):
    """Immediately synchronize the current QC records to qc_snp_counts."""
    table = _qc_table()
    # if the file exists, replaces the qc_snp_counts sheet. All other worksheets are preserved.
    if os.path.exists(path):
        with pd.ExcelWriter(path, mode="a", engine="openpyxl",
                if_sheet_exists="replace") as writer:
            table.to_excel(writer, sheet_name="qc_snp_counts", index=False)
    # else, create a new Excel workbook containing the qc_snp_counts worksheet.
    else:
        with pd.ExcelWriter(path, engine="openpyxl") as writer:
            table.to_excel(writer, sheet_name="qc_snp_counts", index=False)

# Clean/migrate the existing QC sheet immediately so the workbook and the
# in-memory qc_records use the same latest-record rules from the start.
if os.path.exists(AUDIT_OUTPUT) and qc_records:
    _write_qc_sheet()


#%%
# -----------------------------------------
# Record provenance for input files and transformations applied to them.
# -----------------------------------------
def sha256_file(path, chunk_size=1024 * 1024):
    """Calculate SHA-256 by streaming the file; the whole file is never loaded into RAM."""
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while True:
            chunk = f.read(chunk_size)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()

def record_input_file(source_name, path, source_type, row_count=None, columns=None, notes=""):
    """Record provenance for an original input file."""
    input_file_records.append({
        "source_name": source_name,
        "source_type": source_type,
        "file_name": os.path.basename(path),
        "file_path": os.path.abspath(path),
        "file_size_bytes": os.path.getsize(path) if os.path.exists(path) else np.nan,
        "sha256": sha256_file(path) if os.path.exists(path) else None,
        "original_row_count": row_count,
        "original_columns": " | ".join(map(str, columns)) if columns is not None else None,
        "notes": notes
    })

def record_conversion(trait, step, description, rows_before=None, rows_after=None, affected_rows=None, details=None):
    """Record each transformation applied while loading/standardizing a GWAS file."""
    conversion_records.append({
        "trait": trait,
        "step": step,
        "description": description,
        "rows_before": rows_before,
        "rows_after": rows_after,
        "affected_rows": affected_rows,
        "details": json.dumps(details, default=str, sort_keys=True) if isinstance(details, (dict, list, tuple)) else details
    })


#%%

def record_qc(stage, df, object_name=None, notes="", by_trait=False, _persist=True):
    """
    Record row/SNP counts after a QC or selection stage and immediately update
    qc_snp_counts in the audit workbook.

    Overwrite rule:
    - by_trait=True: keep only the latest record for (stage, object_name)
    - by_trait=False: keep only the latest record for stage
    """
    # Protect known trait-level stages even if an older call omitted by_trait=True.
    if stage in TRAIT_QC_STAGES:
        by_trait = True

    # Initialize the QC record 
    rec = {"stage": stage, "object_name": object_name, "by_trait": by_trait,
        "rows": len(df) if hasattr(df, "__len__") else np.nan,
        "nonmissing_snp": np.nan, "unique_snp": np.nan, "unique_chr": np.nan,
        "n_p_columns": np.nan, "mean_p_missing_fraction": np.nan, "notes": notes}

    # Identify the SNP column, calculate SNP counts, unique chromosome counts, 
    # and P-value column statistics.
    if isinstance(df, pd.DataFrame):
        key_col = ("SNP" if "SNP" in df.columns
            else "SNP_rs" if "SNP_rs" in df.columns else None)
        if key_col is not None:
            rec["nonmissing_snp"] = int(df[key_col].notna().sum())
            rec["unique_snp"] = int(df[key_col].nunique(dropna=True))
        if "CHR" in df.columns:
            rec["unique_chr"] = int(df["CHR"].nunique(dropna=True))
        p_cols_local = [c for c in df.columns if str(c).startswith("P_")]
        rec["n_p_columns"] = len(p_cols_local)
        # calculate p-value missing fraction
        if p_cols_local and len(df) > 0:
            rec["mean_p_missing_fraction"] = float(
                df[p_cols_local].isna().mean().mean())

    # Replace previous QC records
    if by_trait:
        qc_records[:] = [old for old in qc_records
            if not (_as_bool(old.get("by_trait", False))
                and old.get("stage") == stage
                and old.get("object_name") == object_name)]
    else:
        qc_records[:] = [old for old in qc_records
            if not (not _as_bool(old.get("by_trait", False))
                and old.get("stage") == stage)]
    qc_records.append(rec)

    # Save immediately
    if _persist:
        _write_qc_sheet()

def record_qc_all_traits(stage, all_dfs, notes=""):
    """Record one final QC row per stage × trait, then synchronize the sheet once."""
    for trait, df in all_dfs.items():
        record_qc(stage, df, object_name=trait,
            notes=notes, by_trait=True, _persist=False)
    _write_qc_sheet()

def write_audit_report(path=AUDIT_OUTPUT):
    """Write all provenance, conversion, and QC records to one multi-sheet Excel workbook."""
    run_records[0]["run_finished_utc"] = datetime.now(timezone.utc).isoformat()
    tables = {
        "run_info": pd.DataFrame(run_records),
        "input_files": pd.DataFrame(input_file_records),
        "conversion_log": pd.DataFrame(conversion_records),
        "qc_snp_counts": _qc_table()
    }
    with pd.ExcelWriter(path) as writer:
        for sheet_name, table in tables.items():
            table.to_excel(writer, sheet_name=sheet_name, index=False)
    print(f"Audit report saved to {path}")

#%%
#################################################
# Load raw GWAS summary statistics from ../data/<TRAIT>/*.gz
#################################################
DATA_ROOT = "../data"
trait_folders = {
    "adhd2022": "ADHD2022",
    "bip2024": "BIP2024",
    "ocd2025": "OCD2025",
    "ptsd2024": "PTSD2024",
    "asd2019": "ASD2019",
    "an2019": "AN2019",
    "panic2019": "PANIC2019",
    "ocs2024": "OCS2024",
    "mdd2025": "MDD2025",
    "adrd2026": "ADRD2026",
    "ea2022": "EA2022",
    "alz2022": "ALZ2022",
    "neuro2018": "NEURO2018",
    "scz2022": "SCZ2022",
    "als2021": "ALS2021"
}

# Used only when a folder contains more than one compressed file.
file_hints = {
    "scz2022": "wave3_european_autosome",
    "bip2024": "eur_no23andme",
    "ptsd2024": "eur_ptsd_pcs_v4_aug3_2021",
    "mdd2025": "pgc-mdd2025_EHR_eur",
    "ocd2025": "daner_OCD_full_wo23andMe_190522",
    "adrd2026": "GCST90704647",
    "als2021": "GCST90027164"
}

column_order = ["CHR", "BP", "SNP", "BETA", "SE", "P"]
all_disorder_files = {}

# Genome-build harmonization. The downstream PathGPS/PLINK workflow is kept on
# GRCh37/hg19, so the two GRCh38 datasets are lifted to GRCh37 immediately
# after standardization and before allele harmonization.
TARGET_GENOME_BUILD = "GRCh37"
TRAIT_GENOME_BUILD = {name: "GRCh37" for name in trait_folders}
TRAIT_GENOME_BUILD.update({
    "alz2022": "GRCh38",
    "adrd2026": "GRCh38"
})
# Local UCSC chain file downloaded beforehand from the official hg38/liftOver directory.
# Keep the .gz file in the same working directory as this preprocessing script.
HG38_TO_HG19_CHAIN = "hg38ToHg19.over.chain.gz"

def _norm_col(x):
    return re.sub(r"[^a-z0-9]+", "", str(x).lower().lstrip("#"))

COLUMN_ALIASES = {
    "CHR": ["chr", "chrom", "chromosome", "chromosome_name", "#chrom"],
    "BP": ["bp", "pos", "position", "base_pair_location", "basepairlocation"],
    "SNP": ["snp", "rsid", "rs_id", "variant_id", "variantid", "markername", "id"],
    "BETA": ["beta", "b", "effect", "effect_size", "effectsize", "es", "log_odds", "logodds"],
    "SE": ["se", "stderr", "standard_error", "standarderror", "beta_se", "log_odds_se", "logoddsse"],
    "P": ["p", "pval", "pvalue", "p_value", "p-value"],
    "LOGP": ["lp", "mlogp", "neglog10p", "minuslog10p", "log10p", "minus_log10_p"],
    "OR": ["or", "odds_ratio", "oddsratio"],
    "A1": ["a1", "allele1", "effect_allele", "effectallele", "ea", "tested_allele", "testedallele"],
    "A2": ["a2", "allele2", "other_allele", "otherallele", "nea", "non_effect_allele", "noneffectallele"],
    "Z": ["z", "zscore", "z_score", "ez", "zstat", "z_stat"],
    "FREQ": ["freq", "freq1", "eaf", "af", "maf", "effect_allele_frequency", "effectallelefrequency", "fcon"],
    "NEFF": ["neff", "n_eff", "effectiven", "effective_sample_size", "effectivesamplesize", "ss"]
}
COLUMN_ALIASES_N = {k: [_norm_col(x) for x in v] for k, v in COLUMN_ALIASES.items()}

#%%
# -----------------------------------------
# handle GWAS summary statistics from different studies without 
# manually specifying the file format, header position, and column names for every trait.
# -----------------------------------------
def _source_col(columns, target):
    lookup = {}
    # Normalize original column names
    for col in columns:
        lookup.setdefault(_norm_col(col), col)
    # Search through known aliases
    for alias in COLUMN_ALIASES_N[target]:
        if alias in lookup:
            return lookup[alias]
    return None

# Recursively searches a folder and all its subfolders for compressed files.
# Use hint to distinguish files when multiple .gz/.bgz files are present. 
def find_sumstats_file(folder, hint=None):
    files = [f for f in glob.glob(os.path.join(folder, "**", "*"), recursive=True)
             if os.path.isfile(f) and (f.endswith(".gz") or f.endswith(".bgz"))]
    if not files:
        raise FileNotFoundError(f"No .gz/.bgz file found in {folder}")
    if hint is not None:
        hint_norm = _norm_col(hint)
        matched = [f for f in files if hint_norm in _norm_col(os.path.basename(f))]
        if len(matched) == 1:
            return matched[0]
        if len(matched) > 1:
            raise ValueError(f"Multiple files match '{hint}' in {folder}:\n{matched}")
    if len(files) == 1:
        return files[0]
    raise ValueError(f"Multiple .gz/.bgz files found in {folder}; add a file_hints entry:\n{files}")

# Detect the column delimiter, e.g. tab, comma, or whitespace.
def _split_header(line):
    line = line.rstrip("\n\r")
    if "\t" in line:
        return line.split("\t"), "\t"
    if "," in line:
        return line.split(","), ","
    return re.split(r"\s+", line.strip()), r"\s+"

# Examine up to the first 300 lines of a compressed file to 
# identify its actual column header.
def _find_header(path, max_lines=300):
    with gzip.open(path, "rt", errors="replace") as f:
        for i in range(max_lines):
            line = f.readline()
            if not line:
                break
            line = line.rstrip("\n\r")
            # Ignore empty lines
            if not line.strip():
                continue
            # IMPORTANT:
            # ## lines are metadata/pre-header, NOT the column header
            if line.startswith("##"):
                continue
            # Remove only the optional single # marking the true header
            header_line = line[1:] if line.startswith("#") else line

            # Detect the separator, extract the column names, 
            # and normalize them for matching against known aliases.
            tokens, sep = _split_header(header_line)
            tokens = [str(x).strip() for x in tokens]
            norms = {_norm_col(x) for x in tokens}

            # Check for the presence of required columns. 
            # Either (CHR and BP) or (SNP and one of BETA/OR/SE/P/LOGP/Z) must be present.
            has_chr = any(x in norms for x in COLUMN_ALIASES_N["CHR"])
            has_bp = any(x in norms for x in COLUMN_ALIASES_N["BP"])
            has_snp = any(x in norms for x in COLUMN_ALIASES_N["SNP"])
            has_stat = any(x in norms
                for key in ["BETA", "OR", "SE", "P", "LOGP", "Z"]
                for x in COLUMN_ALIASES_N[key])
            if (has_chr and has_bp) or (has_snp and has_stat):
                return i, sep, tokens
    raise ValueError(f"Could not identify data header in {path}")

# Convert GWAS-VCF into ordinary summary statistics
def _expand_vcf_format(df, trait):
    # If there is no FORMAT column, assume this is an ordinary summary statistics file
    if "FORMAT" not in df.columns:
        return df
    fixed = {"chrom", "pos", "id", "ref", "alt", "qual", "filter", "info", "format"}
    # Exclude standard VCF columns and all recognized GWAS statistical columns
    # to idedentify the first sample column
    sample_cols = [c for c in df.columns if _norm_col(c) not in fixed and
                   all(_norm_col(c) not in COLUMN_ALIASES_N[k] for k in COLUMN_ALIASES_N)]
    if not sample_cols:
        return df
    sample_col = sample_cols[0]
    # Identify the statistics to extract
    wanted = {"ES", "SE", "LP", "AF", "SS", "EZ", "NEFF", "PVAL", "BETA", "OR"}
    # The FORMAT column specifies the meaning and order of the values in the sample column.
    # Separate and expand them into single columns
    fmt_series = df["FORMAT"].astype("string")
    expanded_fields = set()
    for fmt in fmt_series.dropna().unique():
        keys = str(fmt).split(":")
        positions = {key.upper(): i for i, key in enumerate(keys) if key.upper() in wanted}
        if not positions:
            continue
        mask = fmt_series.eq(fmt)
        parts = df.loc[mask, sample_col].astype("string").str.split(":", expand=True)
        for key, pos in positions.items():
            if pos < parts.shape[1]:
                if key not in df.columns:
                    df[key] = pd.NA
                df.loc[mask, key] = parts.iloc[:, pos].to_numpy()
                expanded_fields.add(key)
        del parts
    # Extract RSID values embedded within the INFO column.
    # replace only missing or invalid values in the ID column.
    if "INFO" in df.columns:
        rsid = df["INFO"].astype("string").str.extract(r"(?:^|;)RSID=([^;]+)", expand=False)
        if "ID" not in df.columns:
            df["ID"] = rsid
        else:
            id_s = df["ID"].astype("string")
            bad = id_s.isna() | id_s.isin([".", "NA", "nan"])
            df.loc[bad, "ID"] = rsid.loc[bad]
    # Define effect and non-effect alleles, ALT = A1/effect allele, REF = A2/non-effect allele
    # we will do harmonization later
    # We verified that among all the GWAS-VCF files we have, 
    # ALT is always the effect allele and REF is always the non-effect allele.
    if "ALT" in df.columns and "REF" in df.columns:
        df["_VCF_A1"] = df["ALT"]
        df["_VCF_A2"] = df["REF"]
    record_conversion(trait, "expand_gwas_vcf", "Expanded GWAS-VCF FORMAT/sample fields; ALT treated as effect allele and REF as non-effect allele.",
                      len(df), len(df), details={"sample_column": sample_col, "expanded_fields": sorted(expanded_fields)})
    return df

#%% 
# -----------------------------------------
# Read summary statistics from a gzipped file, and standardize them
# -----------------------------------------
def read_sumstats_gz(path, trait):
    # Identify the header
    header_idx, sep, header_cols = _find_header(path)
    # Normalize names detected from the real header
    header_cols = [str(c).lstrip("#").strip() for c in header_cols]
    header_norms = [_norm_col(c) for c in header_cols]
    # Detect full GWAS-VCF style file
    is_vcf = ("format" in header_norms and "ref" in header_norms
        and "alt" in header_norms)
    wanted_norms = (set().union(*COLUMN_ALIASES_N.values())
        | {"ref", "alt", "info", "format", "qual", "filter"})

    # If VCF FORMAT exists, preserve sample columns after FORMAT
    sample_cols = []
    if is_vcf:
        fmt_i = header_norms.index("format")
        sample_cols = header_cols[fmt_i + 1:]
    # Determine columns by position
    usecol_idx = []
    for i, col in enumerate(header_cols):
        norm = _norm_col(col)
        if norm in wanted_norms or col in sample_cols:
            usecol_idx.append(i)
    if not usecol_idx:
        raise ValueError(f"{trait}: no usable columns identified.\n"
            f"Detected header:\n{header_cols}")

    # Diagnostic only: duplication
    duplicate_header_names = sorted({c for c in header_cols if header_cols.count(c) > 1})
    print(f"{trait}: detected header line {header_idx}, "
        f"separator={repr(sep)}, "
        f"{len(header_cols)} raw columns, "
        f"reading {len(usecol_idx)} columns.")
    if duplicate_header_names:
        print(f"{trait}: warning - duplicate source header names detected: "
            f"{duplicate_header_names}")

    # ---------------------------------------------------------
    # Let pandas read the actual header.
    #
    # header_idx is zero-based.
    # skiprows=header_idx skips the metadata lines but leaves
    # the detected header as the first line presented to pandas.
    # This avoids passing duplicate names= to pandas.
    # ---------------------------------------------------------
    read_kwargs = dict(filepath_or_buffer=path, sep=sep,
        compression="gzip", skiprows=header_idx,
        header=0, usecols=usecol_idx, index_col=False)
    try:
        df = pd.read_csv(**read_kwargs, engine="c", low_memory=True)
    except (IndexError, ValueError, pd.errors.ParserError) as e:
        print(f"{trait}: C parser failed with "
            f"{type(e).__name__}: {e}")
        print(f"{trait}: retrying with Python parser...")
        df = pd.read_csv(**read_kwargs, engine="python")

    # Clean optional leading # from #CHROM
    df.columns = [str(c).lstrip("#").strip() for c in df.columns]
    print(f"{trait}: loaded columns: {list(df.columns)}")
    if is_vcf:
        df = _expand_vcf_format(df, trait)
    return df

def standardize_sumstats(raw, trait):
    '''standardize all summary statistics columns to 8 columns: 
    CHR, BP, SNP, BETA, SE, P, LOGP, OR.'''
    df = raw.copy()

    rename_dict = {}

    for target in [
        "CHR", "BP", "SNP", "BETA", "SE", "P",
        "LOGP", "OR", "A1", "A2", "Z", "FREQ", "NEFF"
    ]:
        source = _source_col(df.columns, target)

        if source is not None and source not in rename_dict:
            rename_dict[source] = target

    df = df.rename(columns=rename_dict)

    # Direct VCF-like allele columns
    # ALT = A1/effect allele, REF = A2/non-effect allele
    if "A1" not in df.columns and "ALT" in df.columns:
        df["A1"] = df["ALT"]
        record_conversion(trait, "alt_to_effect_allele",
            "Mapped ALT to A1/effect allele.", len(df), len(df),
            affected_rows=int(df["A1"].notna().sum()))

    if "A2" not in df.columns and "REF" in df.columns:
        df["A2"] = df["REF"]
        record_conversion(trait, "ref_to_other_allele",
            "Mapped REF to A2/non-effect allele.", len(df), len(df),
            affected_rows=int(df["A2"].notna().sum()))

    # VCF allele definitions extracted from FORMAT-style files
    if "A1" not in df.columns and "_VCF_A1" in df.columns:
        df["A1"] = df["_VCF_A1"]

    if "A2" not in df.columns and "_VCF_A2" in df.columns:
        df["A2"] = df["_VCF_A2"]

    # Convert -log10(P) -> P
    if "P" not in df.columns and "LOGP" in df.columns:
        logp = pd.to_numeric(df["LOGP"], errors="coerce")
        df["P"] = np.power(10.0, -logp)

    # Convert OR -> BETA
    if "BETA" not in df.columns and "OR" in df.columns:
        odds_ratio = pd.to_numeric(df["OR"], errors="coerce")
        df["BETA"] = np.log(odds_ratio.where(odds_ratio > 0))

    if trait == "ptsd2024":
        if "BETA" not in df.columns and {"Z", "SE"}.issubset(df.columns):
            z = pd.to_numeric(df["Z"], errors="coerce")
            se = pd.to_numeric(df["SE"], errors="coerce")
            df["BETA"] = z * se
            record_conversion(trait, "z_se_to_beta", "Calculated BETA = Z * SE.", len(df), len(df), affected_rows=int((z.notna() & se.notna()).sum()))
        if "SE" not in df.columns and {"Z", "FREQ", "NEFF"}.issubset(df.columns):
            z = pd.to_numeric(df["Z"], errors="coerce")
            freq = pd.to_numeric(df["FREQ"], errors="coerce")
            neff = pd.to_numeric(df["NEFF"], errors="coerce")
            valid = np.isfinite(neff) & neff.gt(0) & np.isfinite(freq) & freq.gt(0) & freq.lt(1)
            df["SE"] = np.nan
            df.loc[valid, "SE"] = 1 / np.sqrt(neff.loc[valid] * 2 * freq.loc[valid] * (1 - freq.loc[valid]))
            record_conversion(trait, "freq_neff_to_se", "Calculated SE = 1/sqrt(NEFF*2*FREQ*(1-FREQ)).", len(df), len(df), affected_rows=int(valid.sum()))
            if "BETA" not in df.columns:
                df["BETA"] = z * df["SE"]
                record_conversion(trait, "z_se_to_beta", "Calculated BETA = Z * SE after deriving SE.", len(df), len(df), affected_rows=int((z.notna() & df["SE"].notna()).sum()))

    # -------------------------------------------------
    # NEURO2018:
    # Public neuroticism meta-analysis provides Z and P
    # but does not provide BETA/SE.
    #
    # README states that BETA/SE cannot be reconstructed
    # exactly because the required meta-analysis MAF is
    # unavailable.
    #
    # To preserve the signed association statistic, represent
    # the effect on the Z scale:
    #     BETA = Z
    #     SE   = 1
    # Hence BETA / SE = Z exactly.
    # -------------------------------------------------
    if trait == "neuro2018":
        # Prefer explicit rsID for downstream SNP matching
        if "RSID" in raw.columns:
            rsid = raw["RSID"].astype("string")
            rs_fraction = rsid.str.match(r"^rs\d+", na=False).mean()
            if rs_fraction > 0.5:
                df["SNP"] = rsid
                record_conversion(trait, "rsid_to_snp",
                    "Used RSID as the canonical downstream SNP identifier.",
                    len(df), len(df), affected_rows=int(rsid.notna().sum()),
                    details={"fraction_starting_with_rs": float(rs_fraction)})
        if "BETA" not in df.columns and "Z" in df.columns:
            df["BETA"] = pd.to_numeric(df["Z"], errors="coerce")
            record_conversion(trait,
                "z_to_standardized_beta",
                "Original neuroticism meta-analysis does not provide BETA. "
                "Set BETA=Z as a standardized effect representation; this "
                "is not the original GWAS beta.",
                len(df), len(df), affected_rows=int(df["BETA"].notna().sum()),
                details={"formula": "BETA = Z",
                    "reason": ("Original BETA cannot be reconstructed because "
                        "meta-analysis MAF is unavailable.")})

        if "SE" not in df.columns and "Z" in df.columns:
            df["SE"] = 1.0
            record_conversion(trait, "unit_se_for_z_scale",
                "Original neuroticism meta-analysis does not provide SE. "
                "Set SE=1 so that BETA/SE equals the original Z statistic.",
                len(df), len(df), affected_rows=len(df),
                details={"formula": "SE = 1", "identity": "BETA / SE = Z"})

    if "SE" not in df.columns and {"BETA", "Z"}.issubset(df.columns):
        beta = pd.to_numeric(df["BETA"], errors="coerce")
        z = pd.to_numeric(df["Z"], errors="coerce")
        valid = np.isfinite(beta) & np.isfinite(z) & z.ne(0) & (np.sign(beta) == np.sign(z))
        df["SE"] = np.nan
        df.loc[valid, "SE"] = beta.loc[valid] / z.loc[valid]
        record_conversion(trait, "beta_z_to_se", "Calculated SE = abs(BETA/Z) where SE was unavailable.", len(df), len(df), affected_rows=int(valid.sum()))

    # e.g. SNP: 2:654321:C:T -> CHR=2, BP=654321, A2=C, A1=T
    if ("CHR" not in df.columns or "BP" not in df.columns) and "SNP" in df.columns:
        parts = df["SNP"].astype("string").str.split(":", n=3, expand=True)
        if parts.shape[1] >= 2:
            if "CHR" not in df.columns:
                df["CHR"] = parts[0]
            if "BP" not in df.columns:
                df["BP"] = parts[1]
            record_conversion(trait, "parse_variant_id", "Parsed CHR/BP from a CHR:BP:... variant identifier.", len(df), len(df), affected_rows=len(df))

    required = ["CHR", "BP", "BETA", "SE", "P", "A1", "A2"]
    missing = [col for col in required if col not in df.columns]
    if missing:
        raise ValueError(f"{trait}: could not identify required columns {missing}. Raw columns are:\n{list(raw.columns)}")

    # Standardize CHR valus to numeric, e.g. chr1 -> 1, chrX -> 23, chrY -> 24, chrXY -> 25, chrM/chrMT -> 26
    chr_before = df["CHR"].copy()
    chr_values = (df["CHR"].astype("string").str.replace(r"^chr", "", case=False, regex=True)
                  .replace({"X": "23", "Y": "24", "XY": "25", "MT": "26", "M": "26"}))
    df["CHR"] = pd.to_numeric(chr_values, errors="coerce")
    df["BP"] = pd.to_numeric(df["BP"], errors="coerce")
    record_conversion(trait, "normalize_coordinates", "Normalized CHR labels and converted CHR/BP to numeric coordinates.", len(df), len(df),
                      affected_rows=int((chr_before.astype("string") != chr_values).sum()))

    # Converts statistical values from strings into numeric types.
    for col in ["BETA", "SE"]:
        df[col] = pd.to_numeric(df[col], errors="coerce")
    df["P"] = pd.to_numeric(df["P"].astype("string").str.replace("<", "", regex=False), errors="coerce")
    record_conversion(trait, "numeric_summary_stats", "Converted BETA, SE and P to numeric values.", len(df), len(df))

    df["A1"] = df["A1"].astype("string").str.upper().str.strip()
    df["A2"] = df["A2"].astype("string").str.upper().str.strip()
    record_conversion(trait, "normalize_alleles", "Upper-cased and trimmed A1/A2 allele strings.", len(df), len(df))

    if "SNP" not in df.columns:
        df["SNP"] = pd.NA
    df["SNP"] = df["SNP"].astype("string").replace({".": pd.NA, "NA": pd.NA, "nan": pd.NA})

    # Remove rows with missing CHR or BP coordinates
    rows_before = len(df)
    df = df[df["CHR"].notna() & df["BP"].notna()].copy()
    df["CHR"] = df["CHR"].astype(int)
    df["BP"] = df["BP"].astype(int)
    record_conversion(trait, "drop_missing_coordinates", "Dropped rows lacking usable CHR or BP coordinates.", rows_before, len(df), affected_rows=rows_before-len(df))

    # Remove rows with missing SNPs according to: CHR:BP:A2:A1
    missing_snp = df["SNP"].isna()
    n_missing_snp = int(missing_snp.sum())
    df.loc[missing_snp, "SNP"] = (df.loc[missing_snp, "CHR"].astype(str) + ":" +
                                     df.loc[missing_snp, "BP"].astype(str) + ":" +
                                     df.loc[missing_snp, "A2"].astype(str) + ":" +
                                     df.loc[missing_snp, "A1"].astype(str))
    if n_missing_snp:
        record_conversion(trait, "construct_variant_id", "Constructed CHR:BP:A2:A1 identifier where rsID/SNP was unavailable.", len(df), len(df), affected_rows=n_missing_snp)

    df = df[["CHR", "BP", "SNP", "BETA", "SE", "P", "A1", "A2"]]
    record_qc("standardized_before_allele_harmonization", df, object_name=trait, by_trait=True)
    return df

#%%
#################################################
# Genome-build harmonization: GRCh38 -> GRCh37
#################################################
_BUILD_COMPLEMENT = str.maketrans("ACGT", "TGCA")

def _ensure_hg38_to_hg19_chain():
    """Use the locally downloaded UCSC hg38->hg19 chain file."""
    if not os.path.exists(HG38_TO_HG19_CHAIN):
        raise FileNotFoundError(
            f"Local liftOver chain file not found: {os.path.abspath(HG38_TO_HG19_CHAIN)}\n"
            "Download hg38ToHg19.over.chain.gz first and place it in the current "
            "working directory, or update HG38_TO_HG19_CHAIN to its local path."
        )

    # Record the local reference file once in the provenance table.
    if not any(r.get("source_name") == "hg38ToHg19_chain" for r in input_file_records):
        record_input_file(
            "hg38ToHg19_chain", HG38_TO_HG19_CHAIN,
            "UCSC genome-build conversion chain",
            notes=("Locally downloaded UCSC hg38ToHg19 liftOver chain used to convert "
                   "GRCh38 coordinates to the GRCh37/hg19 coordinate system.")
        )
    return HG38_TO_HG19_CHAIN


def _reverse_complement_allele(series):
    """Reverse-complement A/C/G/T allele strings; other symbols are left for later QC."""
    return series.astype("string").str.upper().str.translate(_BUILD_COMPLEMENT).str[::-1]


def harmonize_genome_build(df, trait):
    """
    Put every trait on TARGET_GENOME_BUILD before allele harmonization.

    GRCh37 traits pass through unchanged. GRCh38 traits (currently ALZ2022 and
    ADRD2026) are lifted to GRCh37/hg19 with the UCSC hg38ToHg19 chain.
    Only unique one-to-one point mappings are retained. If a mapping lands on
    the reverse strand, A1/A2 are reverse-complemented but are NOT swapped, so
    BETA keeps the same effect-allele interpretation. Non-rs variant IDs are
    rebuilt after coordinate conversion so they use target-build positions.
    """
    source_build = TRAIT_GENOME_BUILD.get(trait, TARGET_GENOME_BUILD)
    out = df.copy()
    rows_before = len(out)

    if source_build == TARGET_GENOME_BUILD:
        record_conversion(
            trait, "genome_build_harmonization",
            f"No coordinate liftOver required; source and target are both {TARGET_GENOME_BUILD}.",
            rows_before, rows_before, affected_rows=0,
            details={"source_build": source_build, "target_build": TARGET_GENOME_BUILD}
        )
        record_qc("after_genome_build_harmonization", out,
                  object_name=trait, by_trait=True)
        return out

    if not (source_build == "GRCh38" and TARGET_GENOME_BUILD == "GRCh37"):
        raise ValueError(
            f"{trait}: unsupported genome-build conversion "
            f"{source_build} -> {TARGET_GENOME_BUILD}."
        )

    chain_path = _ensure_hg38_to_hg19_chain()
    try:
        from liftover import ChainFile
    except ImportError as e:
        raise ImportError(
            "GRCh38 -> GRCh37 harmonization requires the 'liftover' package. "
            "Install it once with: pip install liftover"
        ) from e

    # one_based=True keeps GWAS BP coordinates in their usual 1-based system.
    converter = ChainFile(chain_path, one_based=True)

    n = len(out)
    new_chr = np.full(n, -1, dtype=np.int32)
    new_bp = np.full(n, -1, dtype=np.int64)
    lift_strand = np.full(n, "?", dtype="<U1")
    status = np.full(n, "unmapped", dtype="<U12") # mapped, unmapped, or multimap

    chrs = out["CHR"].to_numpy()
    bps = out["BP"].to_numpy()

    print(f"{trait}: lifting {n:,} coordinates from GRCh38 to GRCh37 ...")
    for i, (chrom, bp) in enumerate(zip(chrs, bps)):
        if (i + 1) % 500000 == 0:
            print(f"{trait}: lifted {i + 1:,}/{n:,} coordinates")

        try:
            chrom_i = int(chrom)
            bp_i = int(bp)
        except (TypeError, ValueError):
            continue

        # Autosomes/X/Y are represented in the chain as chrN. ChainFile versions
        # differ in whether they also accept bare chromosome numbers, so try chrN
        # first and then the bare form as a compatibility fallback.
        chrom_label = "chrX" if chrom_i == 23 else "chrY" if chrom_i == 24 else f"chr{chrom_i}"
        try:
            hits = converter.convert_coordinate(chrom_label, bp_i)
        except Exception:
            hits = []
        if not hits:
            try:
                hits = converter.convert_coordinate(str(chrom_i), bp_i)
            except Exception:
                hits = []
        if not hits:
            continue

        # Multiple mappings are deliberately removed instead of choosing one
        # arbitrarily; unique mapping is required for cross-trait SNP alignment.
        if len(hits) != 1:
            status[i] = "multimap"
            continue

        hit = hits[0]
        target_chrom, target_bp = hit[0], hit[1]
        strand = hit[2] if len(hit) >= 3 else "+"

        target_chrom = str(target_chrom).replace("chr", "")
        target_chrom = {"X": "23", "Y": "24"}.get(target_chrom, target_chrom)
        try:
            target_chrom = int(target_chrom)
            target_bp = int(target_bp)
        except (TypeError, ValueError):
            continue

        new_chr[i] = target_chrom
        new_bp[i] = target_bp
        lift_strand[i] = strand
        status[i] = "mapped"

    mapped = status == "mapped"
    multimap = status == "multimap"
    reverse = mapped & (lift_strand == "-")
    chromosome_changed = mapped & (new_chr != chrs.astype(np.int64, copy=False))

    # Keep only uniquely mapped variants.
    out = out.loc[mapped].copy()
    out["CHR"] = new_chr[mapped].astype(int)
    out["BP"] = new_bp[mapped].astype(int)

    # Reverse-strand mapping changes allele strings to the target assembly's
    # forward orientation. It does not exchange effect/non-effect alleles.
    reverse_kept = lift_strand[mapped] == "-"
    if reverse_kept.any():
        idx = out.index[reverse_kept]
        out.loc[idx, "A1"] = _reverse_complement_allele(out.loc[idx, "A1"])
        out.loc[idx, "A2"] = _reverse_complement_allele(out.loc[idx, "A2"])

    # Any non-rs identifier containing source-build coordinates must be rebuilt
    # after liftOver so the identifier is consistent with GRCh37.
    is_rs = out["SNP"].astype("string").str.match(r"^rs\d+(?:_|$)", na=False)
    rebuild = ~is_rs
    if rebuild.any():
        out.loc[rebuild, "SNP"] = (
            out.loc[rebuild, "CHR"].astype(str) + ":" +
            out.loc[rebuild, "BP"].astype(str) + ":" +
            out.loc[rebuild, "A2"].astype(str) + ":" +
            out.loc[rebuild, "A1"].astype(str)
        )

    record_conversion(
        trait, "genome_build_harmonization",
        "Lifted GRCh38 coordinates to GRCh37/hg19 using the UCSC hg38ToHg19 chain; "
        "dropped unmapped/multi-mapped positions; reverse-complemented A1/A2 for "
        "reverse-strand mappings; rebuilt non-rs coordinate-based variant IDs.",
        rows_before, len(out), affected_rows=int(mapped.sum()),
        details={
            "source_build": source_build,
            "target_build": TARGET_GENOME_BUILD,
            "chain_file": os.path.abspath(chain_path),
            "chain_sha256": sha256_file(chain_path),
            "mapped_unique": int(mapped.sum()),
            "unmapped": int((status == "unmapped").sum()),
            "multi_mapped_dropped": int(multimap.sum()),
            "reverse_strand": int(reverse.sum()),
            "chromosome_changed": int(chromosome_changed.sum()),
            "non_rs_ids_rebuilt": int(rebuild.sum())
        }
    )
    record_qc("after_genome_build_harmonization", out,
              object_name=trait, by_trait=True)
    print(
        f"{trait}: liftOver kept {len(out):,}/{rows_before:,}; "
        f"unmapped={(status == 'unmapped').sum():,}, "
        f"multi-mapped={multimap.sum():,}, reverse-strand={reverse.sum():,}."
    )
    return out


#%%
#################################################
# Allele harmonization
#################################################
_COMPLEMENT = str.maketrans("ACGT", "TGCA")

def harmonize_alleles(df, trait, drop_palindromic=True):
    """Canonicalize allele orientation across traits; A1 is the effect allele, and BETA is sign-flipped when A1/A2 are swapped."""
    out = df.copy()
    rows_before = len(out)
    a1 = out["A1"].astype("string").str.upper().str.strip()
    a2 = out["A2"].astype("string").str.upper().str.strip()
    valid = a1.str.fullmatch(r"[ACGT]+", na=False) & a2.str.fullmatch(r"[ACGT]+", na=False) & (a1 != a2)
    # remove palindromic SNPs (A/T or C/G) if requested
    palindromic = (((a1 == "A") & (a2 == "T")) | ((a1 == "T") & (a2 == "A")) |
                   ((a1 == "C") & (a2 == "G")) | ((a1 == "G") & (a2 == "C")))
    n_invalid = int((~valid).sum())
    n_palindromic = int((palindromic & valid).sum())
    keep = valid & (~palindromic if drop_palindromic else True)
    # create reverse-complement alleles for comparison
    out = out.loc[keep].copy()
    a1 = a1.loc[keep]
    a2 = a2.loc[keep]
    rc1 = a1.str.translate(_COMPLEMENT).str[::-1]
    rc2 = a2.str.translate(_COMPLEMENT).str[::-1]
    # Use alphabetical convention, establishes a deterministic representation 
    # that is independent of the input DNA strand for unambiguous variants.
    swap_original = a1 > a2
    low_original = a1.where(~swap_original, a2)
    high_original = a2.where(~swap_original, a1)
    swap_rc = rc1 > rc2
    low_rc = rc1.where(~swap_rc, rc2)
    high_rc = rc2.where(~swap_rc, rc1)
    use_rc = (low_rc + "|" + high_rc) < (low_original + "|" + high_original)
    # If the complement is used, don't flip BETA because the effect allele is still A1, just on the opposite strand.
    # If the original alleles are swapped, flip BETA to maintain the effect allele interpretation.
    flip_beta = swap_original.where(~use_rc, swap_rc).fillna(False) 
    out["A1"] = low_original.where(~use_rc, low_rc)
    out["A2"] = high_original.where(~use_rc, high_rc)
    out.loc[flip_beta, "BETA"] = -out.loc[flip_beta, "BETA"]
    record_conversion(trait, "allele_harmonization",
                      "Canonicalized allele pair across forward/reverse-complement representations; flipped BETA when effect/non-effect alleles were swapped; dropped ambiguous palindromic SNPs and invalid allele rows.",
                      rows_before, len(out), affected_rows=int(flip_beta.sum()),
                      details={"beta_flips": int(flip_beta.sum()), "dropped_palindromic": n_palindromic if drop_palindromic else 0,
                               "dropped_invalid_or_missing_alleles": n_invalid, "drop_palindromic": drop_palindromic})
    record_qc("after_allele_harmonization", out, object_name=trait, by_trait=True)
    return out

#%%
# Load, standardize, harmonize genome build, and harmonize alleles for each trait
for df_name, folder_name in trait_folders.items():
    folder = os.path.join(DATA_ROOT, folder_name)
    file = find_sumstats_file(folder, file_hints.get(df_name))
    print(f"\nLoading {df_name}: {file}")
    raw_df = read_sumstats_gz(file, df_name)
    record_input_file(df_name, file, "GWAS summary statistics", row_count=len(raw_df), columns=list(raw_df.columns))
    record_conversion(df_name, "load_raw_file", "Loaded the original compressed GWAS summary-statistics file.", len(raw_df), len(raw_df),
                      details={"path": os.path.abspath(file), "columns": list(raw_df.columns)})
    df = standardize_sumstats(raw_df, df_name)
    del raw_df
    gc.collect()
    df = harmonize_genome_build(df, df_name)
    df = harmonize_alleles(df, df_name, drop_palindromic=True)
    rows_before = len(df)
    df = df[column_order].copy()
    record_conversion(df_name, "final_loading_schema", "Removed temporary allele/QC columns after harmonization and retained CHR, BP, SNP, BETA, SE, P for the unchanged downstream pipeline.",
                      rows_before, len(df), details={"columns": column_order})
    record_qc("loaded_ready_for_downstream", df, object_name=df_name, by_trait=True)
    all_disorder_files[df_name] = df
    print(f"Final shape of {df_name}: {df.shape}")
    print(f"First 5 rows of {df_name}:")
    print(df.head(), "\n")

#%%
# Save the dictionary all_disorder_files to a file
import pickle
with open("all_disorders.pkl", "wb") as f:
    pickle.dump(all_disorder_files, f)       

#%%
import pickle
with open("all_disorders.pkl", "rb") as f:
    all_disorder_files = pickle.load(f)

#%%
import re

#%%
def clean_snp(snp):
    """Extract rs number as string if SNP starts with 'rs', else None."""
    if isinstance(snp, str) and snp.startswith("rs"):
        # Get digits after 'rs', stop at first '_' to avoid artificially added suffixes
        match = re.match(r"rs(\d+)", snp)
        if match:
            return match.group(1)
    return None

def add_snp_rs(df):
    """Add rs number to a separate column SNP_rs."""
    df["SNP_rs"] = df["SNP"].apply(clean_snp) if "SNP" in df.columns else None 
    return df

#%%
all_disorder_files = {name: add_snp_rs(df) for name, df in all_disorder_files.items()}
record_qc_all_traits("after_add_snp_rs", all_disorder_files)

#%%
# for all traits, remove CHR that is not int
for name, df in all_disorder_files.items():
    all_disorder_files[name] = df[df["CHR"].apply(lambda x: isinstance(x, int))]
record_qc_all_traits("after_integer_chr_filter", all_disorder_files)


#%%
# Find all unique CHR+BP+SNP combinations across all dataframes
def find_unique_chr_bp_snp(all_dfs):
    unique_chr_bp_snp = set()
    for df in all_dfs.values():
        if "CHR" in df.columns and "BP" in df.columns and "SNP_rs" in df.columns:
            unique_chr_bp_snp.update(zip(df["CHR"], df["BP"], df["SNP_rs"]))
    return unique_chr_bp_snp
chr_bp_snp_set = find_unique_chr_bp_snp(all_disorder_files)
# Print number of unique CHR+BP+SNP combinations
print(f"Number of unique CHR+BP+SNP combinations across all disorders: {len(chr_bp_snp_set)}")

#%%
# Make a dataframe with Sorted (CHR, BP, SNP) Skeleton
# drop chr 23 (X) and 24 (Y)
chr_bp_snp_set = {(chr_, bp, snp) for chr_, bp, snp in chr_bp_snp_set if chr_ != 23 and chr_ != 24}
# make sure all values in CHR are integers and BP are integers
chr_bp_snp_set = {(int(chr_), int(bp), snp) for chr_, bp, snp in chr_bp_snp_set if isinstance(chr_, (int, str)) and isinstance(bp, (int, str))} 

# Convert the set to a list for sorting
chr_bp_snp_list = list(chr_bp_snp_set)

# Sort by CHR (int), then BP (int)
chr_bp_snp_list.sort(key=lambda x: (int(x[0]), int(x[1])))

# Make initial DataFrame with SNP_rs
merged_df_snp = pd.DataFrame(chr_bp_snp_list, columns=["CHR", "BP", "SNP_rs"])
record_qc("master_chr_bp_snp_skeleton", merged_df_snp, object_name="merged_df_snp", notes="Union of unique CHR+BP+SNP_rs combinations across all traits.")

#%%
# print all unique 'chr' values in merged_df_snp
print(f"Unique CHR values in merged_df_snp: {merged_df_snp['CHR'].unique()}")

#%%
# Iteratively Add Columns for Each Dataset
for df_name, df in all_disorder_files.items():
    
    # 1. Prepare current df: SNP_rs and no SNP_rs subsets
    df_rs = df[df["SNP_rs"].notna()].copy()
    df_rs["SNP_rs"] = df_rs["SNP_rs"].astype(int)
    cols_to_use_rs = ['CHR', 'BP', 'SNP_rs']
    for col in ['BETA', 'SE', 'P']:
        if col in df.columns:
            cols_to_use_rs.append(col)
    rename_dict = {c: f"{c}_{df_name}" for c in ['BETA', 'SE', 'P'] if c in df.columns}
    df_rs = df_rs[cols_to_use_rs].rename(columns=rename_dict)

    df_no_rs = df[df["SNP_rs"].isna()].copy()
    cols_to_use_no_rs = ['CHR', 'BP']
    for col in ['BETA', 'SE', 'P']:
        if col in df.columns:
            cols_to_use_no_rs.append(col)
    df_no_rs = df_no_rs[cols_to_use_no_rs].rename(columns=rename_dict)
    
    # 2. Split skeleton master: with and without SNP_rs
    merged_df_snp_rs = merged_df_snp[merged_df_snp["SNP_rs"].notna()].copy()
    merged_df_snp_rs["SNP_rs"] = merged_df_snp_rs["SNP_rs"].astype(int)
    merged_df_snp_no_rs = merged_df_snp[merged_df_snp["SNP_rs"].isna()].copy()

    # 3. Merge each part
    if not merged_df_snp_rs.empty and not df_rs.empty:
        merged_df_snp_rs = pd.merge(
            merged_df_snp_rs, df_rs,
            how='left', on=['CHR', 'BP', 'SNP_rs']
        )
    if not merged_df_snp_no_rs.empty and not df_no_rs.empty:
        merged_df_snp_no_rs = pd.merge(
            merged_df_snp_no_rs, df_no_rs,
            how='left', on=['CHR', 'BP']
        )

    # 4. Concat both result parts (order is preserved, if index is not changed)
    merged_df_snp = pd.concat([merged_df_snp_rs, merged_df_snp_no_rs], ignore_index=True)

    print(f"Added columns for {df_name}, current shape: {merged_df_snp.shape}")

#%%
# Add SNP column before SNP_rs
def add_snp_column(df):
    # Create SNP column from SNP_rs
    df["SNP"] = df["SNP_rs"].apply(lambda x: f"rs{x}" if pd.notna(x) else None)
    # Remove the .0 from the end of SNP values
    df["SNP"] = df["SNP"].astype(str).str.replace(".0", "", regex=False)
    # Reorder columns to have SNP before SNP_rs
    cols = list(df.columns)
    if "SNP" in cols and "SNP_rs" in cols:
        snp_index = cols.index("SNP")
        snp_rs_index = cols.index("SNP_rs")
        if snp_index > snp_rs_index:
            # Move SNP before SNP_rs
            cols.insert(snp_rs_index, cols.pop(snp_index))
    df = df[cols]
    return df
merged_df_snp = add_snp_column(merged_df_snp)
record_qc("after_merge_all_traits", merged_df_snp, object_name="merged_df_snp")

#%%
# save to parquet
merged_df_snp.to_parquet("merged_data.parquet", index=False)

#%%
# Load merged_df_snp from parquet
merged_df_snp = pd.read_parquet("merged_data.parquet")

#%%
# visualize p-value distribution for each trait in merged_df_snp
import matplotlib.pyplot as plt
import seaborn as sns

sns.set(style="whitegrid")

# Create a figure with subplots
fig, axes = plt.subplots(nrows=3, ncols=5, figsize=(15, 9))
axes = axes.flatten()

p_cols = [col for col in merged_df_snp.columns if col.startswith("P_")]
# remane the columns to remove the prefix "P_" and last 4 digits for better visualization
p_cols_renamed = [col.replace("P_", "") for col in p_cols]
p_cols_renamed = [col[:-4] for col in p_cols_renamed]
# rename ea to edu for better visualization
p_cols_renamed = [col.replace("ea", "edu") for col in p_cols_renamed]
# uppercase trait names
p_cols_renamed = [col.upper() for col in p_cols_renamed]
# Plot the p-value distribution for each trait
for i, col in enumerate(p_cols_renamed):
    sns.histplot(merged_df_snp[p_cols[i]], kde=True, ax=axes[i])
    axes[i].set_title(f'{col} Distribution')
    axes[i].set_xlabel('P-value')
    axes[i].set_ylabel('Frequency')

plt.tight_layout()
plt.show()

#%%
# copy merged_df_snp to selected_df for further filtering
selected_df = merged_df_snp.copy()
# Separate rows with less missing P_ and larger missing P_ columns (set as an adjustable threshold in the package)
selected_p_cols = [col for col in selected_df.columns if col.startswith("P_")]
selected_beta_cols = [col.replace("P_", "BETA_") for col in selected_p_cols]
selected_se_cols = [col.replace("P_", "SE_") for col in selected_p_cols]
selected_cols = ["CHR", "BP", "SNP"] + selected_p_cols + selected_beta_cols + selected_se_cols

#%%
# Filter rows with all P columns present (no missing values)
selected_df_light_missing = selected_df[selected_df[selected_p_cols].isna().sum(axis=1) < 1].copy()
record_qc("light_missing_split", selected_df_light_missing, object_name="selected_df_light_missing", notes="Rows with no missing P_ values (all traits present).")

#%%
# Print unique CHR values in selected_df_light_missing
unique_chr_light_missing = selected_df_light_missing["CHR"].unique()
print(f"Unique CHR values in selected_df_light_missing: {unique_chr_light_missing}")


#%%
# Set the get snp process into a function, so that every time we need to put SNPs into PLINK, we can just call this function
def get_snps(df):
    """Extract SNP column from the DataFrame and clean it."""
    snps = df[["SNP"]].copy()
    # remove na values and header rows
    snps = snps[snps["SNP"].notna() & (snps["SNP"] != "SNP")]
    # reset index
    snps.reset_index(drop=True, inplace=True)
    return snps

#%%
# get snp from selected_df_light_missing
mysnps_light_missing = get_snps(selected_df_light_missing)
record_qc("light_missing_snps_for_plink", mysnps_light_missing, object_name="mysnps_light_missing")

# save mysnps_light_missing to txt files, the file will be used for PLINK to pruned and get independent SNPs
mysnps_light_missing.to_csv("mysnps_light_missing.txt", index=False, header=False)

#%%
# In command line, run PLINK to prune SNPs based on mysnps_light_missing.txt
# PLINK v1.9.0-rc3 64-bit (23 Sep 2026)
# plink --bfile data_maf0.01_rs_ref --extract mysnps_light_missing.txt --make-bed --out overlap_light_snps
# plink --bfile overlap_light_snps --indep-pairwise 1000kb 5 0.05 --out pruned_snps_light_missing

#%%
# Load pruned SNPs
pruned_light_missing = set(x.strip() for x in open("data_maf0.01_rs_ref/pruned_snps_light_missing.prune.in"))
# Convert pruned from set to list
pruned_light_list = list(pruned_light_missing)
# Filter selected_df_light_missing using pruned list
pruned_light_missing_df = selected_df_light_missing[selected_df_light_missing["SNP"].isin(pruned_light_list)].copy()
record_qc("final_after_plink_pruning", pruned_light_missing_df, object_name="pruned_light_missing_df", notes="Filtered selected_df_light_missing to SNPs retained in pruned_snps_light_missing.prune.in.")

#%%
dup_rows = pruned_light_missing_df[pruned_light_missing_df["SNP"].duplicated(keep=False)]
distinct_rows = dup_rows.drop_duplicates()
conflicting_snps = distinct_rows[
    distinct_rows["SNP"].duplicated(keep=False)
]["SNP"].nunique()
print("Duplicated SNPs with conflicting records:", conflicting_snps)
assert conflicting_snps == 0, (
    "Conflicting SNP records require further inspection."
)

#%%
# check duplication of SNPs in pruned_light_missing_df
dup_snps = pruned_light_missing_df["SNP"].duplicated().sum()
if dup_snps > 0:
    print(f"Warning: {dup_snps} duplicated SNPs found in pruned_light_missing_df. Dropping duplicates.")
    pruned_light_missing_df = pruned_light_missing_df.drop_duplicates(subset=["SNP"])
    record_qc("after_dropping_duplicates", pruned_light_missing_df, object_name="pruned_light_missing_df", notes="Dropped duplicated SNPs after PLINK pruning.")

#%%
# Apply the function to pruned_imputed_df
final_df = pruned_light_missing_df

# print the number of records under each unique CHR value in final_df
print("Number of records under each unique CHR value in final_df:")
print(final_df['CHR'].value_counts())
# print percentage of NaN values in each column after filtering
print("NaN percentage in each traits after filtering:")
print((final_df[selected_p_cols].isna().sum() / len(final_df)) * 100)


#%%
# Save final_df to parquet
final_df.to_parquet("final_data.parquet", index=False)


#%%
#################################################
# Write complete preprocessing audit workbook
#################################################
write_audit_report(AUDIT_OUTPUT)


# %%
