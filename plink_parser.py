from __future__ import annotations

from collections import Counter
from pathlib import Path
from typing import Any


DEFAULT_GROUPS = ["AsyAll", "AsyUn", "AsyCer", "AsySv", "AsyCerSv"]

LOGISTIC_FILE_MAP = {
    ("crude", "ADD"): "logci",
    ("crude", "DOM"): "logdominant",
    ("crude", "REC"): "logrecessive",
    ("sex", "ADD"): "logsex",
    ("sex", "DOM"): "logdsex",
    ("sex", "REC"): "logrsex",
    ("age", "ADD"): "Age",
    ("age", "DOM"): "DAge",
    ("age", "REC"): "RAge",
}

ADJUSTMENTS = ["crude", "sex", "age"]
MODELS = ["ADD", "DOM", "REC"]
GENOTYPE_KEYS = ["minor_hom", "het", "major_hom"]
MISSING_GENOTYPES = {"", "0", "00", "0/0", "--", "NA", "N/A", "."}


def parse_group_names(raw: str | None) -> list[str]:
    if not raw:
        return DEFAULT_GROUPS.copy()

    parts = [part.strip() for part in raw.replace("\n", ",").replace(";", ",").split(",")]
    groups: list[str] = []
    seen: set[str] = set()
    for part in parts:
        if not part or part.lower() in seen:
            continue
        groups.append(part)
        seen.add(part.lower())

    return groups or DEFAULT_GROUPS.copy()


def parse_plink_directory(root: Path, group_names: list[str] | None = None) -> dict[str, Any]:
    groups = group_names or DEFAULT_GROUPS.copy()
    files = [path for path in root.rglob("*") if path.is_file()]
    warnings: list[str] = []

    table2, allele_map, snp_order = parse_table2(root, files, groups[0], warnings)
    table3 = parse_table3(root, files, groups, allele_map, snp_order, warnings)
    table4 = parse_table4(root, files, groups, allele_map, snp_order, table3, warnings)

    return {
        "metadata": {
            "groups": groups,
            "baselineGroup": groups[0],
            "snpCount": len(snp_order),
            "warnings": warnings,
        },
        "table2": table2,
        "table3": table3,
        "table4": table4,
    }


def parse_table2(
    root: Path,
    files: list[Path],
    baseline_group: str,
    warnings: list[str],
) -> tuple[dict[str, Any], dict[str, dict[str, Any]], list[str]]:
    freq_file = find_group_file(files, baseline_group, ["freq.frq", "freq"], required_extension=".frq")
    hwe_file = find_group_file(files, baseline_group, ["hardy.hwe", "hardy", "hwe"], required_extension=".hwe")

    freq_rows: dict[str, dict[str, Any]] = {}
    snp_order: list[str] = []

    if freq_file:
        header, rows = read_whitespace_table(freq_file)
        for row in rows:
            snp = value_from(row, header, ["SNP"], 1)
            if not snp:
                continue
            minor = value_from(row, header, ["A1"], 2)
            major = value_from(row, header, ["A2"], 3)
            maf = parse_float(value_from(row, header, ["MAF"], 4))
            freq_rows[snp] = {
                "snp": snp,
                "minorAllele": minor,
                "majorAllele": major,
                "maf": maf,
                "source": relative_source(root, freq_file),
            }
            snp_order.append(snp)
    else:
        warnings.append(f"Missing baseline frequency file for {baseline_group} (*.frq).")

    hwe_rows: dict[str, dict[str, Any]] = {}
    if hwe_file:
        header, rows = read_whitespace_table(hwe_file)
        for row in rows:
            test = (value_from(row, header, ["TEST"], 2) or "").upper()
            if test != "ALL":
                continue

            snp = value_from(row, header, ["SNP"], 1)
            if not snp:
                continue

            geno = value_from(row, header, ["GENO"], 5)
            counts = parse_geno_counts(geno)
            total = sum(counts)
            p_hwe = parse_float(value_from(row, header, ["P"], len(row) - 1))
            hwe_rows[snp] = {
                "counts": counts,
                "total": total,
                "p": p_hwe,
                "source": relative_source(root, hwe_file),
            }
            if snp not in freq_rows and snp not in snp_order:
                snp_order.append(snp)
    else:
        warnings.append(f"Missing baseline Hardy-Weinberg file for {baseline_group} (*.hwe).")

    allele_map: dict[str, dict[str, Any]] = {}
    rows: list[dict[str, Any]] = []
    for snp in snp_order:
        freq = freq_rows.get(snp, {})
        hwe = hwe_rows.get(snp, {})
        minor = freq.get("minorAllele") or ""
        major = freq.get("majorAllele") or ""
        allele_map[snp] = {"minor": minor, "major": major, "maf": freq.get("maf")}

        counts = hwe.get("counts") or [None, None, None]
        total = hwe.get("total") or 0

        rows.append(
            {
                "snp": snp,
                "minorAllele": minor,
                "majorAllele": major,
                "maf": metric_cell(freq.get("maf"), format_decimal(freq.get("maf")), freq.get("source")),
                "minorHom": genotype_frequency_cell(minor + minor, counts[0], total, hwe.get("source")),
                "heterozygote": genotype_frequency_cell(minor + major, counts[1], total, hwe.get("source")),
                "majorHom": genotype_frequency_cell(major + major, counts[2], total, hwe.get("source")),
                "pHwe": p_cell(hwe.get("p"), hwe.get("source")),
            }
        )

    return {
        "title": f"Table 2 - Allele and genotype frequencies ({baseline_group})",
        "rows": rows,
    }, allele_map, snp_order


def parse_table3(
    root: Path,
    files: list[Path],
    groups: list[str],
    allele_map: dict[str, dict[str, Any]],
    snp_order: list[str],
    warnings: list[str],
) -> dict[str, Any]:
    genotype_by_group: dict[str, dict[str, dict[str, Any]]] = {}
    assoc_by_group: dict[str, dict[str, dict[str, Any]]] = {}

    for group in groups:
        ped_file = find_ped_file(files, group)
        if ped_file:
            genotype_by_group[group] = parse_ped_file(root, ped_file, snp_order, allele_map, warnings)
        else:
            genotype_by_group[group] = {}
            warnings.append(f"Missing PED file for {group} (*.ped).")

        assoc_file = find_group_file(files, group, ["assoc.assoc", "assoc"], required_extension=".assoc")
        if assoc_file:
            assoc_by_group[group] = parse_assoc_file(root, assoc_file)
        else:
            assoc_by_group[group] = {}
            warnings.append(f"Missing association file for {group} (*assoc.assoc).")

    rows: list[dict[str, Any]] = []
    for snp in snp_order:
        row_groups: dict[str, Any] = {}
        alleles = allele_map.get(snp, {})
        labels = genotype_labels(alleles.get("minor", ""), alleles.get("major", ""))

        for group in groups:
            genotype_summary = genotype_by_group[group].get(snp)
            assoc = assoc_by_group[group].get(snp)
            row_groups[group] = {
                "genotypes": build_missing_genotypes(labels)
                if genotype_summary is None
                else genotype_summary["genotypes"],
                "assoc": {
                    "p": p_cell(assoc.get("p"), assoc.get("source")) if assoc else p_cell(None, None),
                    "or": metric_cell(assoc.get("or"), format_or(assoc.get("or")), assoc.get("source"))
                    if assoc
                    else metric_cell(None, "NA", None),
                },
            }

        rows.append({"snp": snp, "groups": row_groups})

    return {
        "title": "Table 3 - Pairwise genotype frequencies and association results",
        "groups": groups,
        "rows": rows,
    }


def parse_table4(
    root: Path,
    files: list[Path],
    groups: list[str],
    allele_map: dict[str, dict[str, Any]],
    snp_order: list[str],
    table3: dict[str, Any],
    warnings: list[str],
) -> dict[str, Any]:
    logistic_by_group: dict[str, dict[tuple[str, str], dict[str, dict[str, Any]]]] = {}

    for group in groups:
        logistic_by_group[group] = {}
        for adjustment in ADJUSTMENTS:
            for model in MODELS:
                suffix = LOGISTIC_FILE_MAP[(adjustment, model)]
                logistic_file = find_group_file(files, group, [suffix])
                if logistic_file:
                    logistic_by_group[group][(adjustment, model)] = parse_logistic_file(
                        root, logistic_file, model
                    )
                else:
                    logistic_by_group[group][(adjustment, model)] = {}
                    warnings.append(f"Missing logistic file for {group} {adjustment}/{model} (*{suffix}*).")

    rows: list[dict[str, Any]] = []
    for snp in snp_order:
        row_groups: dict[str, Any] = {}
        for group in groups:
            adjustment_cells: dict[str, Any] = {}
            for adjustment in ADJUSTMENTS:
                model_cells: dict[str, Any] = {}
                for model in MODELS:
                    source_cell = logistic_by_group[group][(adjustment, model)].get(snp)
                    if model == "REC" and has_zero_minor_homozygotes(table3, group, snp):
                        model_cells[model] = logistic_cell(None, None, None, None, None, status="na")
                    elif source_cell:
                        model_cells[model] = logistic_cell(
                            source_cell.get("or"),
                            source_cell.get("l95"),
                            source_cell.get("u95"),
                            source_cell.get("p"),
                            source_cell.get("source"),
                        )
                    else:
                        model_cells[model] = logistic_cell(None, None, None, None, None, status="missing")
                adjustment_cells[adjustment] = model_cells
            row_groups[group] = adjustment_cells
        rows.append({"snp": snp, "groups": row_groups})

    return {
        "title": "Table 4 - Logistic regression by model and adjustment",
        "groups": groups,
        "adjustments": ADJUSTMENTS,
        "models": MODELS,
        "rows": rows,
    }


def parse_ped_file(
    root: Path,
    path: Path,
    snp_order: list[str],
    allele_map: dict[str, dict[str, Any]],
    warnings: list[str],
) -> dict[str, dict[str, Any]]:
    tallies = {snp: Counter() for snp in snp_order}
    source = relative_source(root, path)

    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for line_number, line in enumerate(handle, 1):
            line = line.strip()
            if not line:
                continue

            columns = line.split()
            if len(columns) <= 6:
                warnings.append(f"{source}:{line_number} has no genotype columns.")
                continue

            genotypes = decode_ped_genotypes(columns[6:], len(snp_order))
            if len(genotypes) < len(snp_order):
                warnings.append(f"{source}:{line_number} has fewer genotype columns than expected.")

            for index, snp in enumerate(snp_order):
                if index >= len(genotypes):
                    continue
                category = classify_genotype(genotypes[index], allele_map.get(snp, {}))
                if category:
                    tallies[snp][category] += 1

    results: dict[str, dict[str, Any]] = {}
    for snp, counts in tallies.items():
        alleles = allele_map.get(snp, {})
        labels = genotype_labels(alleles.get("minor", ""), alleles.get("major", ""))
        total = sum(counts[key] for key in GENOTYPE_KEYS)
        results[snp] = {
            "total": total,
            "genotypes": {
                "minorHom": genotype_percent_cell(labels["minor_hom"], counts["minor_hom"], total, source),
                "heterozygote": genotype_percent_cell(labels["het"], counts["het"], total, source),
                "majorHom": genotype_percent_cell(labels["major_hom"], counts["major_hom"], total, source),
            },
        }

    return results


def parse_assoc_file(root: Path, path: Path) -> dict[str, dict[str, Any]]:
    header, rows = read_whitespace_table(path)
    source = relative_source(root, path)
    by_snp: dict[str, dict[str, Any]] = {}

    for row in rows:
        snp = value_from(row, header, ["SNP"], 1)
        if not snp:
            continue
        by_snp[snp] = {
            "p": parse_float(value_from(row, header, ["P"], len(row) - 2)),
            "or": parse_float(value_from(row, header, ["OR"], len(row) - 1)),
            "source": source,
        }

    return by_snp


def parse_logistic_file(root: Path, path: Path, expected_test: str) -> dict[str, dict[str, Any]]:
    header, rows = read_whitespace_table(path)
    source = relative_source(root, path)
    by_snp: dict[str, dict[str, Any]] = {}

    for row in rows:
        test = (value_from(row, header, ["TEST"], 4) or "").upper()
        if test != expected_test:
            continue

        snp = value_from(row, header, ["SNP"], 1)
        if not snp:
            continue

        by_snp[snp] = {
            "or": parse_float(value_from(row, header, ["OR"], None)),
            "l95": parse_float(value_from(row, header, ["L95", "L95CI", "L95.OR"], None)),
            "u95": parse_float(value_from(row, header, ["U95", "U95CI", "U95.OR"], None)),
            "p": parse_float(value_from(row, header, ["P"], len(row) - 1)),
            "source": source,
        }

    return by_snp


def read_whitespace_table(path: Path) -> tuple[list[str], list[list[str]]]:
    rows: list[list[str]] = []
    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            stripped = line.strip()
            if not stripped:
                continue
            rows.append(stripped.split())

    if not rows:
        return [], []

    return [item.upper() for item in rows[0]], rows[1:]


def value_from(row: list[str], header: list[str], names: list[str], fallback: int | None) -> str | None:
    header_index = {name: index for index, name in enumerate(header)}
    for name in names:
        index = header_index.get(name.upper())
        if index is not None and index < len(row):
            return row[index]

    if fallback is not None and 0 <= fallback < len(row):
        return row[fallback]

    return None


def parse_geno_counts(value: str | None) -> list[int]:
    if not value:
        return [0, 0, 0]

    parts = value.replace("|", "/").split("/")
    counts = []
    for part in parts[:3]:
        try:
            counts.append(int(float(part)))
        except (TypeError, ValueError):
            counts.append(0)

    while len(counts) < 3:
        counts.append(0)

    return counts


def decode_ped_genotypes(tokens: list[str], expected_snp_count: int) -> list[str]:
    if len(tokens) == expected_snp_count:
        return tokens

    if len(tokens) == expected_snp_count * 2:
        return [tokens[index] + tokens[index + 1] for index in range(0, len(tokens), 2)]

    if len(tokens) > expected_snp_count and all(len(token) <= 2 for token in tokens):
        return tokens[:expected_snp_count]

    if len(tokens) % 2 == 0:
        return [tokens[index] + tokens[index + 1] for index in range(0, len(tokens), 2)]

    return tokens


def classify_genotype(genotype: str, alleles: dict[str, Any]) -> str | None:
    clean = normalize_genotype(genotype)
    if clean in MISSING_GENOTYPES:
        return None

    minor = str(alleles.get("minor") or "").upper()
    major = str(alleles.get("major") or "").upper()

    if not minor or not major or len(clean) < 2:
        return None

    allele_a, allele_b = clean[0], clean[1]
    observed = Counter([allele_a, allele_b])

    if observed == Counter([minor, minor]):
        return "minor_hom"
    if observed == Counter([major, major]):
        return "major_hom"
    if observed == Counter([minor, major]):
        return "het"

    return None


def normalize_genotype(genotype: str | None) -> str:
    if genotype is None:
        return ""
    return genotype.replace("/", "").replace("|", "").replace(" ", "").upper()


def genotype_labels(minor: str, major: str) -> dict[str, str]:
    return {
        "minor_hom": minor + minor if minor else "minor/minor",
        "het": minor + major if minor and major else "heterozygote",
        "major_hom": major + major if major else "major/major",
    }


def build_missing_genotypes(labels: dict[str, str]) -> dict[str, dict[str, Any]]:
    return {
        "minorHom": genotype_percent_cell(labels["minor_hom"], None, 0, None),
        "heterozygote": genotype_percent_cell(labels["het"], None, 0, None),
        "majorHom": genotype_percent_cell(labels["major_hom"], None, 0, None),
    }


def genotype_frequency_cell(label: str, count: int | None, total: int, source: str | None) -> dict[str, Any]:
    value = None if count is None or total <= 0 else count / total
    return {
        "label": label,
        "count": count,
        "frequency": value,
        "display": "NA" if value is None else format_decimal(value),
        "source": source,
    }


def genotype_percent_cell(label: str, count: int | None, total: int, source: str | None) -> dict[str, Any]:
    percent = None if count is None or total <= 0 else (count / total) * 100
    return {
        "label": label,
        "count": count,
        "percent": percent,
        "display": "NA" if percent is None else f"{count} ({percent:.1f})",
        "source": source,
    }


def metric_cell(value: Any, display: str, source: str | None, sig: bool = False) -> dict[str, Any]:
    return {"value": value, "display": display, "source": source, "sig": sig}


def p_cell(value: float | None, source: str | None) -> dict[str, Any]:
    return metric_cell(value, format_p(value), source, bool(value is not None and value < 0.05))


def logistic_cell(
    odds_ratio: float | None,
    l95: float | None,
    u95: float | None,
    p_value: float | None,
    source: str | None,
    status: str = "ok",
) -> dict[str, Any]:
    if status != "ok" or odds_ratio is None:
        display = "NA"
    elif l95 is None or u95 is None:
        display = f"{format_or(odds_ratio)}; p={format_p(p_value)}"
    else:
        display = f"{format_or(odds_ratio)} ({format_or(l95)}-{format_or(u95)}); p={format_p(p_value)}"

    return {
        "or": odds_ratio,
        "l95": l95,
        "u95": u95,
        "p": p_value,
        "display": display,
        "sig": bool(p_value is not None and p_value < 0.05),
        "source": source,
        "status": status,
    }


def parse_float(value: str | None) -> float | None:
    if value is None:
        return None
    clean = str(value).strip()
    if clean.upper() in {"", "NA", "N/A", "NAN", "."}:
        return None
    try:
        return float(clean)
    except ValueError:
        return None


def format_decimal(value: float | None, places: int = 3) -> str:
    if value is None:
        return "NA"
    return f"{value:.{places}f}"


def format_or(value: float | None) -> str:
    if value is None:
        return "NA"
    if value == 0:
        return "0.00"
    if abs(value) >= 100:
        return f"{value:.2e}"
    return f"{value:.2f}"


def format_p(value: float | None) -> str:
    if value is None:
        return "NA"
    if value < 0.001:
        return f"{value:.2e}"
    return f"{value:.3f}"


def has_zero_minor_homozygotes(table3: dict[str, Any], group: str, snp: str) -> bool:
    for row in table3.get("rows", []):
        if row.get("snp") != snp:
            continue
        count = (
            row.get("groups", {})
            .get(group, {})
            .get("genotypes", {})
            .get("minorHom", {})
            .get("count")
        )
        return count == 0
    return False


def find_ped_file(files: list[Path], group: str) -> Path | None:
    group_key = compact(group)
    exact = [
        path
        for path in files
        if path.suffix.lower() == ".ped" and compact(path.stem) == group_key
    ]
    if exact:
        return sorted(exact, key=lambda item: len(str(item)))[0]

    return find_group_file(files, group, ["ped"], required_extension=".ped")


def find_group_file(
    files: list[Path],
    group: str,
    patterns: list[str],
    required_extension: str | None = None,
) -> Path | None:
    group_key = compact(group)
    pattern_keys = [compact(pattern) for pattern in patterns]
    candidates: list[tuple[int, int, Path]] = []

    for path in files:
        if required_extension and path.suffix.lower() != required_extension.lower():
            continue

        name_key = compact(path.name)
        stem_key = compact(path.stem)
        if not name_key.startswith(group_key) and not stem_key.startswith(group_key):
            continue

        remainder = name_key[len(group_key) :]
        stem_remainder = stem_key[len(group_key) :]
        for pattern_key in pattern_keys:
            if stem_remainder == pattern_key or remainder == pattern_key:
                candidates.append((0, len(name_key), path))
            elif stem_remainder.startswith(pattern_key) or remainder.startswith(pattern_key):
                candidates.append((1, len(name_key), path))

    if not candidates:
        return None

    candidates.sort(key=lambda item: (item[0], item[1], str(item[2]).lower()))
    return candidates[0][2]


def compact(value: str) -> str:
    return "".join(ch for ch in value.lower() if ch.isalnum())


def relative_source(root: Path, path: Path) -> str:
    try:
        return path.relative_to(root).as_posix()
    except ValueError:
        return path.name
