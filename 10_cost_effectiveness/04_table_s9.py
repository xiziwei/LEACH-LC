"""Build the manuscript table from archived means; do not rerun simulations.

The display CSV has exactly seven columns, following the requested Zhang-style
table. Incremental values in that table use no screening as their comparator;
guideline comparisons are exported separately. All monetary values are 2025 USD.
Run: python build_economic_table_2025.py
"""
from __future__ import annotations

import csv
import hashlib
import json
from decimal import Decimal, getcontext
from pathlib import Path

getcontext().prec = 36
D = Decimal
OUT = Path(__file__).resolve().parent
MANIFEST = OUT.parent / "calculation_manifest.json"


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def write_csv(path: Path, rows: list[dict]) -> None:
    with path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def dq(row: dict) -> Decimal:
    return D(row["delta_qaly"])


def dc(row: dict) -> Decimal:
    return D(row["delta_cost"])


def strict_dominators(row: dict, universe: list[dict]) -> list[dict]:
    return [other for other in universe
            if dq(other) >= dq(row) and dc(other) <= dc(row)
            and (dq(other) > dq(row) or dc(other) < dc(row))]


def slope(left: dict, right: dict) -> Decimal:
    return (dc(right) - dc(left)) / (dq(right) - dq(left))


def frontier(universe: list[dict]) -> list[dict]:
    # Collapse equivalent mean coordinates; prefer NoScreen as its representative.
    unique: dict[tuple, dict] = {}
    for row in universe:
        key = (dq(row), dc(row))
        if key not in unique or row["strategy_id"] == "NoScreen":
            unique[key] = row
    coordinates = sorted(unique.values(), key=lambda row: (dq(row), dc(row)))
    nondominated = [row for row in coordinates
                    if not strict_dominators(row, coordinates)]
    hull: list[dict] = []
    for row in nondominated:
        while len(hull) >= 2 and slope(hull[-2], hull[-1]) >= slope(hull[-1], row):
            hull.pop()
        hull.append(row)
    return hull


def main() -> None:
    manifest = json.loads(MANIFEST.read_text(encoding="utf-8"))
    source = Path(manifest["source_table"])
    source_frontier = source.with_name("TableS12_efficiency_frontier.csv")
    broader_source = source.parents[2] / "LEACH_Markov_20261029/04_results/stage_strategy_summary.csv"
    source_hash = sha256(source)
    assert source_hash == manifest["source_table_sha256"]
    factor = (D(str(manifest["FX2023_CNY_per_USD"]))
              * D(str(manifest["CPI2024"])) * D(str(manifest["CPI2025"]))
              / D(str(manifest["FX2025_CNY_per_USD"])))
    assert abs(factor - D(str(manifest["cost_conversion_factor"]))) < D("1e-15")
    rows = read_csv(source)
    assert len(rows) == 135
    by_id = {row["strategy_id"]: row for row in rows}
    assert len(by_id) == len(rows)
    assert {row["currency"] for row in rows} == {"2023 USD"}
    baseline = by_id["NoScreen"]
    guide = by_id["Guide_common10y_85"]
    # Paired delta fields preserve more precision than differences between rounded
    # mean-QALY fields. Verify agreement, then use those deltas for every ICER.
    cost_reconciliation = max(abs(D(row["cost_discounted"]) - D(baseline["cost_discounted"]) - dc(row)) for row in rows)
    qaly_reconciliation = max(abs(D(row["qalys_discounted"]) - D(baseline["qalys_discounted"]) - dq(row)) for row in rows)
    assert cost_reconciliation < D("1e-8")
    assert qaly_reconciliation < D("1e-12")
    hull = frontier(rows)
    expected = ["NoScreen", "LEACH_T039000", "LEACH_T023000", "LEACH_T005000",
                "LEACH_T004000", "LEACH_T003000", "LEACH_T002000", "LEACH_T001500"]
    assert [row["strategy_id"] for row in hull] == expected
    assert [row["strategy_id"] for row in read_csv(source_frontier)] == expected
    converted = [dict(row, delta_cost=str(dc(row) * factor)) for row in rows]
    assert [row["strategy_id"] for row in frontier(converted)] == expected
    frontier_icers = [slope(left, right) * factor for left, right in zip(hull, hull[1:])]
    assert all(right > left for left, right in zip(frontier_icers, frontier_icers[1:]))
    # The 135-strategy source inherited a strict-dominance label from a larger
    # catalog that included Guide_stop75. Reclassify in the actual table universe.
    assert not strict_dominators(guide, rows)
    assert guide["strategy_id"] not in expected
    assert "Guide_stop75" not in by_id
    lower, upper = by_id["LEACH_T023000"], by_id["LEACH_T005000"]
    upper_weight = (dq(guide) - dq(lower)) / (dq(upper) - dq(lower))
    mixture_delta_cost = dc(lower) + upper_weight * (dc(upper) - dc(lower))
    mixture_saving = (dc(guide) - mixture_delta_cost) * factor
    assert D(0) < upper_weight < D(1) and mixture_saving > 0

    precise, display = [], []
    for row in hull + [guide]:
        sid = row["strategy_id"]
        is_guide = sid == guide["strategy_id"]
        is_baseline = sid == "NoScreen"
        order = expected.index(sid) if sid in expected else None
        previous = hull[order - 1] if order else None
        previous_icer = slope(previous, row) * factor if previous else None
        ic_ns = dc(row) * factor
        iq_ns = dq(row)
        icer_ns = ic_ns / iq_ns if iq_ns else None
        label = "No screening" if is_baseline else "Guideline" if is_guide else f"LEACH-LC {D(row['risk_threshold5']) * 100:.2f}%"
        precise.append({
            "strategy_id": sid, "strategy": label,
            "cost_2025_usd": D(row["cost_discounted"]) * factor,
            "qalys": D(row["qalys_discounted"]),
            "incremental_cost_vs_no_screening_2025_usd": ic_ns,
            "incremental_qalys_vs_no_screening": iq_ns,
            "icer_vs_no_screening_2025_usd_per_qaly": icer_ns if icer_ns is not None else "",
            "icer_vs_previous_efficient_strategy_2025_usd_per_qaly": previous_icer if previous_icer is not None else "",
            "previous_efficient_strategy_id": previous["strategy_id"] if previous else "",
            "dominance_in_135_strategy_universe": "extended_dominated" if is_guide else "efficient_vertex",
            "risk_threshold_probability": row["risk_threshold5"] if not is_guide and not is_baseline else "",
            "primary_2xGDP_strategy": sid == "LEACH_T004000",
            "secondary_3xGDP_strategy": sid == "LEACH_T003000",
            "frontier_order": order + 1 if order is not None else "",
            "source_row_number_including_header": rows.index(row) + 2,
        })
        display.append({
            "Strategy": label,
            "Cost (US$)": f"{D(row['cost_discounted']) * factor:,.2f}",
            "QALYs": f"{D(row['qalys_discounted']):.5f}",
            "Incremental cost (US$)": f"{ic_ns:,.2f}" if not is_baseline else "—",
            "Incremental QALYs": f"{iq_ns:.5f}" if not is_baseline else "—",
            "ICER vs no screening (US$/QALY)": f"{icer_ns:,.2f}" if icer_ns is not None else "—",
            "Sequential ICER (US$/QALY)": "Extended dominance" if is_guide else f"{previous_icer:,.2f}" if previous_icer is not None else "—",
        })

    scenarios, guideline_rows = [], []
    for multiplier, expected_id in [(2, "LEACH_T004000"), (3, "LEACH_T003000")]:
        wtp = D(multiplier) * D(str(manifest["GDP2025_CNY"])) / D(str(manifest["FX2025_CNY_per_USD"]))
        nmb = lambda row: wtp * dq(row) - factor * dc(row)
        ranking = sorted(rows, key=nmb, reverse=True)
        assert ranking[0]["strategy_id"] == expected_id
        selected = ranking[0]
        delta_cost = (dc(selected) - dc(guide)) * factor
        delta_qaly = dq(selected) - dq(guide)
        guideline_rows.append({
            "gdp_multiple": multiplier, "wtp_2025_usd_per_qaly": wtp,
            "strategy_id": selected["strategy_id"], "comparator_strategy_id": guide["strategy_id"],
            "risk_threshold_probability": selected["risk_threshold5"],
            "cost_2025_usd": D(selected["cost_discounted"]) * factor,
            "qalys": selected["qalys_discounted"],
            "incremental_cost_vs_guideline_2025_usd": delta_cost,
            "incremental_qalys_vs_guideline": delta_qaly,
            "icer_vs_guideline_2025_usd_per_qaly": delta_cost / delta_qaly,
            "incremental_nmb_vs_guideline_2025_usd": wtp * delta_qaly - delta_cost,
            "eligible_n": selected["actual_baseline_eligible_n"], "cohort_n": selected["actual_cohort_n"],
            "eligible_percent": D(selected["actual_baseline_eligible_n"]) * 100 / D(selected["actual_cohort_n"]),
        })
        scenarios.append({"gdp_multiple": multiplier, "wtp_2025_usd_per_qaly": str(wtp),
                          "best_strategy_id": selected["strategy_id"],
                          "runner_up_strategy_id": ranking[1]["strategy_id"],
                          "nmb_gap_best_vs_runner_up_2025_usd": str(nmb(selected) - nmb(ranking[1]))})

    output_paths = [OUT / "table_economics_2025.csv", OUT / "table_economics_display.csv", OUT / "guideline_comparisons_2025.csv"]
    for path, records in zip(output_paths, [precise, display, guideline_rows]):
        write_csv(path, records)
    assert len(read_csv(output_paths[1])) == 9
    assert len(read_csv(output_paths[1])[0]) == 7
    broad_rows = read_csv(broader_source)
    stop75 = next(row for row in broad_rows if row["strategy_id"] == "Guide_stop75")
    assert D(stop75["cost_discounted"]) < D(guide["cost_discounted"])
    assert D(stop75["qalys_discounted"]) > D(guide["qalys_discounted"])
    assert sha256(source) == source_hash
    validation = {
        "status": "PASS", "price_year": 2025, "currency": "USD", "cohort_n": 387931,
        "source_table": str(source), "source_table_sha256": source_hash,
        "source_frontier": str(source_frontier), "source_frontier_sha256": sha256(source_frontier),
        "calculation_manifest": str(MANIFEST), "calculation_manifest_sha256": sha256(MANIFEST),
        "cost_conversion_factor": str(factor), "source_strategy_count": len(rows),
        "table_rows": 9, "display_columns": 7, "frontier_strategy_ids": expected,
        "frontier_unchanged_after_common_positive_cost_scaling": True,
        "frontier_icers_strictly_increasing": True,
        "frontier_icers_2025_usd_per_qaly": [str(value) for value in frontier_icers],
        "max_cost_delta_reconciliation_error_2023_usd": str(cost_reconciliation),
        "max_qaly_delta_reconciliation_error": str(qaly_reconciliation),
        "incremental_calculation_precision": "Use archived paired delta fields after reconciling them to displayed mean costs and QALYs.",
        "scenarios": scenarios,
        "guideline_dominance": {
            "within_current_135_strategies": "extended_dominated", "strict_dominators_in_current_universe": [],
            "inherited_source_label": guide["dominance_status"],
            "inherited_source_dominator": guide["dominated_by_strategy_id"],
            "inherited_dominator_not_in_current_universe": True,
            "mixture_lower_strategy": lower["strategy_id"], "mixture_upper_strategy": upper["strategy_id"],
            "mixture_upper_weight_for_equal_guideline_qalys": str(upper_weight),
            "mixture_saving_vs_guideline_2025_usd": str(mixture_saving),
            "broader_catalog_path": str(broader_source), "broader_catalog_sha256": sha256(broader_source),
            "broader_catalog_actual_strict_dominator": {"strategy_id": "Guide_stop75",
                "cost_2023_usd": stop75["cost_discounted"], "qalys": stop75["qalys_discounted"],
                "cost_2025_usd": str(D(stop75["cost_discounted"]) * factor)},
        },
        "notes": [
            "Main table incremental cost/QALYs and the first ICER column compare against no screening.",
            "The final ICER column compares each efficient strategy with its preceding efficient strategy; Guideline is excluded from this sequence.",
            "Guideline is extendedly dominated within the 135-strategy universe; its inherited strict label refers to an excluded stop-at-75 schedule.",
            "The 0.40% row is the primary 2xGDP strategy and the 0.30% row is the secondary 3xGDP scenario.",
            "All values are per simulated participant. Costs and QALYs retain the original 5% annual discounting.",
            "Only existing mean costs were converted; no microsimulation, bootstrap or new parameter uncertainty analysis was performed.",
        ],
        "output_sha256": {path.name: sha256(path) for path in output_paths},
        "builder": str(Path(__file__).resolve()), "builder_sha256": sha256(Path(__file__).resolve()),
    }
    (OUT / "validation.json").write_text(json.dumps(validation, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps({"status": "PASS", "table": str(output_paths[1]), "frontier": expected,
                      "guideline_dominance": "extended_dominated", "scenarios": scenarios}, indent=2))


if __name__ == "__main__":
    main()
