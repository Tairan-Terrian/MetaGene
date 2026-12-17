"""Descriptive single-KO oxaliplatin screen evidence from GSE294894."""
from pathlib import Path

import numpy as np
import pandas as pd


SCREENS = {
    "RKO": ("rko", {"rko": "OXAL"}),
    "SW620": ("sw", {"sw038": "OXAL038", "sw050": "OXAL050"}),
}
CONTROL = "Non-Targeting"


def _contrast(table, index, name, numerator, denominator, cfg):
    """Center guide ratios against eligible controls before summarizing genes."""
    baseline = denominator == "T0"
    keep = table.T0.ge(cfg["min_control_count"])
    if not baseline:
        keep &= table.T20.ge(cfg["min_control_count"])
    data = table.loc[keep]
    ratios = np.log2((data[numerator] + 1.0) / (data[denominator] + 1.0))
    control = data.Gene.eq(CONTROL)
    if not control.any():
        raise ValueError(f"{name}: no eligible non-targeting controls")
    selected = ~control & data.Gene.isin(index)
    centered = ratios.loc[selected] - ratios.loc[control].median()
    labels = data.loc[selected, "Gene"]
    groups = centered.groupby(labels)
    result = pd.DataFrame(index=index)
    result["lfc"] = groups.median()
    result["n"] = groups.size().reindex(index, fill_value=0)
    result["depleted_fraction"] = centered.lt(0).groupby(labels).mean()
    result["enriched_fraction"] = centered.gt(0).groupby(labels).mean()

    sufficient = result.n.ge(cfg["min_guides"])
    if baseline:
        result["status"] = np.select(
            [~sufficient, result.lfc.le(cfg["baseline_floor"])],
            ["incomplete", "baseline_depleted"], default="pass")
    else:
        depleted = (result.lfc.le(-cfg["drug_lfc"]) &
                    result.depleted_fraction.ge(cfg["guide_fraction"]))
        enriched = (result.lfc.ge(cfg["drug_lfc"]) &
                    result.enriched_fraction.ge(cfg["guide_fraction"]))
        result["status"] = np.select(
            [~sufficient, depleted, enriched],
            ["incomplete", "depleted", "enriched"], default="inconclusive")
    return result.add_prefix(name + "_")


def drug_screens(inputs, genes, cfg):
    """Return one row per requested gene, preserving missing genes and input order.

    Individual drug calls describe guide depletion or enrichment relative to T20.
    Only the summary applies the drug-free T20/T0 exclusion. The SW620 conditions
    share their control and are not treated as independent replicates. There is
    no double-KO measurement, calibrated probability or inferential p-value.
    """
    index = pd.Index(list(genes), name="gene").drop_duplicates()
    blocks, baselines, treatments = [], [], []
    for cell, (prefix, drugs) in SCREENS.items():
        path = Path(inputs) / f"GSE294894_{cell}_oxaliplatin_KO.count.txt.gz"
        counts = ["T0", "T20", *drugs.values()]
        table = pd.read_csv(path, sep="\t", usecols=["sgRNA", "Gene", *counts],
                            keep_default_na=False)
        if not table.sgRNA.is_unique or table.sgRNA.eq("").any():
            raise ValueError(f"{cell}: missing or duplicate sgRNA identifier")
        values = table[counts].to_numpy(dtype=float)
        if not np.isfinite(values).all() or (values < 0).any() or (values % 1 != 0).any():
            raise ValueError(f"{cell}: expected finite nonnegative integer read counts")
        table = table.loc[table.Gene.isin(index) | table.Gene.eq(CONTROL)]
        base = prefix + "_baseline"
        blocks.append(_contrast(table, index, base, "T20", "T0", cfg))
        baselines.append(base + "_status")
        for name, column in drugs.items():
            blocks.append(_contrast(table, index, name, column, "T20", cfg))
            treatments.append(name + "_status")

    output = pd.concat(blocks, axis=1)
    baseline_fail = output[baselines].eq("baseline_depleted").any(axis=1)
    incomplete = output[baselines + treatments].eq("incomplete").any(axis=1)
    depleted = output[treatments].eq("depleted")
    enriched = output[treatments].eq("enriched")
    output["screen_status"] = np.select(
        [baseline_fail, incomplete, depleted.all(axis=1), enriched.all(axis=1),
         depleted.any(axis=1) & enriched.any(axis=1)],
        ["baseline_depleted", "incomplete", "depleted", "enriched", "discordant"],
        default="inconclusive")
    return output
