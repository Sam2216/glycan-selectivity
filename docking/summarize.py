"""Compute paired contrasts, audit top-pose contacts, and archive run files."""

import argparse
from collections import defaultdict
import csv
import hashlib
import json
import math
from pathlib import Path
from statistics import median
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

from .run import Job

SITE = {5, 6, 7, 16, 17}
HYDROGEN_TYPES = {"H", "HD", "HS"}
NGC_SMILES = "O=C(CO)N[C@H]1[C@H]([C@H](O)[C@H](O)CO)O[C@@](O)(C(=O)[O-])C[C@@H]1O"
NGC_GLYCOLYL_O_INDEX = 4  # One-based index of the hydroxyl oxygen in O=C(CO)N.


def read_atoms(lines):
    return [
        (int(line[22:26]), line[12:16].strip(),
         tuple(float(line[i:i + 8]) for i in (30, 38, 46)), line[77:].strip())
        for line in lines if line.startswith(("ATOM  ", "HETATM"))
    ]


def read_poses(contents, path):
    scores, poses = [], []
    for block in contents.split("ENDMDL"):
        lines = block.splitlines()
        score = [float(line.split()[3]) for line in lines if line.startswith("REMARK VINA RESULT:")]
        if score:
            coords = [xyz for _, _, xyz, kind in read_atoms(lines) if kind not in HYDROGEN_TYPES]
            if not coords or len(score) != 1 or not math.isfinite(score[0]):
                raise ValueError(f"Invalid pose in {path}")
            scores.extend(score)
            poses.append(coords)
    if not poses:
        raise ValueError(f"No poses in {path}")
    return scores, poses


def glycolyl_oxygen(contents):
    top = contents.split("ENDMDL", 1)[0].splitlines()
    smiles, = [line.removeprefix("REMARK SMILES ") for line in top
               if line.startswith("REMARK SMILES ") and not line.startswith("REMARK SMILES IDX ")]
    if smiles != NGC_SMILES:
        raise ValueError("Unexpected Neu5Gc pose SMILES for atom mapping.")
    indices = [int(value) for line in top if line.startswith("REMARK SMILES IDX ")
               for value in line.split()[3:]]
    serial = dict(zip(indices[::2], indices[1::2]))[NGC_GLYCOLYL_O_INDEX]
    record, = [line for line in top if line.startswith(("ATOM  ", "HETATM"))
               and int(line[6:11]) == serial]
    _, _, position, atom_type = read_atoms([record])[0]
    if atom_type != "OA":
        raise ValueError("Expected an oxygen acceptor atom at the Neu5Gc hydroxyl.")
    return position


def pose_audit(top_pose, receptor, extra_oxygen=None):
    distances = defaultdict(list)
    res11 = []
    res11_extra = []
    for res, name, xyz, kind in receptor:
        if kind in HYDROGEN_TYPES:
            continue
        distance = min(math.dist(xyz, ligand_xyz) for ligand_xyz in top_pose)
        distances[res].append(distance)
        if res == 11 and name in {"OG", "OD1", "ND2"}:
            res11.append(distance)
            if extra_oxygen is not None:
                res11_extra.append(math.dist(xyz, extra_oxygen))
    site_hits = sorted(res for res in SITE if min(distances[res]) <= 4.0)
    return {
        "site_residues_within_4a": "|".join(map(str, site_hits)),
        "site_contact_count": len(site_hits),
        "site_min_distance_a": round(min(min(distances[res]) for res in SITE), 3),
        "res11_polar_min_distance_a": round(min(res11), 3),
        "res11_polar_to_gc_glycolyl_o_a": round(min(res11_extra), 3) if res11_extra else None,
    }


def csv_write(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def contrasts(rows):
    matrix = defaultdict(dict)
    for row in rows:
        if row["ligand"] != "FUC":
            key = row["scenario"], row["model"], row["seed"]
            entry = (row["variant"], row["ligand"])
            if entry in matrix[key]:
                raise ValueError(f"Duplicate result for {key}, {entry}.")
            matrix[key][entry] = row["best_score"]
    paired = []
    for (scenario, model, seed), scores in matrix.items():
        if len(scores) != 4:
            raise ValueError(f"Expected a complete 2×2 cell block for {scenario}, {model}, {seed}.")
        mutant = "N11S-alt" if scenario == "rotamer" else "N11S"
        wg, wa, mg, ma = (scores[key] for key in (
            ("WT", "NGC"), ("WT", "SIA"), (mutant, "NGC"), (mutant, "SIA")
        ))
        paired.append({
            "scenario": scenario, "model": int(model), "seed": seed,
            "wt_gc": wg, "wt_ac": wa, "n11s_gc": mg, "n11s_ac": ma,
            "wt_gc_preference": round(wa - wg, 3),
            "n11s_gc_preference": round(ma - mg, 3),
            "gc_improvement": round(wg - mg, 3),
            "ac_improvement": round(wa - ma, 3),
            "delta_delta": round((ma - mg) - (wa - wg), 3),
        })
    return paired


def summarize(paired):
    grouped = defaultdict(list)
    for row in paired:
        grouped[row["scenario"]].append(row)
    summaries = []
    for name, rows in grouped.items():
        by_model = defaultdict(list)
        for row in rows:
            by_model[row["model"]].append(row["delta_delta"])
        ds = [row["delta_delta"] for row in rows]
        model_medians = [median(values) for values in by_model.values()]
        summaries.append({
            "scenario": name, "models": len(by_model), "matched_runs": len(rows),
            "median_delta_delta": round(median(ds), 4),
            "min_delta_delta": min(ds), "max_delta_delta": max(ds),
            "positive_runs": sum(value > 0 for value in ds),
            "zero_runs": sum(value == 0 for value in ds),
            "negative_runs": sum(value < 0 for value in ds),
            "positive_model_medians": sum(value > 0 for value in model_medians),
            "median_wt_gc_preference": round(median(r["wt_gc_preference"] for r in rows), 4),
            "median_n11s_gc_preference": round(median(r["n11s_gc_preference"] for r in rows), 4),
            "median_gc_improvement": round(median(r["gc_improvement"] for r in rows), 4),
            "median_ac_improvement": round(median(r["ac_improvement"] for r in rows), 4),
        })
    return summaries


def archive(work, out, jobs):
    paths = [work / "design.json", *sorted((work / "prepared").iterdir())]
    for job in jobs:
        for extension in ("pdbqt", "log"):
            paths.append(work / "runs" / f"{job.name}.{extension}")
    with ZipFile(out, "w") as bundle:
        for path in paths:
            info = ZipInfo(path.relative_to(work).as_posix())
            bundle.writestr(info, path.read_bytes(), compress_type=ZIP_DEFLATED)
    return hashlib.sha256(out.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, default=Path("data/peptide-docking"))
    parser.add_argument("--out", type=Path, default=Path("results/docking"))
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    design = json.loads((args.work / "design.json").read_text())
    prepared = args.work / "prepared"
    manifest = json.loads((prepared / "inputs.json").read_text())
    jobs = [Job(**job) for job in design["jobs"]]
    rows = []
    for job in jobs:
        receptor = read_atoms((prepared / f"m{job.model}-{job.variant}.pdbqt").read_text().splitlines())
        path = args.work / "runs" / f"{job.name}.pdbqt"
        contents = path.read_text()
        scores, poses = read_poses(contents, path)
        oxygen = glycolyl_oxygen(contents) if job.ligand == "NGC" else None
        if any(len(pose) != manifest["ligands"][job.ligand]["heavy_atoms"] for pose in poses):
            raise ValueError(f"Unexpected ligand atom count for {job.name}.")
        rows.append({
            **job.__dict__, "best_score": scores[0], "saved_pose_count": len(poses),
            "pose_scores": "|".join(str(value) for value in scores),
            **pose_audit(poses[0], receptor, oxygen),
        })
    paired = contrasts(rows)
    summary = summarize(paired)
    controls = [row for row in rows if row["ligand"] == "FUC"]
    csv_write(args.out / "jobs.csv", rows)
    csv_write(args.out / "paired_contrasts.csv", paired)
    csv_write(args.out / "sensitivity.csv", summary)
    csv_write(args.out / "fucose_controls.csv", controls)
    digest = archive(args.work, args.out / "run-files.zip", jobs)
    metadata = {
        "version": design["version"], "exhaustiveness": design["exhaustiveness"],
        "modes_requested": design["modes"], "total_jobs": len(rows),
        "max_evals": design["max_evals"],
        "search_depth_max_evals": design["search_depth_max_evals"],
        "raw_archive_sha256": digest, "inputs": manifest,
    }
    (args.out / "metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
