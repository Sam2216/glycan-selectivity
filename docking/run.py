"""Execute paired docking in AutoDock Vina 1.2.7 and preserve raw poses."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
import itertools
import json
from pathlib import Path
import subprocess

SEEDS = (104729, 130363, 155921)
SCENARIOS = {
    "primary": ("vina", "site", "N11S"),
    "scoring": ("vinardo", "site", "N11S"),
    "box": ("vina", "whole", "N11S"),
    "rotamer": ("vina", "site", "N11S-alt"),
    "search_depth": ("vina", "site", "N11S"),
}
EXHAUSTIVENESS = 12
MAX_EVALS = 3500
MODES = 5


@dataclass(frozen=True)
class Job:
    scenario: str
    model: str
    seed: int
    variant: str
    ligand: str

    @property
    def name(self):
        return f"{self.scenario}__m{self.model}__s{self.seed}__{self.variant}__{self.ligand}"


def jobs_for(manifest):
    jobs = []
    for scenario, (_, _, mutant) in SCENARIOS.items():
        seeds = SEEDS if scenario == "primary" else SEEDS[:2]
        models = manifest["models"]
        if scenario == "search_depth":
            seeds = SEEDS[:1]
            models = ("1", "9", "17")
        for model, seed, variant, ligand in itertools.product(
            models, seeds, ("WT", mutant), ("NGC", "SIA")
        ):
            jobs.append(Job(scenario, model, seed, variant, ligand))
        if scenario in ("primary", "scoring"):
            for model, seed in itertools.product(manifest["models"], seeds):
                jobs.append(Job(scenario, model, seed, "WT", "FUC"))
    return jobs


def execute(job, vina, work, manifest):
    scoring, box, _ = SCENARIOS[job.scenario]
    model = manifest["models"][job.model]
    prepared = work / "prepared"
    out = work / "runs" / job.name
    args = [
        str(vina), "--receptor", str(prepared / f"m{job.model}-{job.variant}.pdbqt"),
        "--ligand", str(prepared / f"{job.ligand}.pdbqt"),
        "--scoring", scoring, "--seed", str(job.seed), "--cpu", "1",
        "--exhaustiveness", str(EXHAUSTIVENESS), "--num_modes", str(MODES),
        "--max_evals", str(0 if job.scenario == "search_depth" else MAX_EVALS),
        "--out", str(out.with_suffix(".pdbqt")),
    ]
    for key in ("center", "size"):
        for dim, value in zip("xyz", model[f"{box}_{key}_angstrom"]):
            args.extend((f"--{key}_{dim}", str(value)))
    proc = subprocess.run(args, capture_output=True, text=True, timeout=360)
    out.with_suffix(".log").write_text(proc.stdout + proc.stderr)
    if proc.returncode or "REMARK VINA RESULT:" not in out.with_suffix(".pdbqt").read_text():
        raise RuntimeError(f"Docking failed for {job.name}: {proc.stderr.strip()}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, default=Path("data/peptide-docking"))
    parser.add_argument("--vina", default="vina")
    parser.add_argument("--workers", type=int, default=6)
    args = parser.parse_args()
    version = subprocess.check_output([args.vina, "--version"], text=True).strip()
    if version != "AutoDock Vina v1.2.7":
        parser.error(f"Expected AutoDock Vina v1.2.7, got {version}.")
    manifest = json.loads((args.work / "prepared" / "inputs.json").read_text())
    jobs = jobs_for(manifest)
    (args.work / "runs").mkdir(exist_ok=True)
    (args.work / "design.json").unlink(missing_ok=True)

    def task(job):
        execute(job, args.vina, args.work, manifest)

    print(f"{len(jobs)} jobs, {args.work}", flush=True)
    with ThreadPoolExecutor(args.workers) as pool:
        for index, _ in enumerate(pool.map(task, jobs), 1):
            if index % 10 == 0 or index == len(jobs):
                print(f"{index}/{len(jobs)} completed", flush=True)
    (args.work / "design.json").write_text(json.dumps({
        "version": version, "exhaustiveness": EXHAUSTIVENESS, "modes": MODES,
        "max_evals": MAX_EVALS, "search_depth_max_evals": 0,
        "scenarios": SCENARIOS, "jobs": [job.__dict__ for job in jobs],
    }, indent=2) + "\n")


if __name__ == "__main__":
    main()
