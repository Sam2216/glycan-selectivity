"""Pin and prepare the peptide ensemble and three isolated CCD components."""

import argparse
import hashlib
import json
from pathlib import Path
from urllib.request import urlopen

import meeko
import numpy as np
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

SOURCES = {
    "2JQW.pdb": ("https://files.rcsb.org/download/2JQW.pdb",
                 "680b4eb754a10f8ebda966a10a24da0d3a97874004baeb59186b2b4005454d70"),
    "FUC.sdf": ("https://files.rcsb.org/ligands/download/FUC_ideal.sdf",
                "dd6fddc4991b1f7da8524460fd1b96d5f054ff9ac424e102fd2f35ad617843a8"),
    "NGC.sdf": ("https://files.rcsb.org/ligands/download/NGC_ideal.sdf",
                "f0fbd04f92ae9e21162b50c28a7183373793c1493d76af5d4a898b372dbf3523"),
    "SIA.sdf": ("https://files.rcsb.org/ligands/download/SIA_ideal.sdf",
                "24c952771a239f5ff652dd4b962efb1f0b7f011fcc1a73c8ac6fdd431ff25773"),
}
MODELS = (1, 5, 9, 13, 17)
SITE = (5, 6, 7, 16, 17)
SEQUENCE = "TYR ALA SER PRO LYS CYS PHE ARG TYR PRO ASN GLY VAL LEU ALA CYS THR"


def source_files(root):
    root.mkdir(parents=True, exist_ok=True)
    for name, (url, digest) in SOURCES.items():
        path = root / name
        if path.exists():
            contents = path.read_bytes()
        else:
            with urlopen(url, timeout=30) as response:
                contents = response.read()
        if hashlib.sha256(contents).hexdigest() != digest:
            raise ValueError(f"Source checksum mismatch: {path}")
        if not path.exists():
            path.write_bytes(contents)


def xyz(line):
    return np.array([float(line[start:start + 8]) for start in (30, 38, 46)])


def residue(line):
    return int(line[22:26])


def atom(line):
    return line[12:16].strip()


def models(path):
    ensemble = {}
    for line in path.read_text().splitlines():
        if line.startswith("MODEL "):
            model = int(line[10:14])
            ensemble[model] = []
        elif line.startswith("ATOM  ") and line[76:78].strip() != "H":
            ensemble[model].append(line)
    if sorted(ensemble) != list(range(1, 21)):
        raise ValueError("Expected twenty deposited models.")
    return ensemble


def make_ser(lines, turn):
    """Retain the residue 11 backbone and use the WT chi1 or its ±120° alternatives."""
    asn = {atom(line): line for line in lines if residue(line) == 11}
    ca, cb, cg = (xyz(asn[name]) for name in ("CA", "CB", "CG"))
    axis = (cb - ca) / np.linalg.norm(cb - ca)
    vector = (cg - cb) / np.linalg.norm(cg - cb)
    angle = np.deg2rad(turn)
    direction = (vector * np.cos(angle) + np.cross(axis, vector) * np.sin(angle)
                 + axis * np.dot(axis, vector) * (1 - np.cos(angle)))
    oxygen = cb + 1.41 * direction
    environment = np.array([xyz(line) for line in lines if residue(line) != 11])
    distances = np.linalg.norm(environment - oxygen, axis=1)
    template = asn["CG"]
    og = (template[:12] + " OG  SER" + template[20:30]
          + "".join(f"{value:8.3f}" for value in oxygen)
          + template[54:76] + " O")
    return [
        line[:17] + "SER" + line[20:] if residue(line) == 11 and atom(line) != "CG"
        else og if residue(line) == 11 else line
        for line in lines if residue(line) != 11 or atom(line) not in {"OD1", "ND2"}
    ], float(min(distances))


def receptor(out, records):
    pdb = "\n".join([*records, "TER", "END", ""])
    out.with_suffix(".pdb").write_text(pdb)
    preparation = meeko.MoleculePreparation()
    polymer = meeko.Polymer.from_pdb_string(
        pdb, meeko.ResidueChemTemplates.create_from_defaults(), preparation
    )
    keys = polymer.get_valid_monomers()
    if len(keys) != 17:
        raise ValueError(f"Expected 17 prepared residues for {out}.")
    templates = {str(key): value.residue_template_key for key, value in keys.items()}
    for key in ("A:6", "A:16"):
        if templates.get(key) != "CYX":
            raise ValueError(f"Disulfide residue {key} was assigned {templates.get(key)}.")
    rigid, flexible = meeko.PDBQTWriterLegacy.write_from_polymer(polymer)
    if flexible:
        raise ValueError("Expected a rigid receptor.")
    out.with_suffix(".pdbqt").write_text(rigid)
    return templates


def ligand(root, out, component):
    molecule = Chem.MolFromMolFile(str(root / f"{component}.sdf"), removeHs=True)
    if molecule is None:
        raise ValueError(f"Cannot read CCD component {component}.")
    if component != "FUC":
        match, = molecule.GetSubstructMatches(Chem.MolFromSmarts("C(=O)[O;H1]"))
        molecule.GetAtomWithIdx(match[-1]).SetFormalCharge(-1)
        Chem.SanitizeMol(molecule)
    molecule = Chem.AddHs(molecule, addCoords=True)
    charge = Chem.GetFormalCharge(molecule)
    expected = {"SIA": (21, -1), "NGC": (22, -1), "FUC": (11, 0)}
    if (molecule.GetNumHeavyAtoms(), charge) != expected[component]:
        raise ValueError(f"Unexpected chemistry for {component}.")
    setup, = meeko.MoleculePreparation().prepare(molecule)
    pdbqt, success, message = meeko.PDBQTWriterLegacy.write_string(setup)
    if not success:
        raise ValueError(message)
    (out / f"{component}.pdbqt").write_text(pdbqt)
    return {
        "ccd": component, "smiles": Chem.MolToSmiles(Chem.RemoveHs(molecule)),
        "formula": rdMolDescriptors.CalcMolFormula(molecule),
        "formal_charge": charge, "heavy_atoms": molecule.GetNumHeavyAtoms(),
        "torsdof": int(next(line.split()[1] for line in pdbqt.splitlines()
                            if line.startswith("TORSDOF"))),
    }


def prepare(root):
    source_files(root)
    out = root / "prepared"
    out.mkdir(exist_ok=True)
    ensemble = models(root / "2JQW.pdb")
    manifest = {"sources": SOURCES, "ligands": {}, "models": {}}
    for component in ("FUC", "NGC", "SIA"):
        manifest["ligands"][component] = ligand(root, out, component)
    for model in MODELS:
        records = ensemble[model]
        seq = " ".join(line[17:20] for line in records if atom(line) == "CA")
        if seq != SEQUENCE:
            raise ValueError(f"Unexpected wild-type sequence in model {model}.")
        sg = [xyz(line) for line in records if atom(line) == "SG"]
        bridge = float(np.linalg.norm(sg[0] - sg[1]))
        if not 1.8 < bridge < 2.3:
            raise ValueError(f"No plausible disulfide in model {model}.")
        site = [xyz(line) for line in records if residue(line) in SITE and atom(line) == "CA"]
        center = np.mean(site, axis=0).round(3).tolist()
        entire = np.array([xyz(line) for line in records])
        whole_center = ((entire.min(axis=0) + entire.max(axis=0)) / 2).round(3).tolist()
        whole_size = np.maximum(26, np.ceil(np.ptp(entire, axis=0) + 13)).tolist()
        wt_templates = receptor(out / f"m{model}-WT", records)
        native, native_gap = make_ser(records, 0)
        native_templates = receptor(out / f"m{model}-N11S", native)
        alternatives = [(turn, *make_ser(records, turn)) for turn in (-120, 120)]
        turn, alternate, gap = max(alternatives, key=lambda option: option[2])
        receptor(out / f"m{model}-N11S-alt", alternate)
        manifest["models"][str(model)] = {
            "site_center_angstrom": center, "site_size_angstrom": [20, 20, 20],
            "whole_center_angstrom": whole_center, "whole_size_angstrom": whole_size,
            "cys6_cys16_sg_distance_angstrom": round(bridge, 3),
            "native_ser_og_min_nonlocal_distance_angstrom": round(native_gap, 3),
            "alternate_ser_og_min_nonlocal_distance_angstrom": round(gap, 3),
            "alternate_chi1_rotation_degrees": turn,
            "wt_templates": wt_templates, "n11s_templates": native_templates,
        }
    (out / "inputs.json").write_text(json.dumps(manifest, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, default=Path("data/peptide-docking"))
    prepare(parser.parse_args().work)
