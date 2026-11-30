#!/usr/bin/env python3
"""Export six real, relaxed CPbase_PDB+CPcap examples from CappingGen.

Read-only SSH extraction; supply --host USER@HOST and --source absolute/path.
No third-party dependencies. Source coordinates are copied without modification.
"""
import argparse
import json
from pathlib import Path
import subprocess

REMOTE = r'''
import csv, hashlib, json, math, random, sys
from collections import Counter
from pathlib import Path

root = Path(sys.argv[1])
rng = random.Random(20261130)
types = ["Alkene-A", "Disulfide-A", "Ester-A", "ThioEther-B", "ThioEther-C", "Triazole-A"]
log = (root / "BatchRelax.log").read_text()
results = []

def atom_key(line):
    return (line[21], line[22:27], line[17:20], line[12:16])

def coords(line):
    return tuple(float(line[i:i+8]) for i in (30, 38, 46))

for typ in types:
    metadata_file = root / (typ + "_Matched") / "capping_align_batch_metadata.csv"
    rows = list(csv.DictReader(metadata_file.open()))
    rng.shuffle(rows)
    for row in rows:
        filename = typ + "_merged_" + row["merged_number"] + "_relaxed.pdb"
        path = root / (typ + "_Matched_Relaxed") / filename
        if not path.is_file() or path.stat().st_size > 600000:
            continue
        content = path.read_text()
        atoms = [l for l in content.splitlines() if l.startswith(("ATOM  ", "HETATM"))]
        peptide_residues = {l[22:27] for l in atoms if l[21] == "L" and l[12:16].strip() == "CA"}
        chains = Counter(l[21] for l in atoms)
        if not 8 <= len(peptide_residues) <= 24 or set(chains) != {"L", "R"}:
            continue
        cap_atoms = [l for l in atoms if l[21] == "L" and l[17:20] == "CAP"]
        if not cap_atoms or not any(l.startswith("CONECT") for l in content.splitlines()):
            continue
        serial_atoms = {int(l[6:11]): l for l in atoms}
        crosslinks = set()
        for line in content.splitlines():
            if not line.startswith("CONECT"):
                continue
            serials = [int(line[i:i+5]) for i in range(6, len(line), 5) if line[i:i+5].strip()]
            for other in serials[1:]:
                a, b = serial_atoms[serials[0]], serial_atoms[other]
                if a[21] == b[21] == "L" and ((a[17:20] == "CAP") != (b[17:20] == "CAP")):
                    crosslinks.add(tuple(sorted((serials[0], other))))
        if len(crosslinks) != 2:
            continue
        raw_path = root / (typ + "_Matched") / filename.replace("_relaxed", "")
        raw_atoms = {atom_key(l): coords(l) for l in raw_path.read_text().splitlines()
                     if l.startswith(("ATOM  ", "HETATM")) and l[76:78].strip() not in {"H", "D"}}
        movements = {"L": [], "R": []}
        for line in atoms:
            key = atom_key(line)
            if key in raw_atoms:
                movements[line[21]].append(sum((a-b)**2 for a,b in zip(coords(line), raw_atoms[key])))
        movement = {chain: {"matchedAtoms": len(values),
                            "coordinateRmsdAngstrom": round(math.sqrt(sum(values) / len(values)), 6),
                            "maximumDisplacementAngstrom": round(math.sqrt(max(values)), 6)}
                    for chain, values in movements.items() if values}
        if not movement.get("L", {}).get("coordinateRmsdAngstrom", 0) > 0:
            continue
        if movement.get("R", {}).get("maximumDisplacementAngstrom") != 0:
            continue
        output_marker = "Output directory: " + str(root / (typ + "_Matched_Relaxed"))
        start = log.find(output_marker)
        end = log.find("Errors:", start)
        if start < 0 or end < 0:
            raise ValueError("No relaxation log evidence for " + typ)
        end = log.find("\n", end)
        excerpt = log[start:end].replace(str(root) + "/", "")
        if "Errors: 0" not in excerpt:
            raise ValueError("Batch contains relaxation errors")
        record = {
            "id": typ.lower() + "-" + row["merged_number"],
            "label": typ + " · " + row["base_name"].split("_cluster")[0],
            "type": typ,
            "file": "assets/structures/merged/" + filename,
            "format": "pdb",
            "receptorChains": ["R"],
            "ligandChains": ["L"],
            "capSelection": {"chain": "L", "resn": "CAP", "resi": 1},
            "atomCount": len(atoms),
            "hydrogenCount": sum(l[76:78].strip() == "H" for l in atoms),
            "peptideResidueCount": len(peptide_residues),
            "receptorResidueCount": len({l[22:27] for l in atoms if l[21] == "R" and l[12:16].strip() == "CA"}),
            "capAtomCount": len(cap_atoms),
            "capPeptideCrosslinkCount": len(crosslinks),
            "baseName": row["base_name"],
            "ligandId": row["ligand_id"],
            "capName": row["cap_name"],
            "alignmentMode": row["mode"],
            "anchorRmsdAngstrom": float(row["rmsd"]),
            "descriptorDistance": float(row["descriptor_distance"]),
            "sourceDataset": "CPbase_PDB + CPcap",
            "source": "CappingGen/" + str(path.relative_to(root)),
            "sourceMetadata": "CappingGen/" + str(metadata_file.relative_to(root)),
            "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
            "relaxation": {
                "status": "relaxed",
                "software": "Schrodinger",
                "forceField": "OPLS4",
                "maxSteps": 200,
                "gradientConvergence": 0.05,
                "dielectricConstant": 80.0,
                "protocol": "Hydrogens added to all atoms; chain L minimized with chain R position-frozen.",
                "evidenceFile": "CappingGen/BatchRelax.log",
                "logExcerpt": excerpt,
                "coordinateComparisonToUnrelaxed": movement,
                "note": "The batch log records successful execution, not a per-structure convergence certificate."
            },
            "sampling": {"seed": 20261130, "method": "One shuffled valid record per chemistry; 8–24 peptide residues, source file <= 600000 bytes, chains L/R, CAP residue and CONECT present."}
        }
        results.append({"metadata": record, "content": content})
        break
    else:
        raise ValueError("No valid sample for " + typ)
print(json.dumps(results))
'''


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--host', required=True)
    parser.add_argument('--source', required=True)
    parser.add_argument('--output', type=Path, default=Path(__file__).resolve().parents[1])
    args = parser.parse_args()
    import shlex
    command = 'python3 - ' + shlex.quote(args.source)
    result = subprocess.run(['ssh', '-o', 'BatchMode=yes', args.host, command],
                            input=REMOTE, text=True, capture_output=True, check=True)
    samples = json.loads(result.stdout)
    for sample in samples:
        path = args.output / sample['metadata']['file']
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(sample['content'])
    data = args.output / 'assets/data/merged.json'
    data.parent.mkdir(parents=True, exist_ok=True)
    data.write_text(json.dumps([s['metadata'] for s in samples], indent=2) + '\n')
    print(json.dumps([{'id': s['metadata']['id'], 'atoms': s['metadata']['atomCount'],
                       'base': s['metadata']['baseName']} for s in samples], indent=2))


if __name__ == '__main__':
    main()
