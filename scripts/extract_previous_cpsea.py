#!/usr/bin/env python3
"""Export three original CPSea examples from the published repository sample archive.

Uses only Python's standard library. Reads exact tar members in memory without
extracting arbitrary archive paths; writes their original decompressed PDB bytes.
No coordinate changes, chain renaming, minimization, or inferred bonds are made.
"""
import argparse
import gzip
import hashlib
import json
import math
from pathlib import Path
import re
import tarfile

ROOT = Path(__file__).resolve().parents[1]
COMMIT = '2de3e240dc8a4126155557453cdafefe374d60c6'
ARCHIVE_SHA256 = 'e1caed968c2cd2d651c1912751474e5a1ee2b03a1100a4e9eeefcbf332936297'
ARCHIVE_URL = f'https://github.com/YZY010418/CPSea/blob/{COMMIT}/CPSea_samples.tar.gz'
README_URL = f'https://github.com/YZY010418/CPSea/blob/{COMMIT}/README.md'
SELECTIONS = [
    ('Head-to-tail', 'AF-A0A3M5YII5-F1_0_339_350_relaxed_relaxed.pdb.gz'),
    ('Disulfide', 'AF-A0A3D0DN39-F1_0_33_43_relaxed_relaxed.pdb.gz'),
    ('Isopeptide', 'AF-A0A350T435-F1_0_548_559_relaxed_relaxed.pdb.gz'),
]
AA = dict(zip(
    'ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split(),
    'ARNDCQEGHILKMFPSTWYV',
))
CAPS = {'ACE', 'NME'}


def sha256(data):
    return hashlib.sha256(data).hexdigest()


def parse_atoms(text):
    atoms = {}
    for line in text.splitlines():
        if not line.startswith(('ATOM  ', 'HETATM')):
            continue
        serial = int(line[6:11])
        assert serial not in atoms, f'Duplicate atom serial: {serial}'
        coordinates = [float(line[start:start + 8]) for start in (30, 38, 46)]
        assert all(math.isfinite(value) for value in coordinates)
        atoms[serial] = {
            'serial': serial, 'chain': line[21], 'resi': int(line[22:26]),
            'resn': line[17:20].strip(), 'atom': line[12:16].strip(),
            'element': line[76:78].strip(), 'coordinates': coordinates,
        }
    return atoms


def closure_bond(text, atoms):
    edges = set()
    for line in text.splitlines():
        if not line.startswith('CONECT'):
            continue
        ids = [int(line[start:start + 5]) for start in range(6, len(line), 5)
               if line[start:start + 5].strip()]
        assert all(serial in atoms for serial in ids)
        edges.update(tuple(sorted((ids[0], other))) for other in ids[1:])
    closures = []
    for first, second in sorted(edges):
        a, b = atoms[first], atoms[second]
        if (a['chain'] == b['chain'] == 'L' and a['resn'] not in CAPS
                and b['resn'] not in CAPS and abs(a['resi'] - b['resi']) > 1):
            closures.append((a, b))
    assert len(closures) == 1, f'Expected one explicit cyclic crosslink, found {len(closures)}'
    a, b = closures[0]
    names = {a['atom'], b['atom']}
    if names == {'C', 'N'}:
        kind = 'Head-to-tail'
    elif names == {'SG'} and a['resn'] == b['resn'] == 'CYS':
        kind = 'Disulfide'
    elif names == {'NZ', 'CG'} and {a['resn'], b['resn']} == {'LYS', 'ASP'}:
        kind = 'Isopeptide'
    else:
        raise ValueError(f'Unrecognized closure: {a}, {b}')
    distance = math.dist(a['coordinates'], b['coordinates'])
    assert (1.2 < distance < 1.6) if kind != 'Disulfide' else (1.9 < distance < 2.2)
    return kind, {
        'serials': [a['serial'], b['serial']],
        'atomNames': [a['atom'], b['atom']],
        'endpoints': [{key: atom[key] for key in ('chain', 'resi', 'resn', 'atom')}
                      for atom in (a, b)],
        'distanceAngstrom': round(distance, 4),
        'evidence': 'Explicit inter-residue CONECT record in the original PDB; not inferred from distance.',
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archive', type=Path, required=True, help='Original CPSea_samples.tar.gz')
    args = parser.parse_args()
    archive_bytes = args.archive.read_bytes()
    assert sha256(archive_bytes) == ARCHIVE_SHA256, 'Archive does not match the recorded upstream sample release'
    out = ROOT / 'assets/structures/previous'
    out.mkdir(parents=True, exist_ok=True)
    samples = []
    with tarfile.open(args.archive) as archive:
        for kind, filename in SELECTIONS:
            member = f'CPSea_sample_100/{filename}'
            raw = gzip.decompress(archive.extractfile(member).read())
            text = raw.decode('utf8')
            atoms = parse_atoms(text)
            observed_kind, bond = closure_bond(text, atoms)
            assert observed_kind == kind
            peptide = {atom['resi']: atom['resn'] for atom in atoms.values()
                       if atom['chain'] == 'L' and atom['resn'] not in CAPS}
            receptor = {atom['resi'] for atom in atoms.values() if atom['chain'] == 'R'}
            assert set(atom['chain'] for atom in atoms.values()) == {'L', 'R'}
            sequence = ''.join(AA[peptide[resi]] for resi in sorted(peptide))
            name = filename.removesuffix('.pdb.gz')
            accession = name.split('-')[1]
            file = out / f'{name}.pdb'
            file.write_bytes(raw)
            remarks = [line for line in text.splitlines() if line.startswith('REMARK')]
            initial = float(re.search(r'INITIAL ENERGY:\s*([-\d.]+) KCAL/MOL', text).group(1))
            final = float(re.search(r'FINAL ENERGY:\s*([-\d.]+) KCAL/MOL', text).group(1))
            assert final < initial
            assert 'CREATED WITH OPENMM 8.2' in text
            closure_label = ' — '.join(f"{a['resn']} {a['resi']} {a['atom']}" for a in bond['endpoints'])
            samples.append({
                'id': name, 'label': f'{kind} · {accession}',
                'file': str(file.relative_to(ROOT)), 'format': 'pdb',
                'dataset': 'CPSea', 'receptorChains': ['R'], 'ligandChains': ['L'],
                'cyclizationType': kind, 'peptideResidueCount': len(peptide),
                'sequence': sequence, 'receptorResidueCount': len(receptor),
                'atomCount': len(atoms),
                'hydrogenCount': sum(atom['element'] == 'H' for atom in atoms.values()),
                'terminalCaps': sorted({atom['resn'] for atom in atoms.values()
                                        if atom['chain'] == 'L' and atom['resn'] in CAPS}),
                'closureBond': bond,
                'relaxed': True,
                'preparationNote': 'Original CPSea dataset sample. Its PDB REMARK records OpenMM 8.2 relaxation and lower final energy; coordinates and connectivity are copied unchanged. No new relaxation was performed for this display.',
                'connectivityNote': f'Original CONECT closure: {closure_label}; bond length {bond["distanceAngstrom"]:.3f} Å. The cyclization bond is preserved in the downloaded PDB.',
                'relaxation': {
                    'software': 'OpenMM 8.2', 'initialEnergyKcalMol': initial,
                    'finalEnergyKcalMol': final, 'originalPdbRemarks': remarks,
                    'note': 'The PDB reports relaxation energies, not a per-structure convergence certificate.',
                },
                'source': f'CPSea_samples.tar.gz/{member}',
                'sourceUrl': ARCHIVE_URL, 'sourceReadmeUrl': README_URL,
                'sourceCommit': COMMIT, 'sourceArchiveSha256': ARCHIVE_SHA256,
                'sha256': sha256(raw),
                'sampling': 'One example per cyclization class from the 100-complex official CPSea sample archive, chosen for peptide length near 12 residues and a compact atom count. This is an illustrative subset, not a random or statistically representative sample.',
            })
    (ROOT / 'assets/data/previous.json').write_text(json.dumps(samples, indent=2) + '\n')
    for sample in samples:
        print(sample['label'], sample['peptideResidueCount'], 'aa,', sample['atomCount'], 'atoms, closure', sample['closureBond']['serials'])


if __name__ == '__main__':
    main()
