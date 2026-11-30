#!/usr/bin/env python3
"""Reproduce the small CPbase display subset from the checked-in group CIFs.

No coordinate optimization is performed. The custom CPSea receptor map has one
row for each sorted receptor residue, as written by find_cpbase_AFDB.py. Only
receptor residues belonging to the selected ligand are included in each PDB.
This strict parser targets the unquoted, single-line loops in these source CIFs;
it rejects unsupported row shapes rather than silently guessing.
"""
from pathlib import Path
import csv
import gzip
import hashlib
import json
import math
import re

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / 'assets/structures/cpbase/source'
OUT = ROOT / 'assets/structures/cpbase'
AA = dict(zip('ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split(), 'ARNDCQEGHILKMFPSTWYV'))
SHARDS = {'AF-A0A353CAL0-F1_0_cluster1': 3, 'AF-A0A7W1QY01-F1_0_cluster3': 8,
          'AF-A0A359CE45-F1_0_cluster2': 3, 'AF-A0A6H9PH57-F1_0_cluster1': 6,
          'AF-A0A355B7V6-F1_0_cluster0': 3, 'AF-A0A2H1XSS7-F1_0_cluster0': 2}


def read_blocks(path):
    blocks = {}
    text = gzip.open(path, 'rt').read()
    for chunk in re.split(r'^data_', text, flags=re.M)[1:]:
        name, *lines = chunk.splitlines()
        loops = {}
        i = 0
        while i < len(lines):
            if lines[i].strip() != 'loop_':
                i += 1
                continue
            i += 1
            keys = []
            while i < len(lines) and lines[i].startswith('_'):
                keys.append(lines[i].strip())
                i += 1
            rows = []
            while i < len(lines) and lines[i].strip() not in ('', '#', 'loop_') and not lines[i].startswith('_'):
                values = lines[i].split()
                assert len(values) == len(keys), (path, name, keys, lines[i])
                rows.append(dict(zip(keys, values)))
                i += 1
            assert keys, (path, name)
            loops[keys[0].split('.')[0]] = rows
        blocks[name] = loops
    return blocks


def atoms(block):
    return block['_atom_site']


def residue_id(a):
    return int(a['_atom_site.auth_seq_id'])


def ligand_residues(rows):
    residues = {}
    for a in rows:
        resn = a['_atom_site.auth_comp_id']
        if resn in AA:
            residues[residue_id(a)] = resn
    return dict(sorted(residues.items()))


def pdb_line(a, index, chain):
    name = a['_atom_site.auth_atom_id']
    element = a['_atom_site.type_symbol']
    atom_field = f' {name:<3}' if len(name) < 4 and len(element) == 1 else f'{name:<4}'
    x, y, z = [float(a['_atom_site.Cartn_' + axis]) for axis in 'xyz']
    assert all(math.isfinite(v) for v in (x, y, z))
    resn = a['_atom_site.auth_comp_id']
    b = float(a['_atom_site.B_iso_or_equiv'])
    return f'ATOM  {index:5d} {atom_field} {resn:>3} {chain}{residue_id(a):4d}    {x:8.3f}{y:8.3f}{z:8.3f}{1.:6.2f}{b:6.2f}          {element:>2}  '


def ranges(ids):
    spans = []
    for v in sorted(ids):
        if spans and spans[-1][1] + 1 == v:
            spans[-1][1] = v
        else:
            spans.append([v, v])
    return ','.join(str(a) if a == b else f'{a}-{b}' for a, b in spans)


def export_group(group_id):
    path = SOURCE / (group_id + '.cif.gz')
    blocks = read_blocks(path)
    receptor = blocks[group_id + '_receptor']
    rec_atoms = atoms(receptor)
    res_ids = sorted({residue_id(a) for a in rec_atoms})
    mapping = receptor['_cpsea_receptor_ligand_map']
    assert len(res_ids) == len(mapping), (group_id, len(res_ids), len(mapping))
    membership = {resid: {int(n) for n in row['_cpsea_receptor_ligand_map.ligand_ids'].split(',')} for resid, row in zip(res_ids, mapping)}
    ligands = [(int(name.rsplit('ligand', 1)[1]), atoms(block)) for name, block in blocks.items() if '_ligand' in name]
    by_length = {}
    for ligand_id, rows in sorted(ligands):
        by_length.setdefault(len(ligand_residues(rows)), (ligand_id, rows))
    lengths = sorted(by_length)
    chosen_lengths = sorted({lengths[0], lengths[len(lengths) // 2], lengths[-1]})
    assert len(chosen_lengths) == 3, (group_id, lengths)
    complexes = []
    for length in chosen_lengths:
        ligand_id, lig_atoms = by_length[length]
        chosen_rec = [a for a in rec_atoms if ligand_id in membership[residue_id(a)]]
        chosen_res = {residue_id(a) for a in chosen_rec}
        ligand_res = ligand_residues(lig_atoms)
        assert chosen_res and not chosen_res.intersection(ligand_res)
        complex_id = f'{group_id}_ligand{ligand_id}'
        relative = f'assets/structures/cpbase/{complex_id}.pdb'
        lines = [f'REMARK 250 CPBASE DISPLAY SUBSET: {complex_id}',
                 'REMARK 250 SOURCE COORDINATES; NO RELAXATION PERFORMED.',
                 'REMARK 250 RECEPTOR FILTERED BY CPSEA PER-LIGAND RESIDUE MAP.',
                 'REMARK 250 DISPLAY CHAINS: R RECEPTOR, L PEPTIDE WITH ACE/NME.']
        serial = 1
        for chain, rows in [('R', chosen_rec), ('L', lig_atoms)]:
            for a in rows:
                lines.append(pdb_line(a, serial, chain))
                serial += 1
            lines.append('TER')
        lines.append('END')
        output = '\n'.join(lines) + '\n'
        (ROOT / relative).write_text(output)
        complexes.append({'id': complex_id, 'label': f'Ligand {ligand_id} · {length} residues',
                          'file': relative, 'format': 'pdb', 'ligandId': ligand_id, 'length': length,
                          'sequence': ''.join(AA[r] for r in ligand_res.values()),
                          'ligandResidues': ranges(ligand_res), 'receptorResidues': ranges(chosen_res),
                          'receptorResidueCount': len(chosen_res), 'atomCount': len(chosen_rec) + len(lig_atoms),
                          'receptorChains': ['R'], 'ligandChains': ['L'],
                          'relaxed': False, 'sha256': hashlib.sha256(output.encode()).hexdigest()})
    source_id, domain, local_cluster = re.fullmatch(r'(AF-.+-F\d+)_(\d+)_cluster(\d+)', group_id).groups()
    shard = SHARDS[group_id]
    return {'id': group_id, 'label': f'{source_id.removeprefix("AF-").removesuffix("-F1")} · group {local_cluster}',
            'sourceId': source_id, 'domainId': int(domain), 'localClusterId': int(local_cluster),
            'complexCount': len(ligands), 'sampledComplexCount': len(complexes),
            'sourceFile': str(path.relative_to(ROOT)), 'sourceSha256': hashlib.sha256(path.read_bytes()).hexdigest(),
            'source': f'CPSea-2/CPSea2.0_AFDB/CPSea2.0_AFDB_{shard}/Clusters_AFDB_{shard}/{path.name}',
            'complexes': complexes}


def main():
    all_members = {}
    with (SOURCE / 'cluster_membership.tsv').open() as f:
        for row in csv.DictReader(f, delimiter='\t'):
            all_members.setdefault(row['cluster_center'], []).append(row['cluster_member'])
    clusters = []
    for center, members in all_members.items():
        groups = [export_group(g) for g in members if g in SHARDS]
        clusters.append({'id': center, 'label': f'Sequence cluster {len(clusters) + 1:02d}',
                         'representativeGroupId': center, 'groupCount': len(members),
                         'sampledGroupCount': len(groups), 'groups': groups})
    result = {'version': 1, 'dataset': 'CPbase_AFDB', 'relaxed': False,
              'hierarchy': {
                  'cluster': 'A receptor-sequence similarity cluster containing one or more groups. Membership comes from the existing CPbase_AFDB_cluster.tsv mapping.',
                  'group': 'A group of overlapping peptide windows mined from one source domain, stored together with their receptor-residue union and a per-ligand receptor map.',
                  'complex': 'One specific peptide window paired with its own receptor residues. Display structures are cropped with the per-ligand map, not the whole group receptor union.',
                  'namingNote': 'The _clusterN suffix in source filenames is the local group index, not the upper-level receptor-sequence cluster.'},
              'selection': 'Three sequence clusters with two available groups each; shortest, middle and longest distinct peptide lengths in each group. This is a small illustrative subset, not a random or statistically representative sample.',
              'provenance': {
                  'sampledOn': '2026-11-30', 'coordinateState': 'Original CPbase coordinates, unrelaxed; no minimization or synthetic reconstruction performed.',
                  'clusterMap': 'Evaluate/Diversity/CPbase_AFDB_cluster.tsv',
                  'clusterMapExcerpt': 'assets/structures/cpbase/source/cluster_membership.tsv',
                  'groupingImplementation': 'CPSea-2/find_cpbase_AFDB.py lines 441-514',
                  'mapSerialization': 'CPSea-2/find_cpbase_mp_AFDB.py lines 72-79',
                  'receptorMapping': 'The custom _cpsea_receptor_ligand_map.ligand_ids rows follow sorted unique receptor residue IDs, as verified in the generating code.',
                  'processing': 'Preserve coordinates to their source precision (0.001 A); select each ligand block and its mapped receptor residues; rename receptor to R and peptide to L; retain existing ACE/NME terminal caps.',
                  'clusteringThreshold': None,
                  'clusteringThresholdNote': 'Original clustering parameters were not recovered; no similarity cutoff is claimed.',
                  'coordinateReference': 'https://github.com/YZY010418/CPSea2#-get-cpbase'},
              'counts': {'clusters': len(clusters), 'groups': sum(len(c['groups']) for c in clusters),
                         'complexes': sum(len(g['complexes']) for c in clusters for g in c['groups'])},
              'clusters': clusters}
    (ROOT / 'assets/data/cpbase.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result['counts']))
    for c in clusters:
        for g in c['groups']:
            print(g['id'], 'source complexes', g['complexCount'], 'sampled lengths', [x['length'] for x in g['complexes']], 'atoms', [x['atomCount'] for x in g['complexes']])


if __name__ == '__main__':
    main()
