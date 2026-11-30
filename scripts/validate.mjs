import assert from "node:assert/strict";
import { createHash } from "node:crypto";
import { readFile } from "node:fs/promises";
import { resolve, sep } from "node:path";

const root = process.cwd();
async function readSample(sample) {
  const path = resolve(sample.file);
  assert(path.startsWith(root + sep), `Unsafe sample path: ${sample.file}`);
  const buffer = await readFile(path);
  if (sample.sha256)
    assert.equal(
      createHash("sha256").update(buffer).digest("hex"),
      sample.sha256,
      sample.file,
    );
  return buffer.toString("utf8");
}
function pdbAtoms(text) {
  return text.split("\n").filter((line) => /^(ATOM  |HETATM)/.test(line));
}
function validatePdb(sample, text) {
  const atoms = pdbAtoms(text);
  assert.equal(atoms.length, sample.atomCount, sample.id);
  const chains = new Set(atoms.map((line) => line[21]));
  for (const chain of [
    ...(sample.receptorChains || ["R"]),
    ...(sample.ligandChains || ["L"]),
  ])
    assert(chains.has(chain), `Missing chain ${chain} in ${sample.id}`);
  for (const line of atoms) {
    for (const offset of [30, 38, 46])
      assert(
        Number.isFinite(Number(line.slice(offset, offset + 8))),
        sample.id,
      );
  }
  return atoms;
}
const previous = JSON.parse(await readFile("assets/data/previous.json"));
const base = JSON.parse(await readFile("assets/data/cpbase.json"));
const caps = JSON.parse(await readFile("assets/data/cpcap.json"));
const merged = JSON.parse(await readFile("assets/data/merged.json"));
const membership = new Set(
  (await readFile(base.provenance.clusterMapExcerpt, "utf8"))
    .split("\n")
    .map((line) => line.split("\t").slice(0, 2).join("\t")),
);
const sourceMetadata = new Map(
  (await readFile(base.provenance.metadataExcerpt, "utf8"))
    .trim()
    .split("\n")
    .map((line) => {
      const columns = line.split("\t");
      return [columns[0], columns];
    }),
);
const selection = JSON.parse(await readFile(base.provenance.selectionManifest));
const criteria = selection.replacementCriteria;
let complexCount = 0,
  conformerCount = 0;
for (const sample of previous) {
  const text = await readSample(sample);
  const atoms = validatePdb(sample, text);
  const peptideResidues = new Set(
    atoms
      .filter(
        (line) =>
          sample.ligandChains.includes(line[21]) &&
          !sample.terminalCaps.includes(line.slice(17, 20)),
      )
      .map((line) => line.slice(21, 27)),
  );
  const receptorResidues = new Set(
    atoms
      .filter((line) => sample.receptorChains.includes(line[21]))
      .map((line) => line.slice(21, 27)),
  );
  assert.equal(peptideResidues.size, sample.peptideResidueCount);
  assert.equal(receptorResidues.size, sample.receptorResidueCount);
  assert(sample.source && sample.cyclizationType && sample.connectivityNote);
  const [a, b] = sample.closureBond.serials;
  const connected = text
    .split("\n")
    .filter((line) => line.startsWith("CONECT"))
    .some((line) => {
      const ids = line
        .slice(6)
        .match(/.{1,5}/g)
        .map(Number);
      return (
        (ids[0] === a && ids.slice(1).includes(b)) ||
        (ids[0] === b && ids.slice(1).includes(a))
      );
    });
  assert(connected, `Missing original cyclization bond: ${sample.id}`);
  const endpoints = [a, b].map((serial) =>
    atoms.find((line) => Number(line.slice(6, 11)) === serial),
  );
  assert(endpoints.every(Boolean), sample.id);
  const distance = Math.hypot(
    ...[30, 38, 46].map(
      (offset) =>
        Number(endpoints[0].slice(offset, offset + 8)) -
        Number(endpoints[1].slice(offset, offset + 8)),
    ),
  );
  assert(
    Math.abs(distance - sample.closureBond.distanceAngstrom) < 0.0001,
    sample.id,
  );
}
for (const cluster of base.clusters) {
  for (const group of cluster.groups) {
    await readSample({ file: group.sourceFile, sha256: group.sourceSha256 });
    assert(
      membership.has(`${cluster.id}\t${group.id}`),
      `Missing source cluster membership: ${group.id}`,
    );
    for (const sample of group.complexes) {
      assert.equal(sample.relaxed, false);
      assert.equal(sample.sequence.length, sample.length);
      const original = sourceMetadata.get(sample.id);
      assert(original, `Missing original metadata: ${sample.id}`);
      assert.equal(sample.length, Number(original[2]));
      assert.equal(sample.bsa, Number(original[3]));
      assert.equal(sample.rbsa, Number(original[4]));
      if (
        criteria.clusterPositions.includes(base.clusters.indexOf(cluster) + 1)
      ) {
        assert(
          sample.length >= criteria.minPeptideLength &&
            sample.length <= criteria.maxPeptideLength,
        );
        assert(
          sample.rbsa >= criteria.minRbsa && sample.rbsa <= criteria.maxRbsa,
        );
      }
      assert(Number.isFinite(sample.bsa) && sample.bsa > 0, sample.id);
      assert(
        Number.isFinite(sample.rbsa) && sample.rbsa > 0 && sample.rbsa <= 1,
        sample.id,
      );
      const atoms = validatePdb(sample, await readSample(sample));
      const receptorResidues = new Set(
        atoms
          .filter((line) => line[21] === "R")
          .map((line) => line.slice(22, 27)),
      );
      assert.equal(receptorResidues.size, sample.receptorResidueCount);
      complexCount++;
    }
  }
}
for (const cap of caps) {
  for (const sample of cap.conformers) {
    assert(sample.minimizationConverged && cap.explicitHydrogens);
    const text = await readSample(sample),
      lines = text.split("\n");
    const count = Number(lines[3].slice(0, 3)),
      bonds = Number(lines[3].slice(3, 6));
    assert.equal(count, sample.atomCount);
    assert.equal(bonds, sample.bondCount);
    const atoms = lines.slice(4, 4 + count);
    assert(atoms.some((line) => line.slice(31, 34).trim() === "H"));
    for (const line of atoms)
      for (const offset of [0, 10, 20])
        assert(Number.isFinite(Number(line.slice(offset, offset + 10))));
    for (const line of lines.slice(4 + count, 4 + count + bonds)) {
      for (const offset of [0, 3])
        assert(
          Number(line.slice(offset, offset + 3)) >= 1 &&
            Number(line.slice(offset, offset + 3)) <= count,
        );
    }
    assert(/<b_ff_Minimization_Converged>\s*1\s/.test(text));
    conformerCount++;
  }
}
for (const sample of merged) {
  const text = await readSample(sample),
    atoms = validatePdb(sample, text);
  assert.equal(sample.relaxation.status, "relaxed");
  assert.match(sample.relaxation.logExcerpt, /Errors: 0/);
  const capIds = new Set(
    atoms
      .filter((line) => line.slice(17, 20) === "CAP")
      .map((line) => Number(line.slice(6, 11))),
  );
  const peptideIds = new Set(
    atoms
      .filter((line) => line[21] === "L" && line.slice(17, 20) !== "CAP")
      .map((line) => Number(line.slice(6, 11))),
  );
  const crosslinks = new Set();
  for (const line of text
    .split("\n")
    .filter((line) => line.startsWith("CONECT"))) {
    const ids = line
      .slice(6)
      .match(/.{1,5}/g)
      .map(Number);
    for (const id of ids.slice(1))
      if (
        (capIds.has(ids[0]) && peptideIds.has(id)) ||
        (peptideIds.has(ids[0]) && capIds.has(id))
      )
        crosslinks.add([ids[0], id].sort((a, b) => a - b).join("-"));
  }
  assert.equal(
    crosslinks.size,
    2,
    `Expected two cap–peptide links in ${sample.id}`,
  );
}
console.log(
  `Validated source membership, coordinates, hashes and connectivity: ${previous.length} original CPSea complexes, ${complexCount} CPbase complexes, ${conformerCount} all-atom CPcap conformers, ${merged.length} relaxed merged complexes.`,
);
