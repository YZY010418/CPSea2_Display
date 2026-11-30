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
  assert(chains.has("R") && chains.has("L"), `Missing chains in ${sample.id}`);
  for (const line of atoms) {
    for (const offset of [30, 38, 46])
      assert(
        Number.isFinite(Number(line.slice(offset, offset + 8))),
        sample.id,
      );
  }
  return atoms;
}
const base = JSON.parse(await readFile("assets/data/cpbase.json"));
const caps = JSON.parse(await readFile("assets/data/cpcap.json"));
const merged = JSON.parse(await readFile("assets/data/merged.json"));
const membership = new Set(
  (await readFile(base.provenance.clusterMapExcerpt, "utf8"))
    .split("\n")
    .map((line) => line.split("\t").slice(0, 2).join("\t")),
);
let complexCount = 0,
  conformerCount = 0;
for (const cluster of base.clusters) {
  for (const group of cluster.groups) {
    assert(
      membership.has(`${cluster.id}\t${group.id}`),
      `Missing source cluster membership: ${group.id}`,
    );
    for (const sample of group.complexes) {
      assert.equal(sample.relaxed, false);
      assert.equal(sample.sequence.length, sample.length);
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
  `Validated source membership, coordinates, hashes and connectivity: ${complexCount} CPbase complexes, ${conformerCount} all-atom CPcap conformers, ${merged.length} relaxed merged complexes.`,
);
