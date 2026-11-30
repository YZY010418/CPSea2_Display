const $ = (id) => document.getElementById(id);
const colors = { receptor: "#79b8ae", peptide: "#dca36a", cap: "#bc73b9" };
const viewers = new Map();
const states = new Map();
const fileCache = new Map();
const elementColors = {
  C: "#42a795",
  N: "#376ce8",
  O: "#e25b52",
  S: "#edc344",
  H: "#d9dedc",
  P: "#e89748",
};

async function fetchData(path, json = false) {
  const response = await fetch(path);
  if (!response.ok)
    throw new Error(`Could not load ${path} (${response.status})`);
  return json ? response.json() : response.text();
}
async function structureText(path) {
  if (!fileCache.has(path))
    fileCache.set(
      path,
      fetchData(path).catch((error) => {
        fileCache.delete(path);
        throw error;
      }),
    );
  return fileCache.get(path);
}
function status(key, message, error = false) {
  const node = $(`${key}-status`);
  node.textContent = message;
  node.hidden = !message;
  node.classList.toggle("error", error);
}
function setOptions(id, entries, label) {
  $(id).replaceChildren(
    ...entries.map(
      (entry, index) => new Option(label(entry, index), String(index)),
    ),
  );
  $(id).disabled = !entries.length;
}
function metadata(id, rows, sequence) {
  const fragment = document.createDocumentFragment();
  for (const [label, value] of rows) {
    if (value === undefined || value === null) continue;
    const row = document.createElement("div");
    row.className = "meta-row";
    const key = document.createElement("span");
    key.textContent = label;
    const val = document.createElement("strong");
    val.textContent = String(value);
    row.append(key, val);
    fragment.append(row);
  }
  if (sequence) {
    const title = document.createElement("div");
    title.className = "sequence-label";
    title.textContent = "PEPTIDE SEQUENCE";
    const code = document.createElement("div");
    code.className = "sequence";
    code.textContent = sequence;
    fragment.append(title, code);
  }
  $(id).replaceChildren(fragment);
}
function provenance(id, paragraphs) {
  $(id).replaceChildren(
    ...paragraphs.filter(Boolean).map((text) => {
      const p = document.createElement("p");
      p.textContent = text;
      return p;
    }),
  );
}
function stopRotation(key) {
  viewers.get(key)?.spin(false);
  document
    .querySelectorAll(`[data-view="${key}"] [data-action="spin"]`)
    .forEach((button) => {
      button.setAttribute("aria-pressed", "false");
    });
}
function getViewer(key) {
  if (viewers.has(key)) return viewers.get(key);
  if (!window.$3Dmol)
    throw new Error(
      "The local 3Dmol.js library could not be loaded. Reload this page to try again.",
    );
  const element = $(`${key}-viewer`);
  let viewer;
  try {
    viewer = window.$3Dmol.createViewer(element, {
      backgroundColor: "#f9fbf8",
      antialias: true,
    });
  } catch {
    throw new Error(
      "3D rendering requires WebGL. Enable hardware acceleration or try another browser. The structure download is still available.",
    );
  }
  viewers.set(key, viewer);
  new ResizeObserver(() => viewer.resize()).observe(element);
  element.addEventListener(
    "webglcontextlost",
    () =>
      status(
        key,
        "Graphics context lost. Reload the page to restore the viewer; downloads remain available.",
        true,
      ),
    true,
  );
  return viewer;
}
function carbonStyle(color, sphere = false) {
  const colorscheme = { prop: "elem", map: { ...elementColors, C: color } };
  return {
    stick: { radius: 0.17, colorscheme },
    ...(sphere ? { sphere: { scale: 0.25, colorscheme } } : {}),
  };
}
function addSideChains(viewer, chains, color) {
  viewer.addStyle(
    {
      chain: chains,
      predicate: (atom) => {
        if (atom.elem === "H" || ["ACE", "NME", "CAP"].includes(atom.resn))
          return false;
        // Keep CA as the side-chain anchor and the proline N–CD ring closure.
        if (atom.resn === "PRO" && atom.atom === "N") return true;
        return !["N", "C", "O", "OXT"].includes(atom.atom);
      },
    },
    carbonStyle(color),
  );
}
function applyStyle(key) {
  const viewer = viewers.get(key),
    state = states.get(key);
  if (!viewer || !state?.loaded) return;
  const sample = state.sample;
  viewer.setStyle({}, {});
  if (key === "cap") {
    viewer.setStyle({}, carbonStyle(elementColors.C, $("cap-spheres").checked));
    if (!$("cap-hydrogens").checked) viewer.setStyle({ elem: "H" }, {});
  } else if (key === "base") {
    viewer.setStyle(
      { chain: sample.receptorChains || ["R"] },
      { cartoon: { color: colors.receptor, opacity: 0.92 } },
    );
    viewer.setStyle(
      { chain: sample.ligandChains || ["L"] },
      { cartoon: { color: colors.peptide, thickness: 0.65 } },
    );
    if ($("base-peptide-sidechains").checked)
      addSideChains(viewer, sample.ligandChains || ["L"], colors.peptide);
    if ($("base-receptor-sidechains").checked)
      addSideChains(viewer, sample.receptorChains || ["R"], colors.receptor);
    viewer.setStyle({ resn: ["ACE", "NME"] }, carbonStyle(colors.peptide));
  } else {
    const showReceptor = $(`${key}-receptor`).checked;
    $(`${key}-receptor-sidechains`).disabled = !showReceptor;
    if (showReceptor) {
      viewer.setStyle(
        { chain: sample.receptorChains || ["R"] },
        { cartoon: { color: colors.receptor, opacity: 0.8 } },
      );
      if ($(`${key}-receptor-sidechains`).checked)
        addSideChains(viewer, sample.receptorChains || ["R"], colors.receptor);
    }
    viewer.setStyle(
      { chain: sample.ligandChains || ["L"] },
      carbonStyle(colors.peptide),
    );
    if (key === "merged") {
      viewer.setStyle(
        sample.capSelection || { chain: "L", resn: "CAP" },
        carbonStyle(colors.cap, true),
      );
    }
    if (!$(`${key}-hydrogens`).checked) viewer.setStyle({ elem: "H" }, {});
  }
  viewer.render();
}
function reciprocalPdbConnections(text) {
  // PDB CONECT records may list an edge in only one direction. 3Dmol needs
  // reciprocal adjacency to render both halves of the original closure bond.
  const neighbors = new Map();
  const lines = text.split("\n");
  for (const line of lines) {
    if (!line.startsWith("CONECT")) continue;
    const ids = (line.slice(6).match(/.{1,5}/g) || []).map(Number);
    for (const to of ids.slice(1)) {
      for (const [a, b] of [
        [ids[0], to],
        [to, ids[0]],
      ]) {
        if (!neighbors.has(a)) neighbors.set(a, new Set());
        neighbors.get(a).add(b);
      }
    }
  }
  const records = [];
  for (const [from, connected] of neighbors) {
    const ids = [...connected];
    for (let i = 0; i < ids.length; i += 4)
      records.push(
        "CONECT" +
          [from, ...ids.slice(i, i + 4)]
            .map((id) => String(id).padStart(5))
            .join(""),
      );
  }
  return [
    ...lines.filter(
      (line) => !line.startsWith("CONECT") && line.trim() !== "END",
    ),
    ...records,
    "END",
  ].join("\n");
}
async function renderStructure(key) {
  const state = states.get(key);
  if (!state || state.loaded || state.loading || !state.visible) return;
  state.loading = true;
  status(key, "Loading structural coordinates…");
  try {
    const text = await structureText(state.sample.file);
    if (states.get(key) !== state) return;
    const viewer = getViewer(key);
    stopRotation(key);
    viewer.removeAllModels();
    viewer.removeAllLabels();
    const model = viewer.addModel(
      key === "previous" ? reciprocalPdbConnections(text) : text,
      state.sample.format || state.sample.file.split(".").pop(),
      { keepH: true },
    );
    const atoms = model.selectedAtoms({});
    if (!atoms.length)
      throw new Error(
        "No atoms could be parsed from this structure. Download the source file to inspect it.",
      );
    state.loaded = true;
    applyStyle(key);
    viewer.zoomTo();
    viewer.rotate(-15, "y");
    viewer.rotate(10, "x");
    viewer.render();
    state.initialView = viewer.getView();
    // Compact diagnostics used by browser verification; coordinates always come from the bundled source files.
    $(`${key}-viewer`).dataset.atoms = String(atoms.length);
    $(`${key}-viewer`).dataset.sample = state.sample.id;
    $(`${key}-viewer`).dataset.ready = "true";
    status(key, "");
  } catch (error) {
    if (states.get(key) === state) status(key, error.message, true);
  } finally {
    state.loading = false;
  }
}
function selectStructure(key, sample) {
  const previous = states.get(key);
  states.set(key, {
    sample,
    visible: previous?.visible || false,
    loaded: false,
  });
  $(`${key}-viewer`).dataset.ready = "false";
  const link = $(`${key}-download`);
  link.href = sample.file;
  link.download = sample.file.split("/").pop();
  status(key, "Preparing structure…");
  renderStructure(key);
}
const visibility = new IntersectionObserver(
  (entries) => {
    for (const entry of entries) {
      const key = entry.target.id.replace("-viewer", "");
      const state = states.get(key);
      if (state) state.visible = entry.isIntersecting;
      else states.set(key, { visible: entry.isIntersecting });
      if (entry.isIntersecting && state?.sample) renderStructure(key);
      if (!entry.isIntersecting) stopRotation(key);
    }
  },
  { rootMargin: "160px" },
);
for (const key of ["previous", "base", "cap", "merged"])
  visibility.observe($(`${key}-viewer`));

async function initPrevious() {
  const samples = await fetchData("assets/data/previous.json", true);
  setOptions("previous-sample", samples, (sample) => sample.label);
  function chooseSample() {
    const sample = samples[Number($("previous-sample").value)];
    $("previous-caption").textContent = sample.label;
    metadata(
      "previous-meta",
      [
        ["Cyclization", sample.cyclizationType],
        ["Peptide length", `${sample.peptideResidueCount} residues`],
        ["Receptor residues", sample.receptorResidueCount],
        ["Atoms (including H)", sample.atomCount],
      ],
      sample.sequence,
    );
    provenance("previous-provenance", [
      `Original CPSea sample: ${sample.id}. Source: ${sample.source}.`,
      sample.preparationNote,
      sample.connectivityNote,
      "For rendering, original CONECT edges are mirrored in memory so both halves of each bond are drawn. Downloaded PDB files are unchanged.",
      "These examples belong to the original CPSea dataset; CPbase, CPcap, and their merged structures are shown in the CPSea2 sections below.",
      `SHA256: ${sample.sha256}`,
    ]);
    selectStructure("previous", sample);
  }
  $("previous-sample").addEventListener("change", chooseSample);
  for (const id of [
    "previous-receptor",
    "previous-receptor-sidechains",
    "previous-hydrogens",
  ])
    $(id).addEventListener("change", () => applyStyle("previous"));
  chooseSample();
}

async function initBase() {
  const data = await fetchData("assets/data/cpbase.json", true);
  const clusters = data.clusters;
  setOptions(
    "base-cluster",
    clusters,
    (c, i) =>
      `${String(i + 1).padStart(2, "0")} · ${c.groups.length} sampled groups`,
  );
  function chooseComplex() {
    const cluster = clusters[Number($("base-cluster").value)];
    const group = cluster.groups[Number($("base-group").value)];
    const complex = group.complexes[Number($("base-complex").value)];
    $("base-caption").textContent = complex.id;
    metadata(
      "base-meta",
      [
        ["Source", group.sourceId],
        ["Peptide length", `${complex.length} residues`],
        ["Sampled complexes", group.complexes.length],
        ["Receptor residues", complex.receptorResidueCount],
        ["BSA", `${complex.bsa} Å²`],
        ["rBSA", `${(complex.rbsa * 100).toFixed(1)}%`],
      ],
      complex.sequence,
    );
    const definition = data.hierarchy?.cluster;
    provenance("base-provenance", [
      `Sequence cluster representative: ${cluster.id}. Selected group: ${group.id}. Complex: ${complex.id}.`,
      typeof definition === "string" ? definition : null,
      `This group contains ${group.complexCount ?? group.complexes.length} recorded complexes; ${group.complexes.length} are displayed. Each downloaded PDB contains the receptor residues for the selected peptide window, with receptor chain R and peptide chain L.`,
      typeof data.provenance?.description === "string"
        ? data.provenance.description
        : "Coordinates are extracted from CPbase source structures without minimization. Original source residue numbering is retained.",
      data.selection,
      data.provenance.rbsaDefinition,
      "Sampling and source membership are documented in assets/data/cpbase.json.",
    ]);
    selectStructure("base", { ...complex, format: "pdb" });
  }
  function chooseGroup() {
    const group =
      clusters[Number($("base-cluster").value)].groups[
        Number($("base-group").value)
      ];
    setOptions(
      "base-complex",
      group.complexes,
      (c) => c.label || `${c.id.split("_").pop()} · ${c.length} aa`,
    );
    chooseComplex();
  }
  function chooseCluster() {
    setOptions(
      "base-group",
      clusters[Number($("base-cluster").value)].groups,
      (g) =>
        `${g.sourceId.replace(/^AF-/, "").replace(/-F1$/, "")} · group ${g.localClusterId}`,
    );
    chooseGroup();
  }
  $("base-cluster").addEventListener("change", chooseCluster);
  $("base-group").addEventListener("change", chooseGroup);
  $("base-complex").addEventListener("change", chooseComplex);
  for (const id of ["base-peptide-sidechains", "base-receptor-sidechains"])
    $(id).addEventListener("change", () => applyStyle("base"));
  chooseCluster();
}
async function initCap() {
  const caps = await fetchData("assets/data/cpcap.json", true);
  let selectedCap = caps[0];
  function chooseConformer() {
    const conformer = selectedCap.conformers[Number($("cap-conformer").value)];
    $("cap-caption").textContent = `${selectedCap.label} · ${conformer.label}`;
    metadata("cap-meta", [
      ["Atoms (including H)", conformer.atomCount],
      ["Heavy atoms", conformer.heavyAtomCount],
      ["Sampled conformers", selectedCap.conformerCount],
      ["Force field", conformer.forceField],
      [
        "Minimization",
        conformer.minimizationConverged ? "Converged" : "Not confirmed",
      ],
    ]);
    provenance("cap-provenance", [
      selectedCap.sampling,
      selectedCap.minimizationEvidence,
      `Source: CPcap/${conformer.sourceFile}. Coordinates, bonds and explicit hydrogen atoms are preserved in the original SDF.`,
      `SHA256: ${conformer.sha256}`,
    ]);
    selectStructure("cap", { ...conformer, format: "sdf" });
  }
  function chooseCap(cap) {
    selectedCap = cap;
    $("cap-name").textContent = cap.label;
    for (const button of $("cap-types").children) {
      const active = button.dataset.id === cap.id;
      button.classList.toggle("active", active);
      button.setAttribute("aria-pressed", String(active));
    }
    setOptions(
      "cap-conformer",
      cap.conformers,
      (c, i) => `${c.label} / ${cap.conformers.length}`,
    );
    chooseConformer();
  }
  for (const cap of caps) {
    const button = document.createElement("button");
    button.type = "button";
    button.textContent = cap.label;
    button.dataset.id = cap.id;
    button.addEventListener("click", () => chooseCap(cap));
    $("cap-types").append(button);
  }
  $("cap-conformer").addEventListener("change", chooseConformer);
  for (const id of ["cap-hydrogens", "cap-spheres"])
    $(id).addEventListener("change", () => applyStyle("cap"));
  chooseCap(caps[0]);
}
async function initMerged() {
  const samples = await fetchData("assets/data/merged.json", true);
  setOptions(
    "merged-sample",
    samples,
    (s) => `${s.type} · ${s.baseName || s.id}`,
  );
  function chooseSample() {
    const sample = samples[Number($("merged-sample").value)];
    $("merged-caption").textContent =
      `${sample.type} · ${sample.baseName || sample.id}`;
    metadata(
      "merged-meta",
      [
        ["Base", sample.baseName],
        ["Peptide length", `${sample.peptideResidueCount} residues`],
        ["Receptor residues", sample.receptorResidueCount],
        ["Anchor RMSD", `${Number(sample.anchorRmsdAngstrom).toFixed(3)} Å`],
        ["Relaxation", sample.relaxation.forceField],
      ],
      sample.peptideSequence,
    );
    const relax = sample.relaxation;
    provenance("merged-provenance", [
      `Source: ${sample.source || sample.sourceFile || sample.file}. CPbase_PDB group: ${sample.baseName}; ligand: ${sample.ligandId}; cap: ${sample.capName}.`,
      `Relaxation: ${relax.forceField}. ${relax.status || ""}`,
      typeof relax.protocol === "string"
        ? relax.protocol
        : JSON.stringify(relax.protocol),
      typeof relax.logExcerpt === "string"
        ? relax.logExcerpt
        : JSON.stringify(relax.logExcerpt),
      relax.note,
      "The CAP residue in ligand chain L is colored purple. Original relaxed PDB coordinates and explicit connectivity are retained. The linear examples and isolated caps above are independent samples, not the exact precursors of this displayed complex.",
      `SHA256: ${sample.sha256}`,
    ]);
    selectStructure("merged", sample);
  }
  $("merged-sample").addEventListener("change", chooseSample);
  for (const id of [
    "merged-receptor",
    "merged-receptor-sidechains",
    "merged-hydrogens",
  ])
    $(id).addEventListener("change", () => applyStyle("merged"));
  chooseSample();
}
for (const [key, init] of [
  ["previous", initPrevious],
  ["base", initBase],
  ["cap", initCap],
  ["merged", initMerged],
]) {
  init().catch((error) =>
    status(key, `${error.message}. Reload the page to retry.`, true),
  );
}

document.addEventListener("click", async (event) => {
  const button = event.target.closest("button[data-action]");
  if (!button) return;
  const key = button.closest("[data-view]").dataset.view,
    viewer = viewers.get(key),
    state = states.get(key);
  if (!viewer || !state?.loaded) return;
  switch (button.dataset.action) {
    case "zoom-in":
      viewer.zoom(1.2);
      break;
    case "zoom-out":
      viewer.zoom(0.83);
      break;
    case "reset":
      viewer.setView(state.initialView);
      break;
    case "focus":
      viewer.zoomTo({ chain: state.sample.ligandChains || ["L"] }, 350);
      break;
    case "spin": {
      const active = button.getAttribute("aria-pressed") !== "true";
      button.setAttribute("aria-pressed", String(active));
      viewer.spin(active ? "y" : false, 0.45);
      break;
    }
    case "fullscreen": {
      const panel = $(`${key}-viewer`).parentElement;
      try {
        if (document.fullscreenElement) await document.exitFullscreen();
        else if (panel.requestFullscreen) await panel.requestFullscreen();
        else panel.classList.toggle("expanded");
      } catch {
        panel.classList.toggle("expanded");
      }
      viewer.resize();
      break;
    }
  }
  viewer.render();
});
document.addEventListener("keydown", (event) => {
  if (event.key === "Escape")
    document
      .querySelectorAll(".expanded")
      .forEach((node) => node.classList.remove("expanded"));
});
document.addEventListener("visibilitychange", () => {
  if (document.hidden) for (const key of viewers.keys()) stopRotation(key);
});
