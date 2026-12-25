import {
  ELEMENTS,
  PRESETS,
  REACTION_LIBRARY,
  addAtom,
  addBond,
  attachGroup,
  atomById,
  bondBetween,
  cloneMolecule,
  degreesUnsaturation,
  describeDifference,
  detectFunctionalGroups,
  findSynthesisRoutes,
  formulaString,
  implicitHydrogens,
  isIsomorphic,
  molecularWeight,
  neighbors,
  presetById,
  removeAtom,
  removeBond,
  valenceIssues
} from "./chemistry.js";

const SVG_NS = "http://www.w3.org/2000/svg";
const VIEW = { width: 640, height: 340 };
const BOND_LENGTH = 54;
// Hexagonal lattice: atoms sit on hexagon vertices, bonds run along
// hexagon edges (directions at 30° + multiples of 60°).
const ANGLE_OFFSET = Math.PI / 6;
const ANGLE_STEP = Math.PI / 3;
const LATTICE = {
  originX: 320,
  originY: 170,
  e1: { x: BOND_LENGTH * Math.cos(ANGLE_OFFSET), y: BOND_LENGTH * Math.sin(ANGLE_OFFSET) },
  e2: { x: 0, y: BOND_LENGTH }
};

const state = {
  activeEditor: "start",
  tool: "draw",
  element: "C",
  bondOrder: 1,
  ring: "benzene",
  group: "OH",
  carbonLabels: false,
  editors: {
    start: { molecule: presetById("butan-1-ol"), undo: [], redo: [], selectedAtomId: null, nameCustom: false },
    target: { molecule: presetById("butanoic-acid"), undo: [], redo: [], selectedAtomId: null, nameCustom: false }
  },
  routeResult: null,
  activeRouteIndex: 0,
  drag: null,
  hover: null // { editorKey, point } — drives the ghost preview
};

const $ = (selector) => document.querySelector(selector);
const $$ = (selector) => [...document.querySelectorAll(selector)];

const toolHints = {
  draw: "Click a + handle or click in a direction to add the next atom. Dragging adds one atom only. Click a bond to change its order.",
  ring: "Click to stamp the ring. Click an atom to fuse the ring onto it.",
  group: "Click an atom to attach the group to it.",
  erase: "Click or drag over atoms and bonds to erase them. Right-click also deletes, with any tool.",
  move: "Drag an atom to move it, or drag empty space to move the whole compound."
};

function editor(key = state.activeEditor) {
  return state.editors[key];
}

function moleculeChanged(before, after) {
  return JSON.stringify(before) !== JSON.stringify(after);
}

function pushHistory(key, before) {
  const item = editor(key);
  if (!moleculeChanged(before, item.molecule)) return false;
  item.undo.push(before);
  if (item.undo.length > 80) item.undo.shift();
  item.redo = [];
  return true;
}

// Manual edits make a preset's name stale; fall back to a generic name
// unless the user typed their own.
function markEdited(key) {
  const item = editor(key);
  if (!item.nameCustom) {
    item.molecule.name = key === "start" ? "Starting compound" : "Target compound";
  }
}

function snapMoleculeToLattice(molecule) {
  const taken = [];
  for (const atom of molecule.atoms) {
    let target = snapToLattice(atom);
    if (taken.some((point) => Math.hypot(point.x - target.x, point.y - target.y) < 27)) {
      const alternatives = latticeDirections()
        .map((angle) => ({ x: target.x + Math.cos(angle) * BOND_LENGTH, y: target.y + Math.sin(angle) * BOND_LENGTH }))
        .sort((a, b) => Math.hypot(a.x - atom.x, a.y - atom.y) - Math.hypot(b.x - atom.x, b.y - atom.y));
      target = alternatives.find(
        (point) => !taken.some((other) => Math.hypot(other.x - point.x, other.y - point.y) < 27)
      ) ?? target;
    }
    atom.x = target.x;
    atom.y = target.y;
    taken.push(target);
  }
}

function centerMolecule(molecule) {
  if (!molecule.atoms.length) return;
  const xs = molecule.atoms.map((atom) => atom.x);
  const ys = molecule.atoms.map((atom) => atom.y);
  const shift = snapTranslation(
    VIEW.width / 2 - (Math.min(...xs) + Math.max(...xs)) / 2,
    VIEW.height / 2 - (Math.min(...ys) + Math.max(...ys)) / 2
  );
  for (const atom of molecule.atoms) {
    atom.x += shift.x;
    atom.y += shift.y;
  }
}

function setMolecule(key, molecule, { record = true } = {}) {
  const item = editor(key);
  const before = cloneMolecule(item.molecule);
  item.molecule = cloneMolecule(molecule);
  snapMoleculeToLattice(item.molecule);
  centerMolecule(item.molecule);
  item.selectedAtomId = null;
  item.nameCustom = false;
  if (record) pushHistory(key, before);
  renderAll();
}

function toast(message) {
  const element = $("#toast");
  element.textContent = message;
  element.classList.add("visible");
  clearTimeout(toast.timer);
  toast.timer = setTimeout(() => element.classList.remove("visible"), 2600);
}

function subscriptFormula(formula) {
  const map = { 0: "₀", 1: "₁", 2: "₂", 3: "₃", 4: "₄", 5: "₅", 6: "₆", 7: "₇", 8: "₈", 9: "₉" };
  return formula.replace(/\d/g, (digit) => map[digit]);
}

function escapeHtml(value) {
  return String(value)
    .replaceAll("&", "&amp;")
    .replaceAll("<", "&lt;")
    .replaceAll(">", "&gt;")
    .replaceAll('"', "&quot;")
    .replaceAll("'", "&#039;");
}

function svgElement(name, attributes = {}) {
  const element = document.createElementNS(SVG_NS, name);
  for (const [key, value] of Object.entries(attributes)) {
    if (value !== undefined && value !== null) element.setAttribute(key, value);
  }
  return element;
}

function clampPoint(point, margin = 30) {
  return {
    x: Math.max(margin, Math.min(VIEW.width - margin, point.x)),
    y: Math.max(margin, Math.min(VIEW.height - margin, point.y))
  };
}

function latticePoint(i, j) {
  return {
    x: LATTICE.originX + i * LATTICE.e1.x + j * LATTICE.e2.x,
    y: LATTICE.originY + i * LATTICE.e1.y + j * LATTICE.e2.y
  };
}

function snapToLattice(point) {
  const i0 = Math.round((point.x - LATTICE.originX) / LATTICE.e1.x);
  let best = null;
  let bestDistance = Infinity;
  for (let i = i0 - 1; i <= i0 + 1; i += 1) {
    const j0 = Math.round((point.y - LATTICE.originY - i * LATTICE.e1.y) / LATTICE.e2.y);
    for (let j = j0 - 1; j <= j0 + 1; j += 1) {
      const candidate = latticePoint(i, j);
      const distance = Math.hypot(candidate.x - point.x, candidate.y - point.y);
      if (distance < bestDistance) {
        best = candidate;
        bestDistance = distance;
      }
    }
  }
  return clampPoint(best, 26);
}

// Snap a translation to a lattice vector so a moved/centered molecule
// stays aligned with the hexagonal background.
function snapTranslation(dx, dy) {
  const i0 = Math.round(dx / LATTICE.e1.x);
  let best = { x: 0, y: 0 };
  let bestDistance = Infinity;
  for (let i = i0 - 1; i <= i0 + 1; i += 1) {
    const j0 = Math.round((dy - i * LATTICE.e1.y) / LATTICE.e2.y);
    for (let j = j0 - 1; j <= j0 + 1; j += 1) {
      const candidate = { x: i * LATTICE.e1.x + j * LATTICE.e2.x, y: i * LATTICE.e1.y + j * LATTICE.e2.y };
      const distance = Math.hypot(candidate.x - dx, candidate.y - dy);
      if (distance < bestDistance) {
        best = candidate;
        bestDistance = distance;
      }
    }
  }
  return best;
}

function latticeDirections() {
  return Array.from({ length: 6 }, (_, k) => ANGLE_OFFSET + k * ANGLE_STEP);
}

// Free hexagon vertices around an atom: the quick-add handle positions.
function freeNeighborPoints(molecule, atom) {
  return latticeDirections()
    .map((angle) => ({
      x: atom.x + Math.cos(angle) * BOND_LENGTH,
      y: atom.y + Math.sin(angle) * BOND_LENGTH
    }))
    .filter(
      (point) =>
        point.x >= 24 && point.x <= VIEW.width - 24 &&
        point.y >= 24 && point.y <= VIEW.height - 24 &&
        !nearestAtom(molecule, point, 27)
    );
}

// The point where the next atom would land: the neighboring hexagon
// vertex in the direction of `toward`.
function ghostEndpoint(from, toward) {
  const rawAngle = Math.atan2(toward.y - from.y, toward.x - from.x);
  const angle = ANGLE_OFFSET + Math.round((rawAngle - ANGLE_OFFSET) / ANGLE_STEP) * ANGLE_STEP;
  return clampPoint({
    x: from.x + Math.cos(angle) * BOND_LENGTH,
    y: from.y + Math.sin(angle) * BOND_LENGTH
  }, 26);
}

function fitTransform(molecule) {
  if (!molecule.atoms.length) return "";
  const xs = molecule.atoms.map((atom) => atom.x);
  const ys = molecule.atoms.map((atom) => atom.y);
  const minX = Math.min(...xs);
  const maxX = Math.max(...xs);
  const minY = Math.min(...ys);
  const maxY = Math.max(...ys);
  const width = Math.max(1, maxX - minX);
  const height = Math.max(1, maxY - minY);
  const scale = Math.min(1, (VIEW.width - 120) / width, (VIEW.height - 110) / height);
  const centerX = (minX + maxX) / 2;
  const centerY = (minY + maxY) / 2;
  return `translate(${VIEW.width / 2} ${VIEW.height / 2}) scale(${scale}) translate(${-centerX} ${-centerY})`;
}

function bondLineCoordinates(a, b, offset = 0, shorten = 0) {
  const dx = b.x - a.x;
  const dy = b.y - a.y;
  const length = Math.hypot(dx, dy) || 1;
  const ux = dx / length;
  const uy = dy / length;
  const px = -uy * offset;
  const py = ux * offset;
  return {
    x1: a.x + ux * shorten + px,
    y1: a.y + uy * shorten + py,
    x2: b.x - ux * shorten + px,
    y2: b.y - uy * shorten + py
  };
}

function atomNeedsLabel(atom, molecule, carbonLabels) {
  if (atom.el !== "C") return true;
  if (carbonLabels) return true;
  return neighbors(molecule, atom.id).length === 0;
}

const SUBSCRIPTS = { 2: "₂", 3: "₃", 4: "₄" };

// Infer implicit hydrogens in the label: a terminal oxygen on a carbon
// reads -OH, an amine reads -NH2, a carbonyl oxygen stays O, and so on.
// The H flips to the far side of the bond (HO- when the bond comes
// from the right), the way structure editors draw it.
function atomLabel(atom, molecule) {
  const charge = atom.charge ? (atom.charge > 0 ? "⁺" : "⁻") : "";
  if (atom.el === "C") return `C${charge}`;
  const hydrogens = implicitHydrogens(molecule, atom);
  const hText = hydrogens ? `H${SUBSCRIPTS[hydrogens] ?? ""}` : "";
  const ns = neighbors(molecule, atom.id);
  const flip = hydrogens > 0 && ns.length === 1 && ns[0].atom.x > atom.x + 12;
  return `${flip ? hText + atom.el : atom.el + hText}${charge}`;
}

function ghostLabel(el, from, to) {
  const hydrogens = { O: [2, 1, 0], N: [3, 2, 1], S: [2, 1, 0] }[el]?.[state.bondOrder - 1] ?? 0;
  if (!hydrogens) return el;
  const hText = `H${SUBSCRIPTS[hydrogens] ?? ""}`;
  return from.x > to.x + 12 ? hText + el : el + hText;
}

function ringVertices(center, ringType) {
  const size = ringType === "cyclopentane" ? 5 : 6;
  const radius = size === 5 ? 46 : BOND_LENGTH;
  const points = [];
  for (let i = 0; i < size; i += 1) {
    const angle = -Math.PI / 2 + (i / size) * Math.PI * 2;
    points.push({
      x: center.x + Math.cos(angle) * radius,
      y: center.y + Math.sin(angle) * radius
    });
  }
  return points;
}

function drawHexBackground(group) {
  // Hexagon outlines: centers on a sublattice so the hexagons tile the
  // canvas and every vertex is a place an atom can sit.
  for (let i = -9; i <= 9; i += 1) {
    for (let j = -7; j <= 7; j += 1) {
      if (((2 * i + j) % 3 + 3) % 3 !== 0) continue;
      const center = latticePoint(i, j);
      if (center.x < -70 || center.x > VIEW.width + 70 || center.y < -70 || center.y > VIEW.height + 70) continue;
      const points = latticeDirections()
        .map((angle) => `${(center.x + Math.cos(angle) * BOND_LENGTH).toFixed(1)},${(center.y + Math.sin(angle) * BOND_LENGTH).toFixed(1)}`)
        .join(" ");
      group.append(svgElement("polygon", { points, class: "hex-cell" }));
    }
  }
  for (let i = -9; i <= 9; i += 1) {
    for (let j = -7; j <= 7; j += 1) {
      const point = latticePoint(i, j);
      if (point.x < 8 || point.x > VIEW.width - 8 || point.y < 8 || point.y > VIEW.height - 8) continue;
      group.append(svgElement("circle", { cx: point.x, cy: point.y, r: 2.2, class: "lattice-dot" }));
    }
  }
}

function renderMolecule(svg, molecule, options = {}) {
  const {
    editorKey = null,
    selectedAtomId = null,
    changedAtomIds = [],
    carbonLabels = state.carbonLabels,
    fit = false
  } = options;
  svg.innerHTML = "";
  svg.setAttribute("viewBox", `0 0 ${VIEW.width} ${VIEW.height}`);

  const group = svgElement("g", fit ? { transform: fitTransform(molecule) } : {});
  svg.append(group);
  if (editorKey) drawHexBackground(group);

  for (const atomId of changedAtomIds) {
    const atom = atomById(molecule, atomId);
    if (atom) group.append(svgElement("circle", { cx: atom.x, cy: atom.y, r: 27, class: "changed-halo" }));
  }

  const aromaticAtoms = molecule.atoms.filter((atom) => atom.aromatic);
  if (aromaticAtoms.length >= 5) {
    const centerX = aromaticAtoms.reduce((sum, atom) => sum + atom.x, 0) / aromaticAtoms.length;
    const centerY = aromaticAtoms.reduce((sum, atom) => sum + atom.y, 0) / aromaticAtoms.length;
    const radius =
      aromaticAtoms.reduce((sum, atom) => sum + Math.hypot(atom.x - centerX, atom.y - centerY), 0) /
      aromaticAtoms.length;
    group.append(
      svgElement("circle", {
        cx: centerX,
        cy: centerY,
        r: radius * 0.62,
        fill: "none",
        stroke: "#26324a",
        "stroke-width": 3
      })
    );
  }

  for (const bond of molecule.bonds) {
    const a = atomById(molecule, bond.a);
    const b = atomById(molecule, bond.b);
    if (!a || !b) continue;
    const labelReach = (atom) =>
      atomNeedsLabel(atom, molecule, carbonLabels)
        ? Math.min(30, 13 + Math.max(0, atomLabel(atom, molecule).length - 1) * 7)
        : 2;
    const shorten = Math.max(labelReach(a), labelReach(b));
    const offsets = bond.aromatic ? [0] : bond.order === 2 ? [-4.5, 4.5] : bond.order === 3 ? [-6.5, 0, 6.5] : [0];
    for (const offset of offsets) {
      group.append(
        svgElement("line", {
          ...bondLineCoordinates(a, b, offset, shorten),
          class: "bond",
          "stroke-width": bond.order === 1 ? 4.5 : 3.4
        })
      );
    }
  }

  // Ghost preview: where the next atom / ring will land.
  const preview = editorKey ? previewFor(editorKey) : null;
  if (preview?.kind === "atom") {
    const offsets = state.bondOrder === 2 ? [-4.5, 4.5] : state.bondOrder === 3 ? [-6.5, 0, 6.5] : [0];
    for (const offset of offsets) {
      group.append(
        svgElement("line", {
          ...bondLineCoordinates(preview.from, preview.to, offset, 10),
          class: "ghost-bond"
        })
      );
    }
    group.append(svgElement("circle", { cx: preview.to.x, cy: preview.to.y, r: 17, class: "ghost-atom" }));
    if (preview.el !== "C" || state.carbonLabels) {
      const label = svgElement("text", {
        x: preview.to.x,
        y: preview.to.y + 1,
        class: "ghost-label",
        fill: ELEMENTS[preview.el]?.color ?? "#172033"
      });
      label.textContent = ghostLabel(preview.el, preview.from, preview.to);
      group.append(label);
    } else {
      group.append(svgElement("circle", { cx: preview.to.x, cy: preview.to.y, r: 4, class: "carbon-dot", opacity: 0.6 }));
    }
  } else if (preview?.kind === "ring") {
    const points = ringVertices(preview.center, state.ring)
      .map((point) => `${point.x},${point.y}`)
      .join(" ");
    group.append(svgElement("polygon", { points, class: "ghost-ring" }));
  }

  if (editorKey && state.tool === "draw" && !state.drag) {
    const anchorIds = new Set([selectedAtomId, preview?.hoverAtomId].filter(Boolean));
    const pointer = state.hover?.editorKey === editorKey ? state.hover.point : null;
    for (const anchorId of anchorIds) {
      const anchor = atomById(molecule, anchorId);
      if (!anchor) continue;
      for (const point of freeNeighborPoints(molecule, anchor)) {
        const near = pointer && Math.hypot(pointer.x - point.x, pointer.y - point.y) < 24;
        group.append(
          svgElement("circle", {
            cx: point.x,
            cy: point.y,
            r: near ? 15 : 12,
            class: `add-handle${near ? " near" : ""}`
          })
        );
        const plus = svgElement("text", { x: point.x, y: point.y + 1, class: "add-handle-plus" });
        plus.textContent = "+";
        group.append(plus);
      }
    }
  }

  for (const atom of molecule.atoms) {
    if (selectedAtomId === atom.id) {
      group.append(svgElement("circle", { cx: atom.x, cy: atom.y, r: 24, class: "selected-ring" }));
    } else if (preview?.hoverAtomId === atom.id) {
      group.append(
        svgElement("circle", {
          cx: atom.x,
          cy: atom.y,
          r: 24,
          class: `hover-ring${state.tool === "erase" ? " erase" : ""}`
        })
      );
    }
    if (atomNeedsLabel(atom, molecule, carbonLabels)) {
      const label = svgElement("text", {
        x: atom.x,
        y: atom.y + 1,
        class: "atom-label",
        fill: ELEMENTS[atom.el]?.color ?? "#172033"
      });
      label.textContent = atomLabel(atom, molecule);
      group.append(label);
    } else {
      group.append(svgElement("circle", { cx: atom.x, cy: atom.y, r: 4, class: "carbon-dot" }));
    }
  }
}

// What the ghost preview should show for an editor, based on the tool,
// the selected atom, and where the pointer is.
function previewFor(key) {
  const item = editor(key);
  const molecule = item.molecule;
  const pointer = state.drag?.editorKey === key ? state.drag.point : state.hover?.editorKey === key ? state.hover.point : null;
  if (!pointer) return null;

  const hoverAtom = nearestAtom(molecule, pointer, 30);

  if (state.tool === "ring") {
    const center = hoverAtom
      ? { x: hoverAtom.x, y: hoverAtom.y + (state.ring === "cyclopentane" ? 46 : BOND_LENGTH) }
      : snapToLattice(clampPoint(pointer, 70));
    return { kind: "ring", center };
  }
  if (state.tool !== "draw") {
    return hoverAtom ? { kind: "hover", hoverAtomId: hoverAtom.id } : null;
  }

  if (state.drag?.editorKey === key && !state.drag.lastAtomId) {
    return hoverAtom ? { kind: "hover", hoverAtomId: hoverAtom.id } : null;
  }
  const anchorId = state.drag?.editorKey === key && state.drag.lastAtomId
    ? state.drag.lastAtomId
    : item.selectedAtomId;
  const anchor = anchorId ? atomById(molecule, anchorId) : null;
  if (!anchor) return hoverAtom ? { kind: "hover", hoverAtomId: hoverAtom.id } : null;
  if (hoverAtom && hoverAtom.id === anchor.id && !state.drag) {
    return { kind: "hover", hoverAtomId: anchor.id };
  }
  const to = ghostEndpoint(anchor, pointer);
  if (Math.hypot(to.x - anchor.x, to.y - anchor.y) < 20) return null;
  return { kind: "atom", from: anchor, to, el: state.element, hoverAtomId: hoverAtom?.id ?? null };
}

function renderEditor(key) {
  const item = editor(key);
  const molecule = item.molecule;
  const svg = key === "start" ? $("#startCanvas") : $("#targetCanvas");
  renderMolecule(svg, molecule, { editorKey: key, selectedAtomId: item.selectedAtomId });

  $(`#${key}Empty`).hidden = molecule.atoms.length > 0;
  const formula = molecule.atoms.length ? formulaString(molecule) : "—";
  $(`#${key}Formula`).textContent = subscriptFormula(formula);
  const nameInput = $(`#${key}Name`);
  if (document.activeElement !== nameInput) nameInput.value = molecule.name;
  $(`#${key}Stats`).innerHTML = molecule.atoms.length
    ? `<span><strong>${molecularWeight(molecule).toFixed(1)}</strong> g/mol</span>
       <span><strong>${degreesUnsaturation(molecule)}</strong> DBE</span>`
    : "<span>Empty canvas</span>";
  const groups = detectFunctionalGroups(molecule);
  $(`#${key}Groups`).innerHTML = groups.map((group) => `<span class="group-tag">${escapeHtml(group)}</span>`).join("");
  const issues = valenceIssues(molecule);
  const validation = $(`#${key}Validation`);
  validation.textContent = molecule.atoms.length
    ? issues.length
      ? issues[0]
      : "✓ Valid structure"
    : "";
  validation.classList.toggle("error", issues.length > 0);
  $(`#${key}Card`).classList.toggle("active", state.activeEditor === key);
}

function renderDifference() {
  const start = editor("start").molecule;
  const target = editor("target").molecule;
  const container = $("#differenceSummary");
  if (!start.atoms.length || !target.atoms.length) {
    container.innerHTML = "<strong>Planner check:</strong><span>Draw both compounds to compare them.</span>";
    return;
  }
  if (isIsomorphic(start, target)) {
    container.innerHTML = '<strong>Planner check:</strong><span class="diff-chip good">Same structure — no synthesis needed</span>';
    return;
  }
  const diff = describeDifference(start, target);
  const chips = [];
  if (diff.carbonDelta === 0) chips.push('<span class="diff-chip good">Same carbon count</span>');
  else chips.push(`<span class="diff-chip warn">${diff.carbonDelta > 0 ? "+" : ""}${diff.carbonDelta} carbon${Math.abs(diff.carbonDelta) === 1 ? "" : "s"} needed</span>`);
  for (const group of diff.gainedGroups) chips.push(`<span class="diff-chip">Gain ${escapeHtml(group)}</span>`);
  for (const group of diff.lostGroups) chips.push(`<span class="diff-chip">Lose ${escapeHtml(group)}</span>`);
  container.innerHTML = `<strong>Planner check:</strong>${chips.join("")}`;
}

function renderToolbar() {
  $$("[data-tool]").forEach((button) => button.classList.toggle("active", button.dataset.tool === state.tool));
  $$("[data-bond-order]").forEach((button) =>
    button.classList.toggle("active", Number(button.dataset.bondOrder) === state.bondOrder)
  );
  $$("[data-atom]").forEach((button) => button.classList.toggle("active", button.dataset.atom === state.element));
  $("#elementPanel").classList.toggle("visible", state.tool === "draw");
  $("#ringPanel").classList.toggle("visible", state.tool === "ring");
  $("#groupPanel").classList.toggle("visible", state.tool === "group");
  $("#toolHint").textContent = toolHints[state.tool];
  const item = editor();
  $("#undoButton").disabled = item.undo.length === 0;
  $("#redoButton").disabled = item.redo.length === 0;
}

function renderAll() {
  renderEditor("start");
  renderEditor("target");
  renderDifference();
  renderToolbar();
}

function setActiveEditor(key) {
  if (state.activeEditor === key) return;
  state.activeEditor = key;
  renderAll();
}

function setTool(tool) {
  state.tool = tool;
  state.hover = null;
  renderAll();
}

function setElement(element) {
  state.element = element;
  if (state.tool !== "draw") state.tool = "draw";
  renderAll();
}

/* ---------------- pointer interaction ---------------- */

function canvasPoint(event, svg) {
  const rect = svg.getBoundingClientRect();
  return {
    x: ((event.clientX - rect.left) / rect.width) * VIEW.width,
    y: ((event.clientY - rect.top) / rect.height) * VIEW.height
  };
}

function nearestAtom(molecule, point, maxDistance = 30) {
  let best = null;
  let bestDistance = Infinity;
  for (const atom of molecule.atoms) {
    const distance = Math.hypot(atom.x - point.x, atom.y - point.y);
    if (distance < bestDistance) {
      best = atom;
      bestDistance = distance;
    }
  }
  return bestDistance <= maxDistance ? best : null;
}

function distanceToSegment(point, a, b) {
  const dx = b.x - a.x;
  const dy = b.y - a.y;
  const lengthSquared = dx * dx + dy * dy || 1;
  const t = Math.max(0, Math.min(1, ((point.x - a.x) * dx + (point.y - a.y) * dy) / lengthSquared));
  return Math.hypot(point.x - (a.x + t * dx), point.y - (a.y + t * dy));
}

function nearestBond(molecule, point, maxDistance = 15) {
  let best = null;
  let bestDistance = Infinity;
  for (const bond of molecule.bonds) {
    const a = atomById(molecule, bond.a);
    const b = atomById(molecule, bond.b);
    if (!a || !b) continue;
    const distance = distanceToSegment(point, a, b);
    if (distance < bestDistance) {
      best = bond;
      bestDistance = distance;
    }
  }
  return bestDistance <= maxDistance ? best : null;
}

// Pick what a click means: a bond wins when the click lands on the bond
// and not right on top of an atom (bond midpoints are ~28 units from
// each atom, inside the atom hit radius).
function pickTarget(molecule, point) {
  let atom = null;
  let atomDistance = Infinity;
  for (const candidate of molecule.atoms) {
    const distance = Math.hypot(candidate.x - point.x, candidate.y - point.y);
    if (distance < atomDistance) {
      atom = candidate;
      atomDistance = distance;
    }
  }
  const bond = nearestBond(molecule, point, 14);
  if (bond && atomDistance > 20) return { atom: null, bond };
  if (atom && atomDistance <= 30) return { atom, bond: null };
  return { atom: null, bond };
}

function cycleBond(bond) {
  if (bond.aromatic) return;
  bond.order = bond.order >= 3 ? 1 : bond.order + 1;
}

// Add (or connect to) an atom at an exact lattice endpoint.
// Returns the atom the chain should continue from.
function extendTo(key, fromAtom, endpoint) {
  const item = editor(key);
  const molecule = item.molecule;
  const existing = nearestAtom(molecule, endpoint, 27);
  if (existing) {
    if (existing.id !== fromAtom.id && !bondBetween(molecule, fromAtom.id, existing.id)) {
      addBond(molecule, fromAtom.id, existing.id, state.bondOrder);
      markEdited(key);
    }
    item.selectedAtomId = existing.id;
    return existing;
  }
  const created = addAtom(molecule, state.element, endpoint.x, endpoint.y);
  addBond(molecule, fromAtom.id, created.id, state.bondOrder);
  item.selectedAtomId = created.id;
  markEdited(key);
  // After attaching a heteroatom, go back to carbon so the chain can continue.
  if (state.element !== "C") state.element = "C";
  return created;
}

function extendFrom(key, fromAtom, towardPoint) {
  return extendTo(key, fromAtom, ghostEndpoint(fromAtom, towardPoint));
}

function stampRing(key, center, fuseAtom = null) {
  const item = editor(key);
  const molecule = item.molecule;
  const aromatic = state.ring === "benzene";
  const vertices = ringVertices(center, state.ring);
  const ids = vertices.map((point, index) => {
    if (index === 0 && fuseAtom) {
      if (aromatic) {
        fuseAtom.el = "C";
        fuseAtom.aromatic = true;
      }
      return fuseAtom.id;
    }
    const existing = nearestAtom(molecule, point, 24);
    if (existing) {
      if (aromatic) {
        existing.el = "C";
        existing.aromatic = true;
      }
      return existing.id;
    }
    return addAtom(molecule, "C", point.x, point.y, { aromatic }).id;
  });
  for (let i = 0; i < ids.length; i += 1) {
    const order = state.ring === "cyclohexene" && i === 0 ? 2 : 1;
    addBond(molecule, ids[i], ids[(i + 1) % ids.length], order, aromatic);
  }
  item.selectedAtomId = ids[0];
  markEdited(key);
  keepInView(molecule);
}

// Shift a molecule back inside the canvas if an edit pushed it out.
function keepInView(molecule) {
  if (!molecule.atoms.length) return;
  const xs = molecule.atoms.map((atom) => atom.x);
  const ys = molecule.atoms.map((atom) => atom.y);
  let dx = 0;
  let dy = 0;
  if (Math.min(...xs) < 34) dx = 34 - Math.min(...xs);
  if (Math.max(...xs) > VIEW.width - 34) dx = VIEW.width - 34 - Math.max(...xs);
  if (Math.min(...ys) < 34) dy = 34 - Math.min(...ys);
  if (Math.max(...ys) > VIEW.height - 34) dy = VIEW.height - 34 - Math.max(...ys);
  for (const atom of molecule.atoms) {
    atom.x += dx;
    atom.y += dy;
  }
}

function eraseAt(key, point) {
  const item = editor(key);
  const molecule = item.molecule;
  const { atom, bond } = pickTarget(molecule, point);
  if (atom) {
    removeAtom(molecule, atom.id);
    if (item.selectedAtomId === atom.id) item.selectedAtomId = null;
    markEdited(key);
    return true;
  }
  if (bond) {
    removeBond(molecule, bond.a, bond.b);
    markEdited(key);
    return true;
  }
  return false;
}

function handlePointerDown(event, key) {
  if (event.button !== 0) return; // right-click is handled separately
  const svg = event.currentTarget;
  const item = editor(key);
  const molecule = item.molecule;
  const point = canvasPoint(event, svg);
  const { atom, bond } = pickTarget(molecule, point);
  setActiveEditor(key);
  svg.setPointerCapture?.(event.pointerId);
  state.hover = null;

  const drag = {
    editorKey: key,
    startPoint: point,
    point,
    before: cloneMolecule(molecule),
    moved: false,
    mode: null,
    lastAtomId: null,
    atomId: atom?.id ?? null,
    bond: bond ? { a: bond.a, b: bond.b } : null,
    lastPoint: point
  };
  state.drag = drag;

  if (state.tool === "erase") {
    drag.mode = "erase";
    eraseAt(key, point);
    renderAll();
    return;
  }

  if (state.tool === "move") {
    drag.mode = atom ? "move-atom" : "move-molecule";
    if (atom) item.selectedAtomId = atom.id;
    renderAll();
    return;
  }

  if (state.tool === "ring") {
    drag.mode = "stamp";
    if (atom) {
      const radius = state.ring === "cyclopentane" ? 46 : BOND_LENGTH;
      stampRing(key, { x: atom.x, y: atom.y + radius }, atom);
    } else {
      stampRing(key, snapToLattice(clampPoint(point, 72)));
    }
    setTool("draw");
    return;
  }

  if (state.tool === "group") {
    drag.mode = "stamp";
    const snapped = snapToLattice(point);
    const parent = atom ?? addAtom(molecule, "C", snapped.x, snapped.y);
    const first = attachGroup(molecule, parent.id, state.group);
    item.selectedAtomId = first?.id ?? parent.id;
    markEdited(key);
    keepInView(molecule);
    setTool("draw");
    return;
  }

  // Draw tool
  if (bond) {
    drag.mode = "bond";
    return;
  }
  if (atom) {
    // Click (no drag) selects or replaces; drag pulls out a new bond.
    drag.mode = "from-atom";
    drag.lastAtomId = atom.id;
    return;
  }
  // Clicking a + handle adds an atom there immediately — the fastest
  // way to grow or branch a structure.
  for (const anchor of molecule.atoms) {
    const handle = freeNeighborPoints(molecule, anchor).find(
      (candidate) => Math.hypot(candidate.x - point.x, candidate.y - point.y) <= 22
    );
    if (handle) {
      drag.mode = "stamp";
      extendTo(key, anchor, handle);
      renderAll();
      return;
    }
  }
  const selected = item.selectedAtomId ? atomById(molecule, item.selectedAtomId) : null;
  if (selected && Math.hypot(point.x - selected.x, point.y - selected.y) <= BOND_LENGTH * 2.6) {
    // Click near the highlighted atom: add the next atom in that direction.
    drag.mode = "extend";
    drag.lastAtomId = selected.id;
    return;
  }
  // Empty space: one new atom where you pressed, placed on release.
  // Dragging never adds a chain by accident.
  drag.mode = "place";
  renderEditor(key);
}

function handlePointerMove(event, key) {
  const svg = event.currentTarget;
  const point = canvasPoint(event, svg);
  const item = editor(key);
  const molecule = item.molecule;

  if (!state.drag || state.drag.editorKey !== key) {
    // Hover: update the ghost preview and + handles.
    state.hover = { editorKey: key, point };
    renderEditor(key);
    return;
  }

  const drag = state.drag;
  drag.point = point;
  if (Math.hypot(point.x - drag.startPoint.x, point.y - drag.startPoint.y) > 6) drag.moved = true;

  if (drag.mode === "erase") {
    if (eraseAt(key, point)) renderAll();
    return;
  }

  if (drag.mode === "move-atom") {
    const atom = atomById(molecule, drag.atomId);
    if (atom) {
      const placed = snapToLattice(point);
      const occupied = molecule.atoms.some(
        (other) => other.id !== atom.id && Math.hypot(other.x - placed.x, other.y - placed.y) < 27
      );
      if (!occupied) {
        atom.x = placed.x;
        atom.y = placed.y;
        renderAll();
      }
    }
    return;
  }

  if (drag.mode === "move-molecule") {
    const dx = point.x - drag.lastPoint.x;
    const dy = point.y - drag.lastPoint.y;
    for (const atom of molecule.atoms) {
      atom.x += dx;
      atom.y += dy;
    }
    drag.lastPoint = point;
    drag.totalDelta = {
      x: (drag.totalDelta?.x ?? 0) + dx,
      y: (drag.totalDelta?.y ?? 0) + dy
    };
    renderAll();
    return;
  }

  if (drag.mode === "from-atom" || drag.mode === "extend" || drag.mode === "place") {
    // Dragging only previews: at most one atom is added, on release.
    renderEditor(key);
  }
}

function handlePointerUp(event, key) {
  if (!state.drag || state.drag.editorKey !== key) return;
  const drag = state.drag;
  const item = editor(key);
  const molecule = item.molecule;
  const point = canvasPoint(event, event.currentTarget);

  if (drag.mode === "move-molecule" && drag.totalDelta) {
    // Settle back onto the hexagonal lattice.
    const snapped = snapTranslation(drag.totalDelta.x, drag.totalDelta.y);
    const adjustX = snapped.x - drag.totalDelta.x;
    const adjustY = snapped.y - drag.totalDelta.y;
    for (const atom of molecule.atoms) {
      atom.x += adjustX;
      atom.y += adjustY;
    }
    keepInView(molecule);
  } else if (drag.mode === "place") {
    const placed = snapToLattice(drag.startPoint);
    const created = addAtom(molecule, state.element, placed.x, placed.y);
    item.selectedAtomId = created.id;
    markEdited(key);
  } else if (drag.mode === "from-atom" && drag.moved) {
    const atom = atomById(molecule, drag.atomId);
    if (atom && Math.hypot(point.x - atom.x, point.y - atom.y) > 30) {
      extendFrom(key, atom, point);
    }
  } else if (drag.mode === "extend") {
    const selected = atomById(molecule, drag.lastAtomId);
    if (selected && Math.hypot(point.x - selected.x, point.y - selected.y) > 26) {
      extendFrom(key, selected, point);
    }
  } else if (!drag.moved) {
    if (drag.mode === "bond" && drag.bond) {
      const targetBond = bondBetween(molecule, drag.bond.a, drag.bond.b);
      if (targetBond && !targetBond.aromatic) {
        cycleBond(targetBond);
        markEdited(key);
      }
    } else if (drag.mode === "from-atom") {
      const atom = atomById(molecule, drag.atomId);
      if (atom) {
        if (state.element !== atom.el) {
          // Clicking an atom with a different element selected replaces it.
          atom.el = state.element;
          atom.charge = 0;
          if (state.element !== "C" && state.element !== "N") atom.aromatic = false;
          item.selectedAtomId = atom.id;
          markEdited(key);
        } else if (
          state.lastAtomClick?.editorKey === key &&
          state.lastAtomClick.atomId === atom.id &&
          performance.now() - state.lastAtomClick.time < 450
        ) {
          // Double-click: quick-add a carbon in the freest direction.
          state.lastAtomClick = null;
          const free = freeNeighborPoints(molecule, atom);
          if (free.length) {
            const previousElement = state.element;
            state.element = "C";
            extendTo(key, atom, free[0]);
            state.element = previousElement;
          }
        } else {
          // Same element: select it for extending, or click again to stop.
          state.lastAtomClick = { editorKey: key, atomId: atom.id, time: performance.now() };
          item.selectedAtomId = item.selectedAtomId === atom.id ? null : atom.id;
        }
      }
    }
  }

  pushHistory(key, drag.before);
  state.drag = null;
  state.hover = { editorKey: key, point };
  renderAll();
}

function handlePointerLeave(key) {
  if (state.hover?.editorKey === key) {
    state.hover = null;
    renderEditor(key);
  }
}

/* ---------------- tidy / clear / presets ---------------- */

function tidy(key) {
  const item = editor(key);
  const molecule = item.molecule;
  if (!molecule.atoms.length) return;
  const before = cloneMolecule(molecule);
  snapMoleculeToLattice(molecule);
  centerMolecule(molecule);
  keepInView(molecule);
  pushHistory(key, before);
  renderAll();
}

function clearEditor(key) {
  const item = editor(key);
  const before = cloneMolecule(item.molecule);
  item.molecule.atoms = [];
  item.molecule.bonds = [];
  item.molecule.name = key === "start" ? "Starting compound" : "Target compound";
  item.nameCustom = false;
  item.selectedAtomId = null;
  pushHistory(key, before);
  setActiveEditor(key);
  renderAll();
}

function buildAtomPalette() {
  const atoms = ["C", "O", "N", "S", "P", "F", "Cl", "Br", "I"];
  $("#atomPalette").innerHTML = atoms
    .map(
      (el) =>
        `<button type="button" class="atom-chip ${el === state.element ? "active" : ""}" data-atom="${el}" style="color:${ELEMENTS[el].color}" title="${ELEMENTS[el].name}">${el}</button>`
    )
    .join("");
  $$("[data-atom]").forEach((button) => {
    button.addEventListener("click", () => setElement(button.dataset.atom));
  });
}

function buildPresetSelects() {
  const options = PRESETS.map(
    (preset) => `<option value="${preset.id}">${escapeHtml(preset.name)} · ${subscriptFormula(formulaString(preset.build()))}</option>`
  ).join("");
  for (const key of ["start", "target"]) {
    const select = $(`#${key}Preset`);
    select.innerHTML = `<option value="">Load compound…</option>${options}`;
    select.addEventListener("change", () => {
      if (!select.value) return;
      const molecule = presetById(select.value);
      setActiveEditor(key);
      setMolecule(key, molecule);
      toast(`${molecule.name} loaded into the ${key === "start" ? "starting" : "target"} canvas.`);
      select.value = "";
    });
  }
}

function renderReactionLibrary() {
  $("#reactionLibrary").innerHTML = REACTION_LIBRARY.map(
    (section) => `<article class="library-card">
      <span class="course-pill">${escapeHtml(section.course)}</span>
      <h3>${escapeHtml(section.topic)}</h3>
      <ul>${section.reactions.map((reaction) => `<li>${escapeHtml(reaction)}</li>`).join("")}</ul>
    </article>`
  ).join("");
}

/* ---------------- route results ---------------- */

function renderRoutePlaceholder() {
  $("#routeSection").innerHTML = `<div class="route-empty">
    <div class="route-empty-icon">⬡</div>
    <h2>Your route will appear here</h2>
    <p>Draw or load both compounds, then run the planner. Each step shows the intermediate, reagents, course level, and why that reaction works.</p>
  </div>`;
}

function routeSummaryText(route) {
  const start = editor("start").molecule;
  const target = editor("target").molecule;
  if (!route.length) return `${start.name} is already ${target.name}; no synthesis steps are needed.`;
  return [
    `${start.name} -> ${target.name}`,
    ...route.map(
      (step, index) =>
        `${index + 1}. ${step.name} (${step.course})\n   Reagents: ${step.reagents}\n   Why: ${step.note}${step.caution ? `\n   Caution: ${step.caution}` : ""}`
    )
  ].join("\n");
}

function renderRouteResult() {
  const result = state.routeResult;
  const section = $("#routeSection");
  if (!result) {
    renderRoutePlaceholder();
    return;
  }
  const start = editor("start").molecule;
  const target = editor("target").molecule;

  if (!result.routes.length) {
    const closest = result.closest;
    section.innerHTML = `<div class="route-header">
        <div>
          <span class="eyebrow">Planner result</span>
          <h2>No exact Orgo I/II route found within ${result.maxDepth} steps</h2>
          <p>That does not prove the synthesis is impossible. It means the current reaction graph did not reach the exact target structure before the search limit.</p>
        </div>
        <div class="route-meta"><span>${result.expansions.toLocaleString()} states explored</span><span>${result.elapsedMs} ms</span></div>
      </div>
      <div class="no-route">
        <h3>Closest intermediate reached</h3>
        <p>${closest ? `After ${closest.steps.length} step${closest.steps.length === 1 ? "" : "s"}, the closest structure was ${subscriptFormula(formulaString(closest.molecule))} with ${detectFunctionalGroups(closest.molecule).join(", ") || "no detected functional group"}.` : "No intermediate was generated."}</p>
        <p>Try increasing max steps, simplifying one structure, checking valence warnings, or choosing a target reachable by common functional-group interconversions and one-carbon homologation.</p>
      </div>`;
    return;
  }

  const route = result.routes[state.activeRouteIndex] ?? result.routes[0];
  const tabs = result.routes
    .map(
      (candidate, index) =>
        `<button type="button" class="route-tab ${index === state.activeRouteIndex ? "active" : ""}" data-route-index="${index}">Route ${index + 1} · ${candidate.length} step${candidate.length === 1 ? "" : "s"}</button>`
    )
    .join("");

  const stepsHtml = route.length
    ? route
        .map((step, index) => {
          const isFinal = index === route.length - 1;
          const intermediateName = isFinal ? target.name : `Intermediate ${index + 1}`;
          return `<article class="route-step">
            <div class="step-number">${index + 1}</div>
            <div class="intermediate-card">
              <svg class="route-molecule" data-step-index="${index}" viewBox="0 0 640 340" aria-label="${escapeHtml(intermediateName)} structure"></svg>
              <footer><strong>${escapeHtml(intermediateName)}</strong><span>${subscriptFormula(formulaString(step.molecule))} · ${detectFunctionalGroups(step.molecule).join(", ")}</span></footer>
            </div>
            <div class="step-details">
              <span class="course-pill">${escapeHtml(step.course)}</span>
              <h3>${escapeHtml(step.name)}</h3>
              <span class="reagents">${escapeHtml(step.reagents)}</span>
              <p>${escapeHtml(step.note)}</p>
              ${step.caution ? `<p class="caution"><strong>Check:</strong> ${escapeHtml(step.caution)}</p>` : ""}
            </div>
          </article>`;
        })
        .join("")
    : `<div class="no-route"><h3>Already there</h3><p>The starting and target drawings are the same molecular graph, so the shortest synthesis is zero steps.</p></div>`;

  section.innerHTML = `<div class="route-header">
      <div>
        <span class="eyebrow">Synthesis path found</span>
        <h2>${escapeHtml(start.name)} → ${escapeHtml(target.name)}</h2>
        <p>${route.length} named Orgo I/II step${route.length === 1 ? "" : "s"}. Highlighted atoms mark the main structural change in each intermediate. Stereochemistry is not encoded yet, so wedge/dash outcomes still need a separate check.</p>
      </div>
      <div class="route-meta">
        <span>${result.expansions.toLocaleString()} states explored</span>
        <span>${result.elapsedMs} ms</span>
        <span>Exact graph match</span>
      </div>
    </div>
    ${result.routes.length > 1 ? `<div class="route-tabs">${tabs}</div>` : ""}
    <div class="route-timeline">${stepsHtml}</div>
    <div class="route-actions">
      <button type="button" class="secondary-button" id="copyRouteButton">Copy route summary</button>
      <button type="button" class="secondary-button" id="downloadRouteButton">Download route JSON</button>
    </div>`;

  $$(".route-molecule").forEach((svg) => {
    const step = route[Number(svg.dataset.stepIndex)];
    renderMolecule(svg, step.molecule, {
      changedAtomIds: step.changedAtomIds,
      carbonLabels: false,
      fit: true
    });
  });
  $$("[data-route-index]").forEach((button) => {
    button.addEventListener("click", () => {
      state.activeRouteIndex = Number(button.dataset.routeIndex);
      renderRouteResult();
    });
  });
  $("#copyRouteButton")?.addEventListener("click", async () => {
    try {
      await navigator.clipboard.writeText(routeSummaryText(route));
      toast("Route summary copied.");
    } catch {
      toast("Clipboard access was blocked by the browser.");
    }
  });
  $("#downloadRouteButton")?.addEventListener("click", () => {
    const payload = {
      start: start.name,
      target: target.name,
      steps: route.map((step) => ({
        reaction: step.name,
        course: step.course,
        reagents: step.reagents,
        rationale: step.note,
        caution: step.caution,
        intermediateFormula: formulaString(step.molecule),
        functionalGroups: detectFunctionalGroups(step.molecule)
      }))
    };
    const blob = new Blob([JSON.stringify(payload, null, 2)], { type: "application/json" });
    const url = URL.createObjectURL(blob);
    const link = document.createElement("a");
    link.href = url;
    link.download = "orgopath-route.json";
    link.click();
    URL.revokeObjectURL(url);
  });
}

function runPlanner() {
  const start = editor("start").molecule;
  const target = editor("target").molecule;
  const startIssues = valenceIssues(start);
  const targetIssues = valenceIssues(target);
  if (startIssues.length || targetIssues.length) {
    toast("Fix the structure warning before planning.");
    $("#routeSection").innerHTML = `<div class="no-route">
      <h3>Structure check failed</h3>
      <p>${escapeHtml(startIssues[0] ?? targetIssues[0])}</p>
      <p>The planner only searches from one connected, valence-valid compound to another.</p>
    </div>`;
    return;
  }
  const button = $("#findRouteButton");
  button.disabled = true;
  button.querySelector("span").textContent = "Searching reaction graph…";
  setTimeout(() => {
    try {
      state.routeResult = findSynthesisRoutes(start, target, {
        maxDepth: Number($("#maxDepth").value),
        maxRoutes: 3,
        maxExpansions: 4200,
        branchingLimit: 44
      });
      state.activeRouteIndex = 0;
      renderRouteResult();
      $("#routeSection").scrollIntoView({ behavior: "smooth", block: "start" });
    } catch (error) {
      console.error(error);
      $("#routeSection").innerHTML = `<div class="no-route">
        <h3>Planner hit an unexpected structure</h3>
        <p>The reaction search stopped before producing a route. Try a preset compound or simplify one drawing, then run it again.</p>
      </div>`;
      toast("Planner stopped on an unexpected structure.");
    } finally {
      button.disabled = false;
      button.querySelector("span").textContent = "Find synthesis path";
    }
  }, 30);
}

function undo() {
  const item = editor();
  if (!item.undo.length) return;
  item.redo.push(cloneMolecule(item.molecule));
  item.molecule = item.undo.pop();
  item.selectedAtomId = null;
  renderAll();
}

function redo() {
  const item = editor();
  if (!item.redo.length) return;
  item.undo.push(cloneMolecule(item.molecule));
  item.molecule = item.redo.pop();
  item.selectedAtomId = null;
  renderAll();
}

/* ---------------- setup ---------------- */

function initialize() {
  snapMoleculeToLattice(editor("start").molecule);
  snapMoleculeToLattice(editor("target").molecule);
  centerMolecule(editor("start").molecule);
  centerMolecule(editor("target").molecule);
  buildAtomPalette();
  buildPresetSelects();
  renderReactionLibrary();
  renderRoutePlaceholder();
  renderAll();

  $$("[data-tool]").forEach((button) => {
    button.addEventListener("click", () => setTool(button.dataset.tool));
  });
  $$("[data-bond-order]").forEach((button) => {
    button.addEventListener("click", () => {
      state.bondOrder = Number(button.dataset.bondOrder);
      renderAll();
    });
  });
  $$("#ringPalette [data-ring]").forEach((button) => {
    button.addEventListener("click", () => {
      state.ring = button.dataset.ring;
      $$("#ringPalette [data-ring]").forEach((item) => item.classList.toggle("active", item === button));
      renderAll();
    });
  });
  $$("#groupPalette [data-group]").forEach((button) => {
    button.addEventListener("click", () => {
      state.group = button.dataset.group;
      $$("#groupPalette [data-group]").forEach((item) => item.classList.toggle("active", item === button));
    });
  });

  for (const key of ["start", "target"]) {
    const svg = key === "start" ? $("#startCanvas") : $("#targetCanvas");
    svg.addEventListener("pointerdown", (event) => handlePointerDown(event, key));
    svg.addEventListener("pointermove", (event) => handlePointerMove(event, key));
    svg.addEventListener("pointerup", (event) => handlePointerUp(event, key));
    svg.addEventListener("pointerleave", () => handlePointerLeave(key));
    svg.addEventListener("pointercancel", () => {
      state.drag = null;
      renderAll();
    });
    svg.addEventListener("contextmenu", (event) => {
      event.preventDefault();
      const item = editor(key);
      const before = cloneMolecule(item.molecule);
      setActiveEditor(key);
      if (eraseAt(key, canvasPoint(event, svg))) {
        pushHistory(key, before);
        renderAll();
      }
    });
    $(`#${key}Card`).addEventListener("pointerdown", () => setActiveEditor(key));
    $(`#${key}Name`).addEventListener("input", (event) => {
      editor(key).nameCustom = true;
      editor(key).molecule.name = event.target.value || (key === "start" ? "Starting compound" : "Target compound");
    });
    $(`#${key}Tidy`).addEventListener("click", () => {
      setActiveEditor(key);
      tidy(key);
    });
    $(`#${key}Clear`).addEventListener("click", () => clearEditor(key));
  }

  $("#undoButton").addEventListener("click", undo);
  $("#redoButton").addEventListener("click", redo);
  $("#carbonLabels").addEventListener("change", (event) => {
    state.carbonLabels = event.target.checked;
    renderAll();
  });
  $("#swapButton").addEventListener("click", () => {
    const start = cloneMolecule(editor("start").molecule);
    const target = cloneMolecule(editor("target").molecule);
    setMolecule("start", target);
    setMolecule("target", start);
    state.routeResult = null;
    renderRoutePlaceholder();
  });
  $("#copyButton").addEventListener("click", () => {
    setMolecule("target", editor("start").molecule);
    setActiveEditor("target");
    state.routeResult = null;
    renderRoutePlaceholder();
    toast("Starting compound copied to the target. Edit what changes.");
  });
  $("#findRouteButton").addEventListener("click", runPlanner);
  $("#libraryButton").addEventListener("click", () => $("#libraryDialog").showModal());
  $("#helpButton").addEventListener("click", () => $("#helpDialog").showModal());
  $$("[data-close-dialog]").forEach((button) => {
    button.addEventListener("click", () => button.closest("dialog").close());
  });
  $$("dialog").forEach((dialog) => {
    dialog.addEventListener("click", (event) => {
      const rect = dialog.getBoundingClientRect();
      const inside =
        event.clientX >= rect.left &&
        event.clientX <= rect.right &&
        event.clientY >= rect.top &&
        event.clientY <= rect.bottom;
      if (!inside) dialog.close();
    });
  });

  document.addEventListener("keydown", (event) => {
    const tag = document.activeElement?.tagName;
    if (tag === "INPUT" || tag === "SELECT" || tag === "TEXTAREA") return;
    const key = event.key.toLowerCase();
    if ((event.metaKey || event.ctrlKey) && key === "z") {
      event.preventDefault();
      if (event.shiftKey) redo();
      else undo();
      return;
    }
    if ((event.metaKey || event.ctrlKey) && key === "y") {
      event.preventDefault();
      redo();
      return;
    }
    if (event.key === "Escape") {
      editor().selectedAtomId = null;
      state.hover = null;
      renderAll();
      return;
    }
    if (event.key === "Delete" || event.key === "Backspace") {
      const item = editor();
      if (item.selectedAtomId) {
        event.preventDefault();
        const before = cloneMolecule(item.molecule);
        removeAtom(item.molecule, item.selectedAtomId);
        item.selectedAtomId = null;
        markEdited(state.activeEditor);
        pushHistory(state.activeEditor, before);
        renderAll();
      }
      return;
    }
    const shortcuts = { d: "draw", r: "ring", g: "group", e: "erase", v: "move" };
    if (shortcuts[key] && !event.metaKey && !event.ctrlKey && !event.altKey) setTool(shortcuts[key]);
    const elementKeys = { c: "C", o: "O", n: "N", s: "S", p: "P", f: "F", i: "I", b: "Br", l: "Cl" };
    if (elementKeys[key] && !event.metaKey && !event.ctrlKey && !event.altKey) setElement(elementKeys[key]);
    if (["1", "2", "3"].includes(key)) {
      state.bondOrder = Number(key);
      renderAll();
    }
  });
}

initialize();
