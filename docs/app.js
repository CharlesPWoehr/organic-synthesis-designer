import {
  ELEMENTS,
  EXAMPLE_ROUTES,
  PRESETS,
  REACTION_LIBRARY,
  addAtom,
  addBond,
  attachGroup,
  atomById,
  bondBetween,
  canonicalKey,
  cloneMolecule,
  degreesUnsaturation,
  describeDifference,
  detectFunctionalGroups,
  findSynthesisRoutes,
  formulaString,
  isIsomorphic,
  molecularWeight,
  neighbors,
  presetById,
  removeAtom,
  removeBond,
  valenceIssues
} from "./chemistry.js";

const SVG_NS = "http://www.w3.org/2000/svg";
const VIEW = { width: 640, height: 420 };
const LATTICE = { originX: 52, originY: 46, dx: 40, dy: 34.64 };

const state = {
  activeEditor: "start",
  tool: "draw",
  atom: "O",
  bondOrder: "1",
  ring: "benzene",
  group: "OH",
  carbonLabels: false,
  editors: {
    start: { molecule: presetById("butan-1-ol"), undo: [], redo: [], selectedAtomId: null },
    target: { molecule: presetById("butanoic-acid"), undo: [], redo: [], selectedAtomId: null }
  },
  routeResult: null,
  activeRouteIndex: 0,
  drag: null
};

const $ = (selector) => document.querySelector(selector);
const $$ = (selector) => [...document.querySelectorAll(selector)];

const toolHints = {
  draw: "Drag across lattice points to draw a carbon skeleton. Click a bond to cycle its order.",
  atom: "Pick an element, then click a lattice point to place it or click an atom to replace it. With an atom selected, click a neighboring point to attach it.",
  bond: "Click a bond to apply the selected order, or click two atoms to connect them.",
  ring: "Click the canvas to stamp the selected ring onto the hexagonal lattice.",
  group: "Click an atom to attach the selected functional group.",
  move: "Drag an atom to another lattice point. Bonds follow automatically.",
  erase: "Click an atom or bond to erase it."
};

function editor(key = state.activeEditor) {
  return state.editors[key];
}

function cloneForHistory(molecule) {
  return cloneMolecule(molecule);
}

function moleculeChanged(before, after) {
  return JSON.stringify(before) !== JSON.stringify(after);
}

function pushHistory(key, before) {
  const item = editor(key);
  if (!moleculeChanged(before, item.molecule)) return false;
  item.undo.push(before);
  if (item.undo.length > 70) item.undo.shift();
  item.redo = [];
  return true;
}

function commit(key, mutator) {
  const item = editor(key);
  const before = cloneForHistory(item.molecule);
  mutator(item.molecule);
  if (pushHistory(key, before)) {
    renderAll();
    return true;
  }
  return false;
}

function setMolecule(key, molecule, { record = true } = {}) {
  const item = editor(key);
  const before = cloneForHistory(item.molecule);
  item.molecule = cloneMolecule(molecule);
  item.selectedAtomId = null;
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

function latticePoints() {
  const points = [];
  for (let row = 0; row < 11; row += 1) {
    const y = LATTICE.originY + row * LATTICE.dy;
    const offset = row % 2 ? LATTICE.dx / 2 : 0;
    for (let col = 0; col < 14; col += 1) {
      const x = LATTICE.originX + offset + col * LATTICE.dx;
      if (x <= VIEW.width - 34 && y <= VIEW.height - 30) points.push({ x, y, row, col });
    }
  }
  return points;
}

function snapToLattice(point) {
  let best = null;
  let bestDistance = Infinity;
  for (const candidate of latticePoints()) {
    const distance = Math.hypot(candidate.x - point.x, candidate.y - point.y);
    if (distance < bestDistance) {
      best = candidate;
      bestDistance = distance;
    }
  }
  return { ...best, distance: bestDistance };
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

function drawHexBackground(svg, patternId) {
  const defs = svgElement("defs");
  const pattern = svgElement("pattern", {
    id: patternId,
    width: 40,
    height: 69.28,
    patternUnits: "userSpaceOnUse"
  });
  const path = svgElement("path", {
    d: "M20 0 L40 11.55 L40 34.64 L20 46.19 L0 34.64 L0 11.55 Z M20 46.19 L40 57.74 L40 80.83 L20 92.38 L0 80.83 L0 57.74 Z",
    fill: "none",
    stroke: "#e7dcc8",
    "stroke-width": 1
  });
  pattern.append(path);
  defs.append(pattern);
  svg.append(defs);
  svg.append(svgElement("rect", { x: 0, y: 0, width: VIEW.width, height: VIEW.height, fill: `url(#${patternId})` }));
  for (const point of latticePoints()) {
    svg.append(svgElement("circle", { cx: point.x, cy: point.y, r: 2.1, class: "lattice-point" }));
  }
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

function renderMolecule(svg, molecule, options = {}) {
  const {
    interactive = false,
    editorKey = null,
    selectedAtomId = null,
    changedAtomIds = [],
    carbonLabels = state.carbonLabels,
    fit = false,
    patternId = `hex-${Math.random().toString(36).slice(2)}`
  } = options;
  svg.innerHTML = "";
  svg.setAttribute("viewBox", `0 0 ${VIEW.width} ${VIEW.height}`);
  drawHexBackground(svg, patternId);

  const group = svgElement("g", fit ? { transform: fitTransform(molecule) } : {});
  svg.append(group);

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
    const shortenA = atomNeedsLabel(a, molecule, carbonLabels) ? 15 : 2;
    const shortenB = atomNeedsLabel(b, molecule, carbonLabels) ? 15 : 2;
    const shorten = Math.max(shortenA, shortenB);
    const offsets = bond.aromatic ? [0] : bond.order === 2 ? [-4.2, 4.2] : bond.order === 3 ? [-6, 0, 6] : [0];
    for (const offset of offsets) {
      const coords = bondLineCoordinates(a, b, offset, shorten);
      group.append(
        svgElement("line", {
          ...coords,
          class: "bond",
          "stroke-width": bond.order === 1 ? 4 : 3.2
        })
      );
    }
    if (interactive) {
      const hit = svgElement("line", {
        x1: a.x,
        y1: a.y,
        x2: b.x,
        y2: b.y,
        class: "bond-hit",
        "data-bond-a": bond.a,
        "data-bond-b": bond.b,
        "data-editor": editorKey
      });
      group.append(hit);
    }
  }

  for (const atom of molecule.atoms) {
    if (selectedAtomId === atom.id) {
      group.append(svgElement("circle", { cx: atom.x, cy: atom.y, r: 25, class: "selected-ring" }));
    }
    if (atomNeedsLabel(atom, molecule, carbonLabels)) {
      const label = svgElement("text", {
        x: atom.x,
        y: atom.y + 1,
        class: "atom-label",
        fill: ELEMENTS[atom.el]?.color ?? "#172033"
      });
      label.textContent = atom.el + (atom.charge ? (atom.charge > 0 ? "⁺" : "⁻") : "");
      group.append(label);
    } else {
      group.append(svgElement("circle", { cx: atom.x, cy: atom.y, r: 3.6, class: "carbon-dot" }));
    }
    if (interactive) {
      group.append(
        svgElement("circle", {
          cx: atom.x,
          cy: atom.y,
          r: 24,
          class: "atom-hit",
          "data-atom-id": atom.id,
          "data-editor": editorKey
        })
      );
    }
  }

  if (state.drag?.editorKey === editorKey && state.drag.ghostPoint && state.drag.lastAtomId) {
    const last = atomById(molecule, state.drag.lastAtomId);
    if (last) {
      group.append(
        svgElement("line", {
          x1: last.x,
          y1: last.y,
          x2: state.drag.ghostPoint.x,
          y2: state.drag.ghostPoint.y,
          class: "ghost-bond"
        })
      );
    }
  }
}

function renderEditor(key) {
  const item = editor(key);
  const molecule = item.molecule;
  const svg = key === "start" ? $("#startCanvas") : $("#targetCanvas");
  renderMolecule(svg, molecule, {
    interactive: true,
    editorKey: key,
    selectedAtomId: item.selectedAtomId,
    patternId: `${key}HexPattern`
  });

  const formula = molecule.atoms.length ? formulaString(molecule) : "—";
  $(`#${key}Formula`).textContent = subscriptFormula(formula);
  const nameInput = $(`#${key}Name`);
  if (document.activeElement !== nameInput) nameInput.value = molecule.name;
  $(`#${key}Stats`).innerHTML = molecule.atoms.length
    ? `<span><strong>${molecularWeight(molecule).toFixed(1)}</strong> g/mol</span>
       <span><strong>${degreesUnsaturation(molecule)}</strong> DBE</span>
       <span><strong>${molecule.atoms.length}</strong> heavy atoms</span>`
    : "<span>Empty canvas</span>";
  const groups = detectFunctionalGroups(molecule);
  $(`#${key}Groups`).innerHTML = groups.map((group) => `<span class="group-tag">${escapeHtml(group)}</span>`).join("");
  const issues = valenceIssues(molecule);
  const validation = $(`#${key}Validation`);
  validation.textContent = issues.length ? issues[0] : "Structure looks chemically valid.";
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
  $$("[data-active-editor]").forEach((button) => {
    button.classList.toggle("active", button.dataset.activeEditor === state.activeEditor);
  });
  $$("[data-tool]").forEach((button) => button.classList.toggle("active", button.dataset.tool === state.tool));
  $("#atomPanel").classList.toggle("visible", state.tool === "atom");
  $("#bondPanel").classList.toggle("visible", state.tool === "bond" || state.tool === "draw");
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
  state.activeEditor = key;
  renderAll();
}

function setTool(tool) {
  state.tool = tool;
  renderToolbar();
}

function canvasPoint(event, svg) {
  const rect = svg.getBoundingClientRect();
  return {
    x: ((event.clientX - rect.left) / rect.width) * VIEW.width,
    y: ((event.clientY - rect.top) / rect.height) * VIEW.height
  };
}

function nearestAtom(molecule, point, maxDistance = 27) {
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

function nearestBond(molecule, point, maxDistance = 13) {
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

function ensureAtomAt(molecule, point, el = "C") {
  const existing = nearestAtom(molecule, point, 24);
  if (existing) return existing;
  return addAtom(molecule, el, point.x, point.y);
}

function cycleBond(bond) {
  if (bond.aromatic) return;
  bond.order = bond.order >= 3 ? 1 : bond.order + 1;
}

function stampRing(molecule, center, ringType) {
  const size = ringType === "cyclopentane" ? 5 : 6;
  const radius = size === 5 ? 46 : 52;
  const aromatic = ringType === "benzene";
  const ids = [];
  for (let i = 0; i < size; i += 1) {
    const angle = -Math.PI / 2 + (i / size) * Math.PI * 2;
    const point = {
      x: center.x + Math.cos(angle) * radius,
      y: center.y + Math.sin(angle) * radius
    };
    const existing = nearestAtom(molecule, point, 20);
    const atom = existing ?? addAtom(molecule, "C", point.x, point.y, { aromatic });
    if (aromatic) {
      atom.el = "C";
      atom.aromatic = true;
    }
    ids.push(atom.id);
  }
  for (let i = 0; i < size; i += 1) {
    const order = ringType === "cyclohexene" && i === 0 ? 2 : 1;
    addBond(molecule, ids[i], ids[(i + 1) % size], order, aromatic);
  }
  return ids[0];
}

function handlePointerDown(event, key) {
  const svg = event.currentTarget;
  const item = editor(key);
  const molecule = item.molecule;
  const point = canvasPoint(event, svg);
  const snapped = snapToLattice(point);
  const atom = nearestAtom(molecule, point, 28);
  const bond = atom ? null : nearestBond(molecule, point, 14);
  setActiveEditor(key);
  svg.setPointerCapture?.(event.pointerId);

  state.drag = {
    editorKey: key,
    startPoint: point,
    before: cloneForHistory(molecule),
    moved: false,
    lastAtomId: null,
    ghostPoint: null,
    atomId: atom?.id ?? null,
    bond: bond ? { a: bond.a, b: bond.b } : null
  };

  if (state.tool === "draw") {
    if (bond && !atom) return;
    const startAtom = atom ?? ensureAtomAt(molecule, snapped, "C");
    item.selectedAtomId = startAtom.id;
    state.drag.lastAtomId = startAtom.id;
    renderAll();
    return;
  }

  if (state.tool === "move" && atom) {
    item.selectedAtomId = atom.id;
    state.drag.lastAtomId = atom.id;
    renderAll();
    return;
  }

  // Click-based tools are applied on pointerup so a drag does not accidentally edit.
}

function handlePointerMove(event, key) {
  if (!state.drag || state.drag.editorKey !== key) return;
  const svg = event.currentTarget;
  const item = editor(key);
  const molecule = item.molecule;
  const point = canvasPoint(event, svg);
  const snapped = snapToLattice(point);
  if (Math.hypot(point.x - state.drag.startPoint.x, point.y - state.drag.startPoint.y) > 5) {
    state.drag.moved = true;
  }

  if (state.tool === "draw" && state.drag.lastAtomId) {
    const last = atomById(molecule, state.drag.lastAtomId);
    if (!last) return;
    state.drag.ghostPoint = snapped;
    const distance = Math.hypot(snapped.x - last.x, snapped.y - last.y);
    if (distance >= 30 && distance <= 66) {
      const existing = nearestAtom(molecule, snapped, 24);
      if (existing && existing.id !== last.id) {
        const order = state.bondOrder === "cycle" ? 1 : Number(state.bondOrder);
        addBond(molecule, last.id, existing.id, order);
        state.drag.lastAtomId = existing.id;
        item.selectedAtomId = existing.id;
      } else if (!existing) {
        const created = addAtom(molecule, "C", snapped.x, snapped.y);
        const order = state.bondOrder === "cycle" ? 1 : Number(state.bondOrder);
        addBond(molecule, last.id, created.id, order);
        state.drag.lastAtomId = created.id;
        item.selectedAtomId = created.id;
      }
    }
    renderAll();
    return;
  }

  if (state.tool === "move" && state.drag.lastAtomId) {
    const atom = atomById(molecule, state.drag.lastAtomId);
    if (atom) {
      atom.x = snapped.x;
      atom.y = snapped.y;
      renderAll();
    }
  }
}

function handlePointerUp(event, key) {
  if (!state.drag || state.drag.editorKey !== key) return;
  const drag = state.drag;
  const item = editor(key);
  const molecule = item.molecule;
  const point = canvasPoint(event, event.currentTarget);
  const snapped = snapToLattice(point);
  const atom = nearestAtom(molecule, point, 28);
  const bond = atom ? null : nearestBond(molecule, point, 14);

  if (!drag.moved) {
    if (state.tool === "draw" && drag.bond) {
      const targetBond = bondBetween(molecule, drag.bond.a, drag.bond.b);
      if (targetBond) cycleBond(targetBond);
    } else if (state.tool === "bond") {
      if (bond) {
        if (state.bondOrder === "cycle") cycleBond(bond);
        else if (!bond.aromatic) bond.order = Number(state.bondOrder);
      } else if (atom) {
        if (item.selectedAtomId && item.selectedAtomId !== atom.id) {
          const order = state.bondOrder === "cycle" ? 1 : Number(state.bondOrder);
          addBond(molecule, item.selectedAtomId, atom.id, order);
          item.selectedAtomId = atom.id;
        } else {
          item.selectedAtomId = atom.id;
        }
      }
    } else if (state.tool === "atom") {
      if (atom) {
        atom.el = state.atom;
        if (state.atom !== "C" && state.atom !== "N") atom.aromatic = false;
        item.selectedAtomId = atom.id;
      } else {
        const selected = item.selectedAtomId ? atomById(molecule, item.selectedAtomId) : null;
        const created = addAtom(molecule, state.atom, snapped.x, snapped.y);
        if (selected && Math.hypot(selected.x - snapped.x, selected.y - snapped.y) <= 68) {
          addBond(molecule, selected.id, created.id, 1);
        }
        item.selectedAtomId = created.id;
      }
    } else if (state.tool === "ring") {
      item.selectedAtomId = stampRing(molecule, snapped, state.ring);
    } else if (state.tool === "group") {
      const parent = atom ?? ensureAtomAt(molecule, snapped, "C");
      const first = attachGroup(molecule, parent.id, state.group);
      item.selectedAtomId = first?.id ?? parent.id;
    } else if (state.tool === "erase") {
      if (atom) {
        removeAtom(molecule, atom.id);
        if (item.selectedAtomId === atom.id) item.selectedAtomId = null;
      } else if (bond) {
        removeBond(molecule, bond.a, bond.b);
      }
    } else if (atom) {
      item.selectedAtomId = atom.id;
    }
  }

  pushHistory(key, drag.before);
  state.drag = null;
  renderAll();
}

function buildAtomPalette() {
  const atoms = ["C", "O", "N", "S", "P", "F", "Cl", "Br", "I"];
  $("#atomPalette").innerHTML = atoms
    .map(
      (el) =>
        `<button type="button" class="atom-chip ${el === state.atom ? "active" : ""}" data-atom="${el}" style="color:${ELEMENTS[el].color}" title="${ELEMENTS[el].name}">${el}</button>`
    )
    .join("");
  $$("[data-atom]").forEach((button) => {
    button.addEventListener("click", () => {
      state.atom = button.dataset.atom;
      $$("[data-atom]").forEach((item) => item.classList.toggle("active", item === button));
    });
  });
}

function renderPresets(filter = "") {
  const query = filter.trim().toLowerCase();
  const matches = PRESETS.filter(
    (preset) => !query || `${preset.name} ${preset.tags}`.toLowerCase().includes(query)
  );
  $("#presetList").innerHTML = matches.length
    ? matches
        .map((preset) => {
          const molecule = preset.build();
          return `<button type="button" class="preset-button" data-preset="${preset.id}">
            <span><strong>${escapeHtml(preset.name)}</strong><small>${escapeHtml(preset.tags)}</small></span>
            <span>${subscriptFormula(formulaString(molecule))}</span>
          </button>`;
        })
        .join("")
    : '<p class="hint">No preset matches that search.</p>';
  $$("[data-preset]").forEach((button) => {
    button.addEventListener("click", () => {
      const molecule = presetById(button.dataset.preset);
      setMolecule(state.activeEditor, molecule);
      toast(`${molecule.name} loaded into the ${state.activeEditor} canvas.`);
    });
  });
}

function renderExamples() {
  $("#exampleStrip").innerHTML = EXAMPLE_ROUTES.map(
    (example) => `<button type="button" class="example-button" data-example="${example.id}">
      <strong>${escapeHtml(example.title)}</strong>
      <small>${escapeHtml(example.detail)}</small>
    </button>`
  ).join("");
  $$("[data-example]").forEach((button) => {
    button.addEventListener("click", () => {
      const example = EXAMPLE_ROUTES.find((item) => item.id === button.dataset.example);
      setMolecule("start", presetById(example.start));
      setMolecule("target", presetById(example.target));
      state.routeResult = null;
      renderRoutePlaceholder();
      toast("Example loaded. Run the planner when ready.");
    });
  });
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

function renderRoutePlaceholder() {
  $("#routeSection").innerHTML = `<div class="route-empty">
    <div class="route-empty-icon">⬡</div>
    <h2>Your route will appear here</h2>
    <p>Try an example above, edit either structure, then run the planner. Each step shows the intermediate, reagents, course level, and why that reaction works.</p>
  </div>`;
  $("#inspectorTitle").textContent = "Route logic";
  $("#inspectorContent").innerHTML = `<p>The planner compares carbon count, formula, functional groups, bond orders, and exact molecular graph structure.</p>
    <ul class="check-list">
      <li>Only Orgo I/II named reactions</li>
      <li>Exact target graph match</li>
      <li>Selectivity cautions included</li>
      <li>No black-box reagent guesses</li>
    </ul>`;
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
    $("#inspectorTitle").textContent = "Why no route?";
    $("#inspectorContent").innerHTML = `<p>The search is exact about structure but intentionally limited to undergraduate reactions and common methyl/ethyl carbon-building steps.</p>
      <ul class="check-list">
        <li>Check disconnected fragments</li>
        <li>Check aromatic vs. Kekulé drawing</li>
        <li>Increase max steps for longer routes</li>
        <li>Try a preset to verify the planner</li>
      </ul>`;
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
              <svg class="route-molecule" data-step-index="${index}" viewBox="0 0 640 420" aria-label="${escapeHtml(intermediateName)} structure"></svg>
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
        <p>${route.length} named Orgo I/II step${route.length === 1 ? "" : "s"}. Highlighted atoms mark the main structural change in each intermediate.</p>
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
      fit: true,
      patternId: `routeHex-${svg.dataset.stepIndex}-${state.activeRouteIndex}`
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

  $("#inspectorTitle").textContent = "Route confidence";
  $("#inspectorContent").innerHTML = `<p>The final intermediate is graph-isomorphic to your target: same atoms, connectivity, bond orders, aromaticity, and implicit hydrogens.</p>
    <ul class="check-list">
      <li>${route.length} step${route.length === 1 ? "" : "s"} in selected route</li>
      <li>${[...new Set(route.map((step) => step.course))].join(" + ") || "No reaction needed"}</li>
      <li>Reagents shown for every step</li>
      <li>Regio/stereo cautions flagged</li>
    </ul>
    <p>Stereochemistry is not encoded in this version, so wedge/dash outcomes still need a separate check.</p>`;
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
  item.redo.push(cloneForHistory(item.molecule));
  item.molecule = item.undo.pop();
  item.selectedAtomId = null;
  renderAll();
}

function redo() {
  const item = editor();
  if (!item.redo.length) return;
  item.undo.push(cloneForHistory(item.molecule));
  item.molecule = item.redo.pop();
  item.selectedAtomId = null;
  renderAll();
}

function initialize() {
  buildAtomPalette();
  renderPresets();
  renderExamples();
  renderReactionLibrary();
  renderAll();

  $$("[data-active-editor]").forEach((button) => {
    button.addEventListener("click", () => setActiveEditor(button.dataset.activeEditor));
  });
  $$("[data-tool]").forEach((button) => {
    button.addEventListener("click", () => setTool(button.dataset.tool));
  });
  $$("#bondPalette [data-bond-order]").forEach((button) => {
    button.addEventListener("click", () => {
      state.bondOrder = button.dataset.bondOrder;
      $$("#bondPalette [data-bond-order]").forEach((item) => item.classList.toggle("active", item === button));
    });
  });
  $$("#ringPalette [data-ring]").forEach((button) => {
    button.addEventListener("click", () => {
      state.ring = button.dataset.ring;
      $$("#ringPalette [data-ring]").forEach((item) => item.classList.toggle("active", item === button));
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
    svg.addEventListener("pointercancel", () => {
      state.drag = null;
      renderAll();
    });
    $(`#${key}Card`).addEventListener("click", () => setActiveEditor(key));
    $(`#${key}Name`).addEventListener("input", (event) => {
      editor(key).molecule.name = event.target.value || (key === "start" ? "Starting compound" : "Target compound");
      renderDifference();
    });
  }

  $("#presetSearch").addEventListener("input", (event) => renderPresets(event.target.value));
  $("#undoButton").addEventListener("click", undo);
  $("#redoButton").addEventListener("click", redo);
  $("#clearButton").addEventListener("click", () => {
    commit(state.activeEditor, (molecule) => {
      molecule.atoms = [];
      molecule.bonds = [];
      molecule.name = state.activeEditor === "start" ? "Starting compound" : "Target compound";
    });
    editor().selectedAtomId = null;
    renderAll();
  });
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
    if (event.key === "Tab") {
      event.preventDefault();
      setActiveEditor(state.activeEditor === "start" ? "target" : "start");
      return;
    }
    const shortcuts = { d: "draw", a: "atom", b: "bond", r: "ring", g: "group", v: "move", e: "erase" };
    if (shortcuts[key]) setTool(shortcuts[key]);
    if (["1", "2", "3"].includes(key)) {
      state.bondOrder = key;
      $$("#bondPalette [data-bond-order]").forEach((button) =>
        button.classList.toggle("active", button.dataset.bondOrder === key)
      );
    }
  });
}

initialize();
