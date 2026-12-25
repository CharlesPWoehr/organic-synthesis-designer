// OrgoPath chemistry core: molecular graphs, Orgo I/II transformations, and route search.
// The model is intentionally transparent: every planner step is a named undergraduate
// reaction with reagents and a short rationale. It is a learning/design tool, not a
// substitute for checking a full experimental procedure.

export const ELEMENTS = {
  C: { name: "Carbon", color: "#172033", valence: 4, mass: 12.011 },
  O: { name: "Oxygen", color: "#d92d20", valence: 2, mass: 15.999 },
  N: { name: "Nitrogen", color: "#175cd3", valence: 3, mass: 14.007 },
  S: { name: "Sulfur", color: "#b54708", valence: 2, mass: 32.06 },
  P: { name: "Phosphorus", color: "#93370d", valence: 5, mass: 30.974 },
  F: { name: "Fluorine", color: "#027a48", valence: 1, mass: 18.998 },
  Cl: { name: "Chlorine", color: "#027a48", valence: 1, mass: 35.45 },
  Br: { name: "Bromine", color: "#912018", valence: 1, mass: 79.904 },
  I: { name: "Iodine", color: "#6941c6", valence: 1, mass: 126.9 },
  H: { name: "Hydrogen", color: "#667085", valence: 1, mass: 1.008 }
};

export const HALOGENS = new Set(["F", "Cl", "Br", "I"]);
let nextId = 1;

export function makeAtom(el, x = 0, y = 0, options = {}) {
  return {
    id: options.id ?? `a${nextId++}`,
    el,
    x,
    y,
    charge: options.charge ?? 0,
    aromatic: Boolean(options.aromatic)
  };
}

export function makeMolecule(name = "Untitled compound", atoms = [], bonds = []) {
  return { name, atoms, bonds };
}

export function cloneMolecule(mol) {
  return {
    name: mol.name,
    atoms: mol.atoms.map((atom) => ({ ...atom })),
    bonds: mol.bonds.map((bond) => ({ ...bond }))
  };
}

export function atomById(mol, id) {
  return mol.atoms.find((atom) => atom.id === id);
}

export function neighbors(mol, id) {
  const out = [];
  for (const bond of mol.bonds) {
    if (bond.a === id) out.push({ atom: atomById(mol, bond.b), bond });
    if (bond.b === id) out.push({ atom: atomById(mol, bond.a), bond });
  }
  return out.filter((entry) => entry.atom);
}

export function bondBetween(mol, a, b) {
  return mol.bonds.find(
    (bond) => (bond.a === a && bond.b === b) || (bond.a === b && bond.b === a)
  );
}

export function addAtom(mol, el, x, y, options = {}) {
  const atom = makeAtom(el, x, y, options);
  mol.atoms.push(atom);
  return atom;
}

export function addBond(mol, a, b, order = 1, aromatic = false) {
  const existing = bondBetween(mol, a, b);
  if (existing) {
    existing.order = order;
    existing.aromatic = aromatic;
    return existing;
  }
  const bond = { a, b, order, aromatic };
  mol.bonds.push(bond);
  return bond;
}

export function removeAtom(mol, id) {
  mol.atoms = mol.atoms.filter((atom) => atom.id !== id);
  mol.bonds = mol.bonds.filter((bond) => bond.a !== id && bond.b !== id);
}

export function removeBond(mol, a, b) {
  mol.bonds = mol.bonds.filter(
    (bond) => !((bond.a === a && bond.b === b) || (bond.a === b && bond.b === a))
  );
}

export function componentIds(mol, startId, blockedBond = null) {
  const seen = new Set([startId]);
  const stack = [startId];
  while (stack.length) {
    const id = stack.pop();
    for (const { atom, bond } of neighbors(mol, id)) {
      if (
        blockedBond &&
        ((bond.a === blockedBond[0] && bond.b === blockedBond[1]) ||
          (bond.a === blockedBond[1] && bond.b === blockedBond[0]))
      ) {
        continue;
      }
      if (!seen.has(atom.id)) {
        seen.add(atom.id);
        stack.push(atom.id);
      }
    }
  }
  return seen;
}

export function removeSubtreeBeyond(mol, keepId, removeRootId) {
  const ids = componentIds(mol, removeRootId, [keepId, removeRootId]);
  mol.atoms = mol.atoms.filter((atom) => !ids.has(atom.id));
  mol.bonds = mol.bonds.filter((bond) => !ids.has(bond.a) && !ids.has(bond.b));
  return ids;
}

export function bondOrderSum(mol, id) {
  return neighbors(mol, id).reduce(
    (sum, { bond }) => sum + (bond.aromatic ? 1.5 : bond.order),
    0
  );
}

export function implicitHydrogens(mol, atom) {
  if (!atom || atom.el === "H") return 0;
  const used = bondOrderSum(mol, atom.id);
  let valence = ELEMENTS[atom.el]?.valence ?? 0;
  if (atom.el === "N" && atom.charge > 0) valence = 4;
  if (atom.el === "O" && atom.charge < 0) valence = 1;
  if (atom.el === "S" && used > 2) valence = 6;
  if (atom.el === "P" && used > 3) valence = 5;
  return Math.max(0, Math.round(valence - used));
}

export function formulaCounts(mol) {
  const counts = {};
  for (const atom of mol.atoms) {
    counts[atom.el] = (counts[atom.el] ?? 0) + 1;
    const hydrogens = implicitHydrogens(mol, atom);
    if (hydrogens) counts.H = (counts.H ?? 0) + hydrogens;
  }
  return counts;
}

export function formulaString(mol) {
  const counts = formulaCounts(mol);
  const order = ["C", "H", ...Object.keys(counts).filter((el) => !["C", "H"].includes(el)).sort()];
  return order
    .filter((el) => counts[el])
    .map((el) => `${el}${counts[el] > 1 ? counts[el] : ""}`)
    .join("");
}

export function molecularWeight(mol) {
  const counts = formulaCounts(mol);
  return Object.entries(counts).reduce(
    (sum, [el, count]) => sum + (ELEMENTS[el]?.mass ?? 0) * count,
    0
  );
}

export function degreesUnsaturation(mol) {
  const counts = formulaCounts(mol);
  const halogens = [...HALOGENS].reduce((sum, el) => sum + (counts[el] ?? 0), 0);
  const value = ((counts.C ?? 0) * 2 + 2 + (counts.N ?? 0) - (counts.H ?? 0) - halogens) / 2;
  return Math.max(0, Math.round(value * 10) / 10);
}

export function connectedComponents(mol) {
  const unseen = new Set(mol.atoms.map((atom) => atom.id));
  const components = [];
  while (unseen.size) {
    const first = [...unseen][0];
    const ids = componentIds(mol, first);
    ids.forEach((id) => unseen.delete(id));
    components.push(ids);
  }
  return components;
}

export function valenceIssues(mol) {
  const issues = [];
  if (!mol.atoms.length) return ["Draw at least one atom."];
  if (connectedComponents(mol).length > 1) {
    issues.push("The drawing has disconnected fragments. A synthesis step should start from one compound.");
  }
  for (const atom of mol.atoms) {
    const used = bondOrderSum(mol, atom.id);
    let max = ELEMENTS[atom.el]?.valence ?? 0;
    if (atom.el === "N" && atom.charge > 0) max = 4;
    if (atom.el === "S") max = 6;
    if (atom.el === "P") max = 5;
    if (used > max + 0.01) {
      issues.push(`${atom.el} near (${Math.round(atom.x)}, ${Math.round(atom.y)}) has too many bonds.`);
    }
    if (atom.aromatic && atom.el === "C" && neighbors(mol, atom.id).length > 3) {
      issues.push("An aromatic carbon has too many substituents.");
    }
  }
  return [...new Set(issues)];
}

function isCarbonylCarbon(mol, atom) {
  return (
    atom?.el === "C" &&
    neighbors(mol, atom.id).some(({ atom: other, bond }) => other.el === "O" && bond.order === 2)
  );
}

function carbonylKind(mol, carbon) {
  if (!isCarbonylCarbon(mol, carbon)) return null;
  const ns = neighbors(mol, carbon.id);
  const single = ns.filter(({ bond }) => bond.order === 1 && !bond.aromatic);
  if (single.some(({ atom }) => atom.el === "Cl")) return "acid chloride";
  if (single.some(({ atom }) => atom.el === "N")) return "amide";
  const oxygen = single.find(({ atom }) => atom.el === "O")?.atom;
  if (oxygen) return neighbors(mol, oxygen.id).length > 1 ? "ester" : "carboxylic acid";
  const carbonNeighbors = single.filter(({ atom }) => atom.el === "C");
  return carbonNeighbors.length >= 2 ? "ketone" : "aldehyde";
}

export function detectFunctionalGroups(mol) {
  const groups = new Set();
  for (const atom of mol.atoms) {
    const ns = neighbors(mol, atom.id);
    if (atom.aromatic && atom.el === "C") groups.add("arene");
    if (atom.el === "C") {
      const kind = carbonylKind(mol, atom);
      if (kind) groups.add(kind);
      if (ns.some(({ atom: other, bond }) => other.el === "C" && bond.order === 2 && !bond.aromatic)) {
        groups.add("alkene");
      }
      if (ns.some(({ atom: other, bond }) => other.el === "C" && bond.order === 3)) {
        groups.add("alkyne");
      }
      if (ns.some(({ atom: other, bond }) => other.el === "N" && bond.order === 3)) {
        groups.add("nitrile");
      }
      if (
        !atom.aromatic &&
        !isCarbonylCarbon(mol, atom) &&
        ns.some(({ atom: other }) => HALOGENS.has(other.el))
      ) {
        groups.add("alkyl halide");
      }
      const singleOxygens = ns.filter(
        ({ atom: other, bond }) => other.el === "O" && bond.order === 1
      );
      if (singleOxygens.length >= 2 && !kind) groups.add("acetal");
    }
    if (atom.el === "O") {
      if (ns.length === 1 && ns[0].bond.order === 1) {
        const attached = ns[0].atom;
        if (attached.aromatic) groups.add("phenol");
        else if (!isCarbonylCarbon(mol, attached)) groups.add("alcohol");
      }
      if (
        ns.length === 2 &&
        ns.every(({ atom: other, bond }) => other.el === "C" && bond.order === 1) &&
        !ns.some(({ atom: other }) => isCarbonylCarbon(mol, other))
      ) {
        const [a, b] = ns.map(({ atom: other }) => other);
        groups.add(bondBetween(mol, a.id, b.id) ? "epoxide" : "ether");
      }
    }
    if (atom.el === "N") {
      const oxygens = ns.filter(({ atom: other }) => other.el === "O");
      if (oxygens.length >= 2) groups.add("nitro");
      else if (!ns.some(({ bond }) => bond.order === 3)) {
        const attachedCarbonyl = ns.some(({ atom: other }) => isCarbonylCarbon(mol, other));
        if (!attachedCarbonyl) {
          groups.add(ns.some(({ atom: other }) => other.aromatic) ? "aniline" : "amine");
        }
      }
    }
    if (atom.el === "S" && ns.length === 1 && ns[0].atom.el === "C") groups.add("thiol");
  }
  if (!groups.size && mol.atoms.some((atom) => atom.el === "C")) groups.add("alkane");
  return [...groups].sort();
}

export function carbonClass(mol, carbon) {
  const carbonNeighbors = neighbors(mol, carbon.id).filter(({ atom }) => atom.el === "C").length;
  return Math.min(3, carbonNeighbors);
}

function atomLabel(mol, atom) {
  return [
    atom.el,
    atom.aromatic ? "ar" : "al",
    atom.charge,
    neighbors(mol, atom.id).length,
    implicitHydrogens(mol, atom)
  ].join(":");
}

export function canonicalKey(mol) {
  let labels = new Map(mol.atoms.map((atom) => [atom.id, atomLabel(mol, atom)]));
  for (let round = 0; round < 5; round += 1) {
    const next = new Map();
    for (const atom of mol.atoms) {
      const neighborLabels = neighbors(mol, atom.id)
        .map(({ atom: other, bond }) => `${bond.aromatic ? "ar" : bond.order}-${labels.get(other.id)}`)
        .sort()
        .join("|");
      next.set(atom.id, `${labels.get(atom.id)}(${neighborLabels})`);
    }
    labels = next;
  }
  return `${formulaString(mol)}::${[...labels.values()].sort().join("||")}`;
}

function compatibleAtom(molA, atomA, molB, atomB) {
  return (
    atomA.el === atomB.el &&
    atomA.aromatic === atomB.aromatic &&
    atomA.charge === atomB.charge &&
    neighbors(molA, atomA.id).length === neighbors(molB, atomB.id).length &&
    implicitHydrogens(molA, atomA) === implicitHydrogens(molB, atomB)
  );
}

export function isIsomorphic(a, b) {
  if (a.atoms.length !== b.atoms.length || a.bonds.length !== b.bonds.length) return false;
  if (formulaString(a) !== formulaString(b)) return false;
  const order = [...a.atoms].sort(
    (x, y) => neighbors(a, y.id).length - neighbors(a, x.id).length
  );
  const mapping = new Map();
  const used = new Set();

  function search(index) {
    if (index === order.length) return true;
    const atomA = order[index];
    for (const atomB of b.atoms) {
      if (used.has(atomB.id) || !compatibleAtom(a, atomA, b, atomB)) continue;
      let ok = true;
      for (const { atom: neighborA, bond: bondA } of neighbors(a, atomA.id)) {
        const mappedId = mapping.get(neighborA.id);
        if (!mappedId) continue;
        const bondB = bondBetween(b, atomB.id, mappedId);
        if (!bondB || bondB.order !== bondA.order || bondB.aromatic !== bondA.aromatic) {
          ok = false;
          break;
        }
      }
      if (!ok) continue;
      mapping.set(atomA.id, atomB.id);
      used.add(atomB.id);
      if (search(index + 1)) return true;
      mapping.delete(atomA.id);
      used.delete(atomB.id);
    }
    return false;
  }
  return search(0);
}

export function moleculeSimilarity(a, b) {
  const countsA = formulaCounts(a);
  const countsB = formulaCounts(b);
  const elements = new Set([...Object.keys(countsA), ...Object.keys(countsB)]);
  let score = 0;
  for (const el of elements) {
    const weight = el === "C" ? 2.4 : el === "H" ? 0.12 : 1.5;
    score += Math.abs((countsA[el] ?? 0) - (countsB[el] ?? 0)) * weight;
  }
  const groupsA = new Set(detectFunctionalGroups(a));
  const groupsB = new Set(detectFunctionalGroups(b));
  for (const group of new Set([...groupsA, ...groupsB])) {
    if (!groupsA.has(group) || !groupsB.has(group)) score += 1.35;
  }
  const bondOrders = (mol) =>
    mol.bonds.reduce((sum, bond) => sum + (bond.aromatic ? 1.5 : bond.order), 0);
  score += Math.abs(bondOrders(a) - bondOrders(b)) * 0.22;
  score += Math.abs(a.atoms.length - b.atoms.length) * 0.18;
  return score;
}

function angleAwayFromNeighbors(mol, atom) {
  const ns = neighbors(mol, atom.id);
  if (!ns.length) return -Math.PI / 2;
  const occupied = ns.map(({ atom: other }) => Math.atan2(other.y - atom.y, other.x - atom.x));
  let bestAngle = -Math.PI / 2;
  let bestScore = -Infinity;
  for (let i = 0; i < 6; i += 1) {
    const angle = Math.PI / 6 + (i / 6) * Math.PI * 2;
    const minDistance = Math.min(
      ...occupied.map((other) => {
        const diff = Math.abs(((angle - other + Math.PI * 3) % (Math.PI * 2)) - Math.PI);
        return diff;
      })
    );
    if (minDistance > bestScore) {
      bestScore = minDistance;
      bestAngle = angle;
    }
  }
  return bestAngle;
}

export function placeNear(mol, parent, distance = 54, preferredAngle = null) {
  const angle = preferredAngle ?? angleAwayFromNeighbors(mol, parent);
  return {
    x: parent.x + Math.cos(angle) * distance,
    y: parent.y + Math.sin(angle) * distance,
    angle
  };
}

export function attachAtom(mol, parentId, el, order = 1, options = {}) {
  const parent = atomById(mol, parentId);
  const pos = placeNear(mol, parent, options.distance ?? 54, options.angle ?? null);
  const atom = addAtom(mol, el, pos.x, pos.y, options);
  addBond(mol, parentId, atom.id, order, Boolean(options.aromaticBond));
  return atom;
}

export function attachAlkyl(mol, parentId, carbons = 1, order = 1) {
  let parent = atomById(mol, parentId);
  let angle = angleAwayFromNeighbors(mol, parent);
  let first = null;
  for (let i = 0; i < carbons; i += 1) {
    const pos = placeNear(mol, parent, 54, angle);
    const atom = addAtom(mol, "C", pos.x, pos.y);
    addBond(mol, parent.id, atom.id, i === 0 ? order : 1);
    if (!first) first = atom;
    parent = atom;
    angle += i % 2 === 0 ? Math.PI / 3 : -Math.PI / 3;
  }
  return first;
}

export function attachGroup(mol, parentId, group) {
  if (group === "OH") return attachAtom(mol, parentId, "O", 1);
  if (group === "NH2") return attachAtom(mol, parentId, "N", 1);
  if (group === "CN") {
    const carbon = attachAtom(mol, parentId, "C", 1);
    attachAtom(mol, carbon.id, "N", 3);
    return carbon;
  }
  if (group === "CHO") {
    const carbon = attachAtom(mol, parentId, "C", 1);
    attachAtom(mol, carbon.id, "O", 2);
    return carbon;
  }
  if (group === "CO2H") {
    const carbon = attachAtom(mol, parentId, "C", 1);
    attachAtom(mol, carbon.id, "O", 2);
    attachAtom(mol, carbon.id, "O", 1);
    return carbon;
  }
  if (group === "NO2") {
    const nitrogen = attachAtom(mol, parentId, "N", 1, { charge: 1 });
    attachAtom(mol, nitrogen.id, "O", 2);
    attachAtom(mol, nitrogen.id, "O", 1, { charge: -1 });
    return nitrogen;
  }
  if (group === "OCH3") {
    const oxygen = attachAtom(mol, parentId, "O", 1);
    attachAlkyl(mol, oxygen.id, 1);
    return oxygen;
  }
  if (group === "SO3H") {
    const sulfur = attachAtom(mol, parentId, "S", 1);
    attachAtom(mol, sulfur.id, "O", 2);
    attachAtom(mol, sulfur.id, "O", 2);
    attachAtom(mol, sulfur.id, "O", 1);
    return sulfur;
  }
  if (group === "COCH3") {
    const carbon = attachAtom(mol, parentId, "C", 1);
    attachAtom(mol, carbon.id, "O", 2);
    attachAlkyl(mol, carbon.id, 1);
    return carbon;
  }
  return null;
}

// ---------- Preset construction ----------

function shiftNewAtoms(mol, beforeIds, first, targetX, targetY) {
      if (!first) return;
      const dx = targetX - first.x;
      const dy = targetY - first.y;
      for (const atom of mol.atoms) {
        if (!beforeIds.has(atom.id)) {
          atom.x += dx;
          atom.y += dy;
        }
      }
    }

    function chainMolecule(name, carbons, options = {}) {
  const mol = makeMolecule(name);
  const spacing = 46.77; // 54 * cos(30°): chain bonds sit on the hex lattice
  const startX = 320 - ((carbons - 1) * spacing) / 2;
  const ids = [];
  for (let i = 0; i < carbons; i += 1) {
    const atom = addAtom(mol, "C", startX + i * spacing, 170 + (i % 2 ? -13.5 : 13.5));
    ids.push(atom.id);
    if (i) addBond(mol, ids[i - 1], atom.id, options.bondOrders?.[i - 1] ?? 1);
  }
  for (const sub of options.substituents ?? []) {
    const parent = atomById(mol, ids[sub.at]);
    const angle = sub.angle ?? (sub.at % 2 ? Math.PI / 2 : -Math.PI / 2);
    if (sub.group) {
      const before = new Set(mol.atoms.map((atom) => atom.id));
      attachGroup(mol, parent.id, sub.group);
      const first = mol.atoms.find((atom) => !before.has(atom.id));
      shiftNewAtoms(mol, before, first, parent.x + Math.cos(angle) * 54, parent.y + Math.sin(angle) * 54);
    } else {
      const atom = addAtom(
        mol,
        sub.el,
        parent.x + Math.cos(angle) * 54,
        parent.y + Math.sin(angle) * 54,
        sub.options ?? {}
      );
      addBond(mol, parent.id, atom.id, sub.order ?? 1);
      if (sub.chain) attachAlkyl(mol, atom.id, sub.chain);
      if (sub.extra) sub.extra(mol, atom);
    }
  }
  return mol;
}

function ringMolecule(name, size = 6, options = {}) {
  const mol = makeMolecule(name);
  const radius = options.radius ?? 54;
  const ids = [];
  for (let i = 0; i < size; i += 1) {
    const angle = -Math.PI / 2 + (i / size) * Math.PI * 2;
    const atom = addAtom(
      mol,
      "C",
      320 + Math.cos(angle) * radius,
      170 + Math.sin(angle) * radius,
      { aromatic: Boolean(options.aromatic) }
    );
    ids.push(atom.id);
  }
  for (let i = 0; i < size; i += 1) {
    const order = options.bondOrders?.[i] ?? 1;
    addBond(mol, ids[i], ids[(i + 1) % size], order, Boolean(options.aromatic));
  }
  for (const sub of options.substituents ?? []) {
    const parent = atomById(mol, ids[sub.at]);
    const angle = Math.atan2(parent.y - 170, parent.x - 320);
    if (sub.group) {
      const before = new Set(mol.atoms.map((atom) => atom.id));
      attachGroup(mol, parent.id, sub.group);
      const first = mol.atoms.find((atom) => !before.has(atom.id));
      shiftNewAtoms(mol, before, first, parent.x + Math.cos(angle) * 54, parent.y + Math.sin(angle) * 54);
    } else if (sub.chain) {
      const before = new Set(mol.atoms.map((atom) => atom.id));
      const first = attachAlkyl(mol, parent.id, sub.chain);
      shiftNewAtoms(mol, before, first, parent.x + Math.cos(angle) * 54, parent.y + Math.sin(angle) * 54);
    } else {
      const atom = addAtom(
        mol,
        sub.el,
        parent.x + Math.cos(angle) * 54,
        parent.y + Math.sin(angle) * 54,
        sub.options ?? {}
      );
      addBond(mol, parent.id, atom.id, sub.order ?? 1);
      if (sub.extra) sub.extra(mol, atom);
    }
  }
  return mol;
}

function esterMolecule(name, acylCarbons, alkoxyCarbons) {
  const mol = chainMolecule(name, acylCarbons, {
    substituents: [{ at: acylCarbons - 1, el: "O", order: 2, angle: -Math.PI / 2 }]
  });
  const carbonyl = mol.atoms.filter((atom) => atom.el === "C").at(-1);
  const oxygen = attachAtom(mol, carbonyl.id, "O", 1, { angle: Math.PI / 6 });
  attachAlkyl(mol, oxygen.id, alkoxyCarbons);
  return mol;
}

export const PRESETS = [
  { id: "ethanol", name: "Ethanol", tags: "alcohol primary", build: () => chainMolecule("Ethanol", 2, { substituents: [{ at: 1, el: "O" }] }) },
  { id: "propan-1-ol", name: "Propan-1-ol", tags: "alcohol primary", build: () => chainMolecule("Propan-1-ol", 3, { substituents: [{ at: 2, el: "O" }] }) },
  { id: "butan-1-ol", name: "Butan-1-ol", tags: "alcohol primary", build: () => chainMolecule("Butan-1-ol", 4, { substituents: [{ at: 3, el: "O" }] }) },
  { id: "butan-2-ol", name: "Butan-2-ol", tags: "alcohol secondary", build: () => chainMolecule("Butan-2-ol", 4, { substituents: [{ at: 1, el: "O" }] }) },
  { id: "1-bromobutane", name: "1-Bromobutane", tags: "alkyl bromide primary", build: () => chainMolecule("1-Bromobutane", 4, { substituents: [{ at: 3, el: "Br" }] }) },
  { id: "1-chlorobutane", name: "1-Chlorobutane", tags: "alkyl chloride primary", build: () => chainMolecule("1-Chlorobutane", 4, { substituents: [{ at: 3, el: "Cl" }] }) },
  { id: "butanal", name: "Butanal", tags: "aldehyde", build: () => chainMolecule("Butanal", 4, { substituents: [{ at: 3, el: "O", order: 2 }] }) },
  { id: "butan-2-one", name: "Butan-2-one", tags: "ketone", build: () => chainMolecule("Butan-2-one", 4, { substituents: [{ at: 1, el: "O", order: 2 }] }) },
  { id: "butanoic-acid", name: "Butanoic acid", tags: "carboxylic acid", build: () => chainMolecule("Butanoic acid", 3, { substituents: [{ at: 2, group: "CO2H" }] }) },
  { id: "pentanoic-acid", name: "Pentanoic acid", tags: "carboxylic acid", build: () => chainMolecule("Pentanoic acid", 4, { substituents: [{ at: 3, group: "CO2H" }] }) },
  { id: "ethylamine", name: "Ethylamine", tags: "amine primary", build: () => chainMolecule("Ethylamine", 2, { substituents: [{ at: 1, el: "N" }] }) },
  { id: "butylamine", name: "Butylamine", tags: "amine primary", build: () => chainMolecule("Butylamine", 4, { substituents: [{ at: 3, el: "N" }] }) },
  { id: "butanenitrile", name: "Butanenitrile", tags: "nitrile", build: () => chainMolecule("Butanenitrile", 3, { substituents: [{ at: 2, group: "CN" }] }) },
  { id: "diethyl-ether", name: "Diethyl ether", tags: "ether", build: () => chainMolecule("Diethyl ether", 2, { substituents: [{ at: 1, el: "O", chain: 2 }] }) },
  { id: "ethyl-acetate", name: "Ethyl acetate", tags: "ester", build: () => esterMolecule("Ethyl acetate", 2, 2) },
  { id: "acetone", name: "Acetone", tags: "ketone propanone", build: () => chainMolecule("Acetone", 3, { substituents: [{ at: 1, el: "O", order: 2 }] }) },
  { id: "acetic-acid", name: "Acetic acid", tags: "carboxylic acid ethanoic", build: () => chainMolecule("Acetic acid", 1, { substituents: [{ at: 0, group: "CO2H" }] }) },
  { id: "acetaldehyde", name: "Acetaldehyde", tags: "aldehyde ethanal", build: () => chainMolecule("Acetaldehyde", 2, { substituents: [{ at: 1, el: "O", order: 2 }] }) },
  { id: "ethylene", name: "Ethylene", tags: "alkene ethene", build: () => chainMolecule("Ethylene", 2, { bondOrders: [2] }) },
  { id: "propene", name: "Propene", tags: "alkene", build: () => chainMolecule("Propene", 3, { bondOrders: [1, 2] }) },
  { id: "but-1-ene", name: "But-1-ene", tags: "alkene terminal", build: () => chainMolecule("But-1-ene", 4, { bondOrders: [1, 1, 2] }) },
  { id: "but-2-ene", name: "But-2-ene", tags: "alkene internal", build: () => chainMolecule("But-2-ene", 4, { bondOrders: [1, 2, 1] }) },
  { id: "acetylene", name: "Acetylene", tags: "alkyne ethyne terminal", build: () => chainMolecule("Acetylene", 2, { bondOrders: [3] }) },
  { id: "but-1-yne", name: "But-1-yne", tags: "alkyne terminal", build: () => chainMolecule("But-1-yne", 4, { bondOrders: [1, 1, 3] }) },
  { id: "cyclohexene", name: "Cyclohexene", tags: "alkene ring", build: () => ringMolecule("Cyclohexene", 6, { bondOrders: [2, 1, 1, 1, 1, 1] }) },
  { id: "cyclohexanol", name: "Cyclohexanol", tags: "alcohol ring secondary", build: () => ringMolecule("Cyclohexanol", 6, { substituents: [{ at: 0, el: "O" }] }) },
  { id: "cyclohexanone", name: "Cyclohexanone", tags: "ketone ring", build: () => ringMolecule("Cyclohexanone", 6, { substituents: [{ at: 0, el: "O", order: 2 }] }) },
  { id: "benzene", name: "Benzene", tags: "arene aromatic", build: () => ringMolecule("Benzene", 6, { aromatic: true }) },
  { id: "toluene", name: "Toluene", tags: "arene methylbenzene", build: () => ringMolecule("Toluene", 6, { aromatic: true, substituents: [{ at: 0, chain: 1 }] }) },
  { id: "ethylbenzene", name: "Ethylbenzene", tags: "arene", build: () => ringMolecule("Ethylbenzene", 6, { aromatic: true, substituents: [{ at: 0, chain: 2 }] }) },
  { id: "styrene", name: "Styrene", tags: "arene alkene vinylbenzene", build: () => ringMolecule("Styrene", 6, { aromatic: true, substituents: [{ at: 0, el: "C", extra: (mol, atom) => { attachAtom(mol, atom.id, "C", 2); } }] }) },
  { id: "phenol", name: "Phenol", tags: "arene alcohol", build: () => ringMolecule("Phenol", 6, { aromatic: true, substituents: [{ at: 0, el: "O" }] }) },
  { id: "aniline", name: "Aniline", tags: "arene amine", build: () => ringMolecule("Aniline", 6, { aromatic: true, substituents: [{ at: 0, el: "N" }] }) },
  { id: "nitrobenzene", name: "Nitrobenzene", tags: "arene nitro", build: () => ringMolecule("Nitrobenzene", 6, { aromatic: true, substituents: [{ at: 0, group: "NO2" }] }) },
  { id: "bromobenzene", name: "Bromobenzene", tags: "arene aryl bromide", build: () => ringMolecule("Bromobenzene", 6, { aromatic: true, substituents: [{ at: 0, el: "Br" }] }) },
  { id: "chlorobenzene", name: "Chlorobenzene", tags: "arene aryl chloride", build: () => ringMolecule("Chlorobenzene", 6, { aromatic: true, substituents: [{ at: 0, el: "Cl" }] }) },
  { id: "benzoic-acid", name: "Benzoic acid", tags: "arene carboxylic acid", build: () => ringMolecule("Benzoic acid", 6, { aromatic: true, substituents: [{ at: 0, group: "CO2H" }] }) },
  { id: "acetophenone", name: "Acetophenone", tags: "arene ketone", build: () => ringMolecule("Acetophenone", 6, { aromatic: true, substituents: [{ at: 0, group: "COCH3" }] }) },
  { id: "benzaldehyde", name: "Benzaldehyde", tags: "arene aldehyde", build: () => ringMolecule("Benzaldehyde", 6, { aromatic: true, substituents: [{ at: 0, group: "CHO" }] }) },
  { id: "benzyl-alcohol", name: "Benzyl alcohol", tags: "arene alcohol primary", build: () => ringMolecule("Benzyl alcohol", 6, { aromatic: true, substituents: [{ at: 0, el: "C", extra: (mol, atom) => attachAtom(mol, atom.id, "O", 1) }] }) },
  { id: "benzyl-bromide", name: "Benzyl bromide", tags: "arene alkyl bromide benzylic", build: () => ringMolecule("Benzyl bromide", 6, { aromatic: true, substituents: [{ at: 0, el: "C", extra: (mol, atom) => attachAtom(mol, atom.id, "Br", 1) }] }) }
];

export function presetById(id) {
  const preset = PRESETS.find((item) => item.id === id);
  return preset ? preset.build() : null;
}

export const EXAMPLE_ROUTES = [
  {
    id: "butanol-acid",
    title: "Butan-1-ol → butanoic acid",
    detail: "Oxidation-state climb",
    start: "butan-1-ol",
    target: "butanoic-acid"
  },
  {
    id: "benzene-aniline",
    title: "Benzene → aniline",
    detail: "Nitration, then reduction",
    start: "benzene",
    target: "aniline"
  },
  {
    id: "acetylene-ketone",
    title: "Acetylene → butan-2-one",
    detail: "Build carbon skeleton, then hydrate",
    start: "acetylene",
    target: "butan-2-one"
  },
  {
    id: "bromobutane-acid",
    title: "1-Bromobutane → pentanoic acid",
    detail: "One-carbon homologation",
    start: "1-bromobutane",
    target: "pentanoic-acid"
  },
  {
    id: "ethanol-amine",
    title: "Ethanol → ethylamine",
    detail: "Activate OH, then substitute",
    start: "ethanol",
    target: "ethylamine"
  },
  {
    id: "cyclohexene-ol",
    title: "Cyclohexene → cyclohexanol",
    detail: "Alkene hydration",
    start: "cyclohexene",
    target: "cyclohexanol"
  }
];

// ---------- Orgo I/II transformation engine ----------

function isSaturatedCarbon(mol, atom) {
  return (
    atom?.el === "C" &&
    !atom.aromatic &&
    neighbors(mol, atom.id).every(({ bond }) => bond.order === 1 && !bond.aromatic)
  );
}

function alcoholSites(mol) {
  return mol.atoms
    .filter((atom) => atom.el === "O" && neighbors(mol, atom.id).length === 1)
    .map((oxygen) => ({ oxygen, carbon: neighbors(mol, oxygen.id)[0].atom }))
    .filter(({ carbon }) => carbon.el === "C" && !carbon.aromatic && !isCarbonylCarbon(mol, carbon));
}

function phenolSites(mol) {
  return mol.atoms
    .filter((atom) => atom.el === "O" && neighbors(mol, atom.id).length === 1)
    .map((oxygen) => ({ oxygen, carbon: neighbors(mol, oxygen.id)[0].atom }))
    .filter(({ carbon }) => carbon.aromatic);
}

function alkylHalideSites(mol) {
  const sites = [];
  for (const atom of mol.atoms) {
    if (!HALOGENS.has(atom.el)) continue;
    const carbon = neighbors(mol, atom.id)[0]?.atom;
    if (carbon?.el === "C" && !carbon.aromatic && !isCarbonylCarbon(mol, carbon)) {
      sites.push({ halogen: atom, carbon });
    }
  }
  return sites;
}

function carbonylSites(mol) {
  return mol.atoms
    .filter((atom) => isCarbonylCarbon(mol, atom))
    .map((carbon) => ({
      carbon,
      kind: carbonylKind(mol, carbon),
      oxygen: neighbors(mol, carbon.id).find(
        ({ atom, bond }) => atom.el === "O" && bond.order === 2
      )?.atom
    }));
}

function alkeneBonds(mol) {
  return mol.bonds.filter((bond) => {
    const a = atomById(mol, bond.a);
    const b = atomById(mol, bond.b);
    return a?.el === "C" && b?.el === "C" && bond.order === 2 && !bond.aromatic;
  });
}

function alkyneBonds(mol) {
  return mol.bonds.filter((bond) => {
    const a = atomById(mol, bond.a);
    const b = atomById(mol, bond.b);
    return a?.el === "C" && b?.el === "C" && bond.order === 3;
  });
}

function amineSites(mol) {
  return mol.atoms.filter((atom) => {
    if (atom.el !== "N") return false;
    const ns = neighbors(mol, atom.id);
    return (
      ns.length > 0 &&
      ns.every(({ bond }) => bond.order === 1) &&
      !ns.some(({ atom: other }) => other.el === "O" || isCarbonylCarbon(mol, other))
    );
  });
}

function nitrileSites(mol) {
  return mol.bonds
    .filter((bond) => bond.order === 3)
    .map((bond) => {
      const a = atomById(mol, bond.a);
      const b = atomById(mol, bond.b);
      if (a?.el === "C" && b?.el === "N") return { carbon: a, nitrogen: b };
      if (b?.el === "C" && a?.el === "N") return { carbon: b, nitrogen: a };
      return null;
    })
    .filter(Boolean);
}

function etherSites(mol) {
  return mol.atoms
    .filter((atom) => atom.el === "O" && neighbors(mol, atom.id).length === 2)
    .map((oxygen) => ({ oxygen, carbons: neighbors(mol, oxygen.id).map(({ atom }) => atom) }))
    .filter(
      ({ carbons }) =>
        carbons.every((carbon) => carbon.el === "C") &&
        !carbons.some((carbon) => isCarbonylCarbon(mol, carbon))
    );
}

function alphaCarbons(mol, carbonylCarbon) {
  return neighbors(mol, carbonylCarbon.id)
    .map(({ atom }) => atom)
    .filter((atom) => atom.el === "C" && !atom.aromatic && implicitHydrogens(mol, atom) > 0);
}

const ALKYL_OPTIONS = [
  { carbons: 1, name: "methyl", halide: "CH3I", grignard: "CH3MgBr", cuprate: "(CH3)2CuLi" },
  { carbons: 2, name: "ethyl", halide: "CH3CH2Br", grignard: "CH3CH2MgBr", cuprate: "(CH3CH2)2CuLi" }
];

export function generateTransformations(input) {
  const results = [];
  const seen = new Set();
  const inputKey = canonicalKey(input);

  function add({ name, course, reagents, note, caution = "", priority = 1 }, mutate) {
    const mol = cloneMolecule(input);
    mol.name = "Intermediate";
    let changed;
    try {
      changed = mutate(mol) ?? [];
    } catch {
      return;
    }
    if (!mol.atoms.length) return;
    const issues = valenceIssues(mol).filter((issue) => !issue.includes("disconnected"));
    if (issues.length) return;
    const key = canonicalKey(mol);
    if (key === inputKey || seen.has(`${name}:${key}`)) return;
    seen.add(`${name}:${key}`);
    results.push({
      name,
      course,
      reagents,
      note,
      caution,
      priority,
      molecule: mol,
      changedAtomIds: Array.isArray(changed) ? changed : []
    });
  }

  // Alkene and alkyne chemistry (Orgo I)
  for (const bond of alkeneBonds(input)) {
    const a = atomById(input, bond.a);
    const b = atomById(input, bond.b);
    const more = carbonClass(input, a) >= carbonClass(input, b) ? a : b;
    const less = more.id === a.id ? b : a;
    const orientations = carbonClass(input, a) === carbonClass(input, b) ? [a] : [more];

    add(
      {
        name: "Catalytic hydrogenation",
        course: "Orgo I",
        reagents: "H2, Pt/C (or Pd/C)",
        note: "Syn addition of H2 converts the alkene to the alkane.",
        priority: 0.9
      },
      (mol) => {
        bondBetween(mol, a.id, b.id).order = 1;
        return [a.id, b.id];
      }
    );

    for (const targetCarbon of orientations) {
      const other = targetCarbon.id === a.id ? b : a;
      for (const halogen of ["Br", "Cl"]) {
        add(
          {
            name: `Hydrohalogenation with H${halogen}`,
            course: "Orgo I",
            reagents: `H${halogen}`,
            note: "Markovnikov addition places the halogen at the more substituted carbon.",
            caution: "Watch for carbocation rearrangements in suitable substrates.",
            priority: 1
          },
          (mol) => {
            bondBetween(mol, a.id, b.id).order = 1;
            const added = attachAtom(mol, targetCarbon.id, halogen, 1);
            return [targetCarbon.id, other.id, added.id];
          }
        );
      }
      add(
        {
          name: "Acid-catalyzed hydration",
          course: "Orgo I",
          reagents: "H2O, H2SO4 (cat.)",
          note: "Markovnikov hydration gives the more substituted alcohol.",
          caution: "Carbocation rearrangements can compete.",
          priority: 0.85
        },
        (mol) => {
          bondBetween(mol, a.id, b.id).order = 1;
          const added = attachAtom(mol, targetCarbon.id, "O", 1);
          return [targetCarbon.id, added.id];
        }
      );
      add(
        {
          name: "Oxymercuration–demercuration",
          course: "Orgo I",
          reagents: "1) Hg(OAc)2, H2O  2) NaBH4",
          note: "Markovnikov alcohol without a free carbocation rearrangement.",
          priority: 1.15
        },
        (mol) => {
          bondBetween(mol, a.id, b.id).order = 1;
          const added = attachAtom(mol, targetCarbon.id, "O", 1);
          return [targetCarbon.id, added.id];
        }
      );
    }

    add(
      {
        name: "Hydroboration–oxidation",
        course: "Orgo I",
        reagents: "1) BH3·THF  2) H2O2, NaOH",
        note: "Anti-Markovnikov hydration places OH at the less substituted carbon.",
        priority: 0.9
      },
      (mol) => {
        bondBetween(mol, a.id, b.id).order = 1;
        const added = attachAtom(mol, less.id, "O", 1);
        return [less.id, added.id];
      }
    );
    add(
      {
        name: "Anti-Markovnikov HBr addition",
        course: "Orgo I",
        reagents: "HBr, ROOR",
        note: "Peroxide-initiated radical addition places Br at the less substituted carbon.",
        caution: "The peroxide effect is specific to HBr.",
        priority: 1.1
      },
      (mol) => {
        bondBetween(mol, a.id, b.id).order = 1;
        const added = attachAtom(mol, less.id, "Br", 1);
        return [less.id, added.id];
      }
    );
    for (const halogen of ["Br", "Cl"]) {
      add(
        {
          name: `${halogen === "Br" ? "Bromination" : "Chlorination"} of an alkene`,
          course: "Orgo I",
          reagents: `${halogen}2, CCl4`,
          note: "Anti addition through a halonium ion gives the vicinal dihalide.",
          priority: 1.05
        },
        (mol) => {
          bondBetween(mol, a.id, b.id).order = 1;
          const x = attachAtom(mol, a.id, halogen, 1);
          const y = attachAtom(mol, b.id, halogen, 1);
          return [x.id, y.id];
        }
      );
    }
    add(
      {
        name: "Halohydrin formation",
        course: "Orgo I",
        reagents: "Br2, H2O",
        note: "Water opens the bromonium ion at the more substituted carbon.",
        priority: 1.2
      },
      (mol) => {
        bondBetween(mol, a.id, b.id).order = 1;
        const oh = attachAtom(mol, more.id, "O", 1);
        const br = attachAtom(mol, less.id, "Br", 1);
        return [oh.id, br.id];
      }
    );
    add(
      {
        name: "Epoxidation",
        course: "Orgo I",
        reagents: "mCPBA, CH2Cl2",
        note: "Concerted oxygen transfer converts the alkene to an epoxide.",
        priority: 1.1
      },
      (mol) => {
        bondBetween(mol, a.id, b.id).order = 1;
        const midX = (a.x + b.x) / 2;
        const midY = (a.y + b.y) / 2 - 42;
        const oxygen = addAtom(mol, "O", midX, midY);
        addBond(mol, a.id, oxygen.id, 1);
        addBond(mol, b.id, oxygen.id, 1);
        return [oxygen.id];
      }
    );
    add(
      {
        name: "Syn dihydroxylation",
        course: "Orgo I",
        reagents: "OsO4 (cat.), NMO",
        note: "Syn addition gives the vicinal diol.",
        priority: 1.25
      },
      (mol) => {
        bondBetween(mol, a.id, b.id).order = 1;
        const x = attachAtom(mol, a.id, "O", 1);
        const y = attachAtom(mol, b.id, "O", 1);
        return [x.id, y.id];
      }
    );
    add(
      {
        name: "Simmons–Smith cyclopropanation",
        course: "Orgo I",
        reagents: "CH2I2, Zn(Cu)",
        note: "A methylene bridge converts the alkene to a cyclopropane.",
        priority: 1.35
      },
      (mol) => {
        bondBetween(mol, a.id, b.id).order = 1;
        const carbon = addAtom(mol, "C", (a.x + b.x) / 2, (a.y + b.y) / 2 - 47);
        addBond(mol, a.id, carbon.id, 1);
        addBond(mol, b.id, carbon.id, 1);
        return [carbon.id];
      }
    );

    // Ozonolysis can reveal either carbonyl fragment as the isolated product.
    for (const fragmentRoot of [a, b]) {
      add(
        {
          name: "Ozonolysis",
          course: "Orgo I",
          reagents: "1) O3  2) DMS (or Zn, AcOH)",
          note: "Oxidative cleavage converts each alkene carbon into a carbonyl carbon; this route isolates one fragment.",
          caution: "The other carbonyl fragment is also formed.",
          priority: 1.45
        },
        (mol) => {
          const keep = componentIds(mol, fragmentRoot.id, [a.id, b.id]);
          mol.atoms = mol.atoms.filter((atom) => keep.has(atom.id));
          mol.bonds = mol.bonds.filter((bond) => keep.has(bond.a) && keep.has(bond.b));
          const oxygen = attachAtom(mol, fragmentRoot.id, "O", 2);
          return [fragmentRoot.id, oxygen.id];
        }
      );
    }
  }

  for (const bond of alkyneBonds(input)) {
    const a = atomById(input, bond.a);
    const b = atomById(input, bond.b);
    const terminal = [a, b].find((atom) => neighbors(input, atom.id).length === 1);
    const internal = terminal?.id === a.id ? b : a;
    add(
      {
        name: "Partial hydrogenation to a cis-alkene",
        course: "Orgo I",
        reagents: "H2, Lindlar catalyst",
        note: "Syn semihydrogenation stops at the alkene stage.",
        caution: "For a terminal alkyne, cis/trans language does not apply.",
        priority: 1
      },
      (mol) => {
        bondBetween(mol, a.id, b.id).order = 2;
        return [a.id, b.id];
      }
    );
    add(
      {
        name: "Complete hydrogenation",
        course: "Orgo I",
        reagents: "excess H2, Pt/C",
        note: "Both pi bonds are reduced to give the alkane.",
        priority: 1.05
      },
      (mol) => {
        bondBetween(mol, a.id, b.id).order = 1;
        return [a.id, b.id];
      }
    );
    if (terminal) {
      for (const option of ALKYL_OPTIONS) {
        add(
          {
            name: `Acetylide ${option.name}ation`,
            course: "Orgo I",
            reagents: `1) NaNH2  2) ${option.halide}`,
            note: "The terminal alkyne is deprotonated and alkylated, extending the carbon skeleton.",
            caution: "Use a methyl or primary alkyl halide to avoid elimination.",
            priority: 0.8
          },
          (mol) => {
            const first = attachAlkyl(mol, terminal.id, option.carbons);
            return [terminal.id, first.id];
          }
        );
      }
      add(
        {
          name: "Alkyne hydration to a methyl ketone",
          course: "Orgo I",
          reagents: "H2O, H2SO4, HgSO4",
          note: "Markovnikov hydration gives an enol that tautomerizes to the methyl ketone.",
          priority: 0.85
        },
        (mol) => {
          bondBetween(mol, terminal.id, internal.id).order = 1;
          const oxygen = attachAtom(mol, internal.id, "O", 2);
          return [internal.id, oxygen.id];
        }
      );
      add(
        {
          name: "Alkyne hydroboration–oxidation",
          course: "Orgo I",
          reagents: "1) disiamylborane  2) H2O2, NaOH",
          note: "Anti-Markovnikov hydration of a terminal alkyne gives the aldehyde.",
          priority: 1
        },
        (mol) => {
          bondBetween(mol, terminal.id, internal.id).order = 1;
          const oxygen = attachAtom(mol, terminal.id, "O", 2);
          return [terminal.id, oxygen.id];
        }
      );
    } else {
      for (const carbonylCarbon of [a, b]) {
        add(
          {
            name: "Internal alkyne hydration",
            course: "Orgo I",
            reagents: "H2O, H2SO4, HgSO4",
            note: "Hydration and tautomerization give a ketone; regioselectivity depends on symmetry and substituents.",
            caution: "Unsymmetrical internal alkynes can give regioisomer mixtures.",
            priority: 1.25
          },
          (mol) => {
            bondBetween(mol, a.id, b.id).order = 1;
            const oxygen = attachAtom(mol, carbonylCarbon.id, "O", 2);
            return [carbonylCarbon.id, oxygen.id];
          }
        );
      }
    }
    for (const halogen of ["Br", "Cl"]) {
      add(
        {
          name: `Hydrohalogenation of an alkyne with H${halogen}`,
          course: "Orgo I",
          reagents: `H${halogen} (1 equiv)`,
          note: "Markovnikov addition gives the vinyl halide.",
          priority: 1.25
        },
        (mol) => {
          bondBetween(mol, a.id, b.id).order = 2;
          const target = terminal ? internal : a;
          const added = attachAtom(mol, target.id, halogen, 1);
          return [target.id, added.id];
        }
      );
    }
  }

  // Radical halogenation and allylic/benzylic bromination
  for (const atom of input.atoms) {
    if (!isSaturatedCarbon(input, atom) || implicitHydrogens(input, atom) === 0) continue;
    const ns = neighbors(input, atom.id);
    const benzylic = ns.some(({ atom: other }) => other.aromatic);
    const allylic = ns.some(
      ({ atom: other }) =>
        other.el === "C" &&
        neighbors(input, other.id).some(({ bond }) => bond.order === 2 && !bond.aromatic)
    );
    if (benzylic || allylic) {
      add(
        {
          name: benzylic ? "Benzylic bromination" : "Allylic bromination",
          course: "Orgo I",
          reagents: "NBS, hv (or peroxide), CCl4",
          note: "Radical bromination occurs selectively at the stabilized benzylic/allylic position.",
          priority: 0.95
        },
        (mol) => {
          const added = attachAtom(mol, atom.id, "Br", 1);
          return [atom.id, added.id];
        }
      );
    } else if (!ns.some(({ atom: other }) => ["O", "N", ...HALOGENS].includes(other.el))) {
      add(
        {
          name: "Radical bromination",
          course: "Orgo I",
          reagents: "Br2, hv",
          note: "Hydrogen abstraction favors the more stable carbon radical.",
          caution: "Selectivity is substrate-dependent and mixtures are possible.",
          priority: 1.7
        },
        (mol) => {
          const added = attachAtom(mol, atom.id, "Br", 1);
          return [atom.id, added.id];
        }
      );
    }
  }

  // Alcohol and phenol transformations
  for (const { oxygen, carbon } of alcoholSites(input)) {
    const degree = carbonClass(input, carbon);
    add(
      {
        name: "Convert alcohol to alkyl chloride",
        course: "Orgo I",
        reagents: "SOCl2, pyridine",
        note: "Activation of OH followed by chloride substitution avoids a free carbocation.",
        priority: 0.9
      },
      (mol) => {
        atomById(mol, oxygen.id).el = "Cl";
        return [oxygen.id];
      }
    );
    add(
      {
        name: "Convert alcohol to alkyl bromide",
        course: "Orgo I",
        reagents: "PBr3",
        note: "The hydroxyl group is activated and displaced by bromide.",
        caution: "Best for primary and many secondary alcohols; tertiary systems often eliminate.",
        priority: 0.85
      },
      (mol) => {
        atomById(mol, oxygen.id).el = "Br";
        return [oxygen.id];
      }
    );
    if (degree <= 2) {
      add(
        {
          name: degree <= 1 ? "Oxidize primary alcohol to aldehyde" : "Oxidize secondary alcohol to ketone",
          course: "Orgo I",
          reagents: "PCC, CH2Cl2",
          note: "Mild oxidation stops at the aldehyde or ketone stage.",
          priority: 0.8
        },
        (mol) => {
          bondBetween(mol, carbon.id, oxygen.id).order = 2;
          return [carbon.id, oxygen.id];
        }
      );
    }
    if (degree <= 1) {
      add(
        {
          name: "Oxidize primary alcohol to carboxylic acid",
          course: "Orgo II",
          reagents: "Jones reagent (CrO3, H2SO4, H2O) or KMnO4",
          note: "Strong oxidation carries the primary alcohol through the aldehyde to the acid.",
          priority: 0.9
        },
        (mol) => {
          bondBetween(mol, carbon.id, oxygen.id).order = 2;
          const oh = attachAtom(mol, carbon.id, "O", 1);
          return [carbon.id, oxygen.id, oh.id];
        }
      );
    }
    for (const neighbor of neighbors(input, carbon.id).filter(({ atom }) => atom.el === "C" && !atom.aromatic)) {
      add(
        {
          name: "Alcohol dehydration",
          course: "Orgo I",
          reagents: "POCl3, pyridine (or conc. H2SO4, heat)",
          note: "Elimination forms an alkene; more substituted products are generally favored.",
          caution: "Acidic conditions can rearrange carbocations.",
          priority: 1.05
        },
        (mol) => {
          removeAtom(mol, oxygen.id);
          bondBetween(mol, carbon.id, neighbor.atom.id).order = 2;
          return [carbon.id, neighbor.atom.id];
        }
      );
    }
    for (const option of ALKYL_OPTIONS) {
      add(
        {
          name: `Williamson ether synthesis (${option.name} ether)`,
          course: "Orgo I",
          reagents: `1) NaH  2) ${option.halide}`,
          note: "The alkoxide performs SN2 displacement on a methyl/primary electrophile.",
          priority: 1.15
        },
        (mol) => {
          const first = attachAlkyl(mol, oxygen.id, option.carbons);
          return [oxygen.id, first.id];
        }
      );
    }
  }

  for (const { oxygen, carbon } of phenolSites(input)) {
    for (const option of ALKYL_OPTIONS) {
      add(
        {
          name: `Phenol Williamson ether synthesis (${option.name} ether)`,
          course: "Orgo II",
          reagents: `1) NaOH  2) ${option.halide}`,
          note: "Phenoxide alkylation gives the aryl alkyl ether.",
          priority: 1.1
        },
        (mol) => {
          const first = attachAlkyl(mol, oxygen.id, option.carbons);
          return [oxygen.id, first.id];
        }
      );
    }
    add(
      {
        name: "Bromination of phenol",
        course: "Orgo II",
        reagents: "excess Br2, H2O",
        note: "The strongly activating OH group directs bromination to both ortho positions and para.",
        caution: "This gives 2,4,6-tribromophenol under aqueous conditions.",
        priority: 1.45
      },
      (mol) => {
        const ring = mol.atoms.filter((atom) => atom.aromatic);
        const index = ring.findIndex((atom) => atom.id === carbon.id);
        const positions = [ring[(index + 1) % 6], ring[(index + 5) % 6], ring[(index + 3) % 6]];
        return positions
          .filter((atom) => neighbors(mol, atom.id).length === 2)
          .map((atom) => attachAtom(mol, atom.id, "Br", 1).id);
      }
    );
    const ring = input.atoms.filter((atom) => atom.aromatic);
    const index = ring.findIndex((atom) => atom.id === carbon.id);
    for (const position of [ring[(index + 1) % 6], ring[(index + 5) % 6]]) {
      if (!position || neighbors(input, position.id).length !== 2) continue;
      add(
        {
          name: "Kolbe–Schmitt carboxylation",
          course: "Orgo II",
          reagents: "1) NaOH  2) CO2, heat/pressure  3) H3O+",
          note: "Phenoxide carboxylation installs CO2H ortho to OH.",
          priority: 1.5
        },
        (mol) => {
          const first = attachGroup(mol, position.id, "CO2H");
          return [position.id, first.id];
        }
      );
      add(
        {
          name: "Reimer–Tiemann formylation",
          course: "Orgo II",
          reagents: "CHCl3, NaOH; then H3O+",
          note: "Dichlorocarbene chemistry installs an aldehyde ortho to phenol OH.",
          priority: 1.6
        },
        (mol) => {
          const first = attachGroup(mol, position.id, "CHO");
          return [position.id, first.id];
        }
      );
    }
  }

  // Alkyl halide substitution, elimination, and organometallic homologation
  for (const { halogen, carbon } of alkylHalideSites(input)) {
    const degree = carbonClass(input, carbon);
    const substitutionNote =
      degree <= 1
        ? "A primary substrate favors SN2 substitution."
        : degree === 2
          ? "A secondary substrate is borderline; nucleophile and solvent control SN1/SN2/E2 competition."
          : "A tertiary substrate favors SN1/E1 pathways under ionizing conditions.";
    const replaceHalogen = (el) => (mol) => {
      const atom = atomById(mol, halogen.id);
      atom.el = el;
      atom.charge = 0;
      return [atom.id];
    };
    add(
      {
        name: "Hydrolysis to an alcohol",
        course: "Orgo I",
        reagents: degree >= 3 ? "H2O, acetone; then NaHCO3" : "NaOH, H2O",
        note: substitutionNote,
        caution: degree === 2 ? "Elimination can compete." : "",
        priority: 0.9
      },
      replaceHalogen("O")
    );
    add(
      {
        name: "Amine synthesis by substitution",
        course: "Orgo II",
        reagents: "excess NH3",
        note: "Ammonia displaces halide to give the primary amine after workup.",
        caution: "Overalkylation is possible; excess ammonia helps. Gabriel synthesis is cleaner.",
        priority: 1
      },
      replaceHalogen("N")
    );
    add(
      {
        name: "Gabriel amine synthesis",
        course: "Orgo II",
        reagents: "1) potassium phthalimide  2) NH2NH2 or hydrolysis",
        note: "A protected nitrogen nucleophile gives the primary amine without overalkylation.",
        priority: 1.25
      },
      replaceHalogen("N")
    );
    add(
      {
        name: "Azide route to a primary amine",
        course: "Orgo II",
        reagents: "1) NaN3  2) LiAlH4 or H2/Pd",
        note: "Azide substitution followed by reduction gives the primary amine.",
        caution: "Organic azides require careful handling.",
        priority: 1.35
      },
      replaceHalogen("N")
    );
    add(
      {
        name: "Thiol synthesis",
        course: "Orgo I",
        reagents: "NaSH",
        note: "Hydrosulfide displaces halide to give the thiol.",
        priority: 1.3
      },
      replaceHalogen("S")
    );
    add(
      {
        name: "Nitrile homologation",
        course: "Orgo I",
        reagents: "KCN, DMSO",
        note: "Cyanide substitution adds one carbon as a nitrile.",
        caution: "Best for methyl/primary and some secondary halides.",
        priority: 0.85
      },
      (mol) => {
        const atom = atomById(mol, halogen.id);
        atom.el = "C";
        const nitrogen = attachAtom(mol, atom.id, "N", 3);
        return [atom.id, nitrogen.id];
      }
    );
    for (const option of ALKYL_OPTIONS) {
      add(
        {
          name: `Williamson ether synthesis (${option.name} ether)`,
          course: "Orgo I",
          reagents: option.carbons === 1 ? "NaOCH3, CH3OH" : "NaOCH2CH3, CH3CH2OH",
          note: "Alkoxide substitution gives the ether.",
          caution: degree >= 3 ? "Strong alkoxide bases favor E2 with hindered halides." : "",
          priority: degree >= 3 ? 1.7 : 1.1
        },
        (mol) => {
          const atom = atomById(mol, halogen.id);
          atom.el = "O";
          const first = attachAlkyl(mol, atom.id, option.carbons);
          return [atom.id, first.id];
        }
      );
      add(
        {
          name: `Gilman coupling (${option.name} group)`,
          course: "Orgo I",
          reagents: option.cuprate,
          note: "Organocuprate coupling replaces halide with an alkyl group and extends the skeleton.",
          priority: 1.2
        },
        (mol) => {
          removeAtom(mol, halogen.id);
          const first = attachAlkyl(mol, carbon.id, option.carbons);
          return [carbon.id, first.id];
        }
      );
    }
    add(
      {
        name: "Grignard carboxylation",
        course: "Orgo I",
        reagents: "1) Mg, Et2O  2) CO2  3) H3O+",
        note: "The Grignard reagent attacks carbon dioxide, adding one carbon as a carboxylic acid.",
        caution: "Keep the Grignard step dry and free of acidic protons.",
        priority: 0.8
      },
      (mol) => {
        removeAtom(mol, halogen.id);
        const first = attachGroup(mol, carbon.id, "CO2H");
        return [carbon.id, first.id];
      }
    );
    for (const neighbor of neighbors(input, carbon.id).filter(({ atom }) => atom.el === "C" && !atom.aromatic)) {
      add(
        {
          name: "E2 elimination",
          course: "Orgo I",
          reagents: "strong base (e.g., NaOEt or t-BuOK), heat",
          note: "Anti-periplanar elimination forms an alkene; Zaitsev/Hofmann selectivity depends on base size.",
          priority: 1
        },
        (mol) => {
          removeAtom(mol, halogen.id);
          bondBetween(mol, carbon.id, neighbor.atom.id).order = 2;
          return [carbon.id, neighbor.atom.id];
        }
      );
    }
    const otherHalogen = halogen.el === "Br" ? "Cl" : "Br";
    add(
      {
        name: "Finkelstein halogen exchange",
        course: "Orgo I",
        reagents: otherHalogen === "I" ? "NaI, acetone" : `Na${otherHalogen}`,
        note: "Halide exchange changes the leaving group.",
        priority: 1.8
      },
      replaceHalogen(otherHalogen)
    );
  }

  // Ether cleavage and epoxide opening
  for (const { oxygen, carbons } of etherSites(input)) {
    const isEpoxide = bondBetween(input, carbons[0].id, carbons[1].id);
    if (isEpoxide) {
      const nucleophiles = [
        { name: "hydroxide/water", reagents: "H3O+, H2O (or NaOH, H2O)", apply: (mol, attacked) => attachAtom(mol, attacked.id, "O", 1) },
        { name: "bromide", reagents: "HBr", apply: (mol, attacked) => attachAtom(mol, attacked.id, "Br", 1) },
        { name: "cyanide", reagents: "KCN, then H2O", apply: (mol, attacked) => attachGroup(mol, attacked.id, "CN") },
        { name: "ammonia", reagents: "excess NH3", apply: (mol, attacked) => attachAtom(mol, attacked.id, "N", 1) },
        { name: "methanol", reagents: "CH3OH, H2SO4 (cat.)", apply: (mol, attacked) => attachGroup(mol, attacked.id, "OCH3") }
      ];
      for (const attacked of carbons) {
        for (const nuc of nucleophiles) {
          add(
            {
              name: `Epoxide opening with ${nuc.name}`,
              course: "Orgo I",
              reagents: nuc.reagents,
              note: "Ring opening installs the nucleophile and leaves an alcohol at the other carbon.",
              caution: "Acidic conditions favor attack at the more substituted carbon; basic/nucleophilic conditions favor the less substituted carbon.",
              priority: 1.15
            },
            (mol) => {
              removeBond(mol, attacked.id, oxygen.id);
              const added = nuc.apply(mol, attacked);
              return [attacked.id, oxygen.id, added.id];
            }
          );
        }
        for (const option of ALKYL_OPTIONS) {
          add(
            {
              name: `Grignard opening of an epoxide (${option.name} group)`,
              course: "Orgo I",
              reagents: `1) ${option.grignard}  2) H3O+`,
              note: "The Grignard reagent attacks the less substituted epoxide carbon and extends the chain.",
              priority: 1.2
            },
            (mol) => {
              removeBond(mol, attacked.id, oxygen.id);
              const first = attachAlkyl(mol, attacked.id, option.carbons);
              return [attacked.id, oxygen.id, first.id];
            }
          );
        }
      }
    } else {
      for (const cleavedCarbon of carbons) {
        if (cleavedCarbon.aromatic) continue;
        add(
          {
            name: "Ether cleavage",
            course: "Orgo I",
            reagents: "excess HBr, heat (or HI)",
            note: "Protonation and halide attack cleave one C–O bond to an alcohol and alkyl bromide.",
            caution: "Aryl–oxygen bonds are not cleaved this way.",
            priority: 1.45
          },
          (mol) => {
            removeBond(mol, cleavedCarbon.id, oxygen.id);
            const bromine = attachAtom(mol, cleavedCarbon.id, "Br", 1);
            return [cleavedCarbon.id, oxygen.id, bromine.id];
          }
        );
      }
    }
  }

  // Carbonyl and carboxylic-acid derivative chemistry (Orgo II)
  for (const { carbon, kind, oxygen } of carbonylSites(input)) {
    const singleNeighbors = neighbors(input, carbon.id).filter(
      ({ bond }) => bond.order === 1 && !bond.aromatic
    );
    const hetero = singleNeighbors.find(({ atom }) => ["O", "N", "Cl"].includes(atom.el))?.atom;

    if (kind === "aldehyde" || kind === "ketone") {
      add(
        {
          name: kind === "aldehyde" ? "Reduce aldehyde to primary alcohol" : "Reduce ketone to secondary alcohol",
          course: "Orgo II",
          reagents: "NaBH4, MeOH (or LiAlH4, then H2O)",
          note: "Hydride addition to the carbonyl gives the alcohol after workup.",
          priority: 0.85
        },
        (mol) => {
          bondBetween(mol, carbon.id, oxygen.id).order = 1;
          return [carbon.id, oxygen.id];
        }
      );
      if (kind === "aldehyde") {
        add(
          {
            name: "Oxidize aldehyde to carboxylic acid",
            course: "Orgo II",
            reagents: "Jones reagent, KMnO4, or Tollens reagent",
            note: "The aldehyde C–H bond is oxidized to the carboxylic acid.",
            priority: 0.9
          },
          (mol) => {
            const oh = attachAtom(mol, carbon.id, "O", 1);
            return [carbon.id, oh.id];
          }
        );
      }
      for (const option of ALKYL_OPTIONS) {
        add(
          {
            name: `Grignard addition (${option.name} group)`,
            course: "Orgo II",
            reagents: `1) ${option.grignard}  2) H3O+`,
            note: "Nucleophilic alkyl addition to the carbonyl gives a more substituted alcohol and extends the skeleton.",
            caution: "Protect or avoid acidic protons and other electrophiles.",
            priority: 1
          },
          (mol) => {
            bondBetween(mol, carbon.id, oxygen.id).order = 1;
            const first = attachAlkyl(mol, carbon.id, option.carbons);
            return [carbon.id, oxygen.id, first.id];
          }
        );
        add(
          {
            name: option.carbons === 1 ? "Wittig methylenation" : "Wittig ethylidenation",
            course: "Orgo II",
            reagents: option.carbons === 1 ? "Ph3P=CH2" : "Ph3P=CHCH3",
            note: "The carbonyl oxygen is replaced by an alkene carbon.",
            caution: "E/Z selectivity depends on ylide type and conditions.",
            priority: 1.15
          },
          (mol) => {
            removeAtom(mol, oxygen.id);
            const first = attachAlkyl(mol, carbon.id, option.carbons, 2);
            return [carbon.id, first.id];
          }
        );
      }
      add(
        {
          name: "Cyanohydrin formation",
          course: "Orgo II",
          reagents: "KCN, HCN (or TMSCN, then workup)",
          note: "Cyanide addition installs OH and CN on the former carbonyl carbon.",
          caution: "HCN is extremely toxic; this is a planning step, not a procedure.",
          priority: 1.35
        },
        (mol) => {
          bondBetween(mol, carbon.id, oxygen.id).order = 1;
          const first = attachGroup(mol, carbon.id, "CN");
          return [carbon.id, oxygen.id, first.id];
        }
      );
      add(
        {
          name: "Cyclic acetal/ketal protection",
          course: "Orgo II",
          reagents: "ethylene glycol, TsOH (cat.), Dean–Stark",
          note: "The carbonyl is protected as a cyclic acetal/ketal.",
          priority: 1.45
        },
        (mol) => {
          removeAtom(mol, oxygen.id);
          const o1 = attachAtom(mol, carbon.id, "O", 1, { angle: -2.4 });
          const c1 = attachAtom(mol, o1.id, "C", 1, { angle: -1.2 });
          const c2 = attachAtom(mol, c1.id, "C", 1, { angle: 0.2 });
          const o2 = attachAtom(mol, c2.id, "O", 1, { angle: 1.4 });
          addBond(mol, o2.id, carbon.id, 1);
          return [carbon.id, o1.id, o2.id];
        }
      );
      if (neighbors(input, carbon.id).some(({ atom }) => atom.aromatic)) {
        add(
          {
            name: "Clemmensen reduction",
            course: "Orgo II",
            reagents: "Zn(Hg), conc. HCl",
            note: "An aryl ketone carbonyl is reduced all the way to CH2.",
            caution: "Wolff–Kishner conditions are the basic alternative.",
            priority: 1.1
          },
          (mol) => {
            removeAtom(mol, oxygen.id);
            return [carbon.id];
          }
        );
      }
    }

    if (kind === "carboxylic acid" && hetero) {
      for (const option of ALKYL_OPTIONS) {
        add(
          {
            name: `Fischer esterification (${option.name} ester)`,
            course: "Orgo II",
            reagents: option.carbons === 1 ? "CH3OH, H2SO4 (cat.)" : "CH3CH2OH, H2SO4 (cat.)",
            note: "Acid-catalyzed condensation converts the acid to an ester.",
            caution: "Equilibrium process; excess alcohol or water removal helps.",
            priority: 1
          },
          (mol) => {
            const first = attachAlkyl(mol, hetero.id, option.carbons);
            return [hetero.id, first.id];
          }
        );
      }
      add(
        {
          name: "Convert carboxylic acid to acid chloride",
          course: "Orgo II",
          reagents: "SOCl2",
          note: "The acid chloride is a more reactive acylating agent.",
          priority: 0.9
        },
        (mol) => {
          atomById(mol, hetero.id).el = "Cl";
          return [hetero.id];
        }
      );
      add(
        {
          name: "Reduce carboxylic acid to primary alcohol",
          course: "Orgo II",
          reagents: "1) LiAlH4  2) H2O",
          note: "Strong hydride reduction converts CO2H to CH2OH.",
          caution: "NaBH4 is generally not sufficient for a carboxylic acid.",
          priority: 1.05
        },
        (mol) => {
          removeAtom(mol, oxygen.id);
          return [carbon.id, hetero.id];
        }
      );
      add(
        {
          name: "Amide formation via acid chloride",
          course: "Orgo II",
          reagents: "1) SOCl2  2) excess NH3",
          note: "Activation as the acid chloride allows clean conversion to the primary amide.",
          priority: 1.15
        },
        (mol) => {
          atomById(mol, hetero.id).el = "N";
          return [hetero.id];
        }
      );
    }

    if (kind === "acid chloride" && hetero) {
      const replaceChloride = (el) => (mol) => {
        atomById(mol, hetero.id).el = el;
        return [hetero.id];
      };
      add(
        {
          name: "Hydrolyze acid chloride to carboxylic acid",
          course: "Orgo II",
          reagents: "H2O",
          note: "Nucleophilic acyl substitution replaces Cl with OH.",
          priority: 1.1
        },
        replaceChloride("O")
      );
      add(
        {
          name: "Convert acid chloride to primary amide",
          course: "Orgo II",
          reagents: "excess NH3",
          note: "Ammonia attacks the carbonyl and chloride leaves.",
          priority: 0.95
        },
        replaceChloride("N")
      );
      for (const option of ALKYL_OPTIONS) {
        add(
          {
            name: `Convert acid chloride to ${option.name} ester`,
            course: "Orgo II",
            reagents: option.carbons === 1 ? "CH3OH, pyridine" : "CH3CH2OH, pyridine",
            note: "Alcoholysis gives the ester.",
            priority: 1
          },
          (mol) => {
            const atom = atomById(mol, hetero.id);
            atom.el = "O";
            const first = attachAlkyl(mol, atom.id, option.carbons);
            return [atom.id, first.id];
          }
        );
        add(
          {
            name: `Gilman ketone synthesis (${option.name} group)`,
            course: "Orgo II",
            reagents: option.cuprate,
            note: "An organocuprate converts the acid chloride to a ketone without over-addition.",
            priority: 1.1
          },
          (mol) => {
            removeAtom(mol, hetero.id);
            const first = attachAlkyl(mol, carbon.id, option.carbons);
            return [carbon.id, first.id];
          }
        );
      }
      add(
        {
          name: "Rosenmund reduction",
          course: "Orgo II",
          reagents: "H2, Pd/BaSO4, quinoline",
          note: "Poisoned-catalyst hydrogenation stops at the aldehyde.",
          priority: 1.25
        },
        (mol) => {
          removeAtom(mol, hetero.id);
          return [carbon.id];
        }
      );
    }

    if (kind === "ester" && hetero) {
      add(
        {
          name: "Ester hydrolysis",
          course: "Orgo II",
          reagents: "H3O+, heat (or 1) NaOH  2) H3O+)",
          note: "Hydrolysis returns the carboxylic acid; the alcohol is the other product.",
          priority: 0.95
        },
        (mol) => {
          const alkoxyCarbon = neighbors(mol, hetero.id).find(({ atom }) => atom.id !== carbon.id).atom;
          const cyclic = componentIds(mol, alkoxyCarbon.id, [hetero.id, alkoxyCarbon.id]).has(carbon.id);
          if (cyclic) {
            removeBond(mol, hetero.id, alkoxyCarbon.id);
            const alcohol = attachAtom(mol, alkoxyCarbon.id, "O", 1);
            return [carbon.id, hetero.id, alkoxyCarbon.id, alcohol.id];
          }
          removeSubtreeBeyond(mol, hetero.id, alkoxyCarbon.id);
          return [carbon.id, hetero.id];
        }
      );
      add(
        {
          name: "Reduce ester to primary alcohol",
          course: "Orgo II",
          reagents: "1) LiAlH4  2) H2O",
          note: "The acyl fragment becomes a primary alcohol; the alkoxy fragment becomes the corresponding alcohol.",
          priority: 1.1
        },
        (mol) => {
          const alkoxyCarbon = neighbors(mol, hetero.id).find(({ atom }) => atom.id !== carbon.id).atom;
          const cyclic = componentIds(mol, alkoxyCarbon.id, [hetero.id, alkoxyCarbon.id]).has(carbon.id);
          if (cyclic) {
            removeBond(mol, carbon.id, hetero.id);
            bondBetween(mol, carbon.id, oxygen.id).order = 1;
            return [carbon.id, oxygen.id, hetero.id, alkoxyCarbon.id];
          }
          removeSubtreeBeyond(mol, hetero.id, alkoxyCarbon.id);
          removeAtom(mol, hetero.id);
          bondBetween(mol, carbon.id, oxygen.id).order = 1;
          return [carbon.id, oxygen.id];
        }
      );
      add(
        {
          name: "Convert ester to primary amide",
          course: "Orgo II",
          reagents: "excess NH3",
          note: "Aminolysis replaces alkoxide with NH2.",
          priority: 1.2
        },
        (mol) => {
          const alkoxyCarbon = neighbors(mol, hetero.id).find(({ atom }) => atom.id !== carbon.id).atom;
          const cyclic = componentIds(mol, alkoxyCarbon.id, [hetero.id, alkoxyCarbon.id]).has(carbon.id);
          if (cyclic) {
            removeBond(mol, hetero.id, alkoxyCarbon.id);
            atomById(mol, hetero.id).el = "N";
            const alcohol = attachAtom(mol, alkoxyCarbon.id, "O", 1);
            return [carbon.id, hetero.id, alkoxyCarbon.id, alcohol.id];
          }
          removeSubtreeBeyond(mol, hetero.id, alkoxyCarbon.id);
          atomById(mol, hetero.id).el = "N";
          return [carbon.id, hetero.id];
        }
      );
      for (const option of ALKYL_OPTIONS) {
        add(
          {
            name: `Grignard addition to ester (${option.name} groups)`,
            course: "Orgo II",
            reagents: `1) 2 ${option.grignard}  2) H3O+`,
            note: "Two Grignard additions convert the ester to a tertiary alcohol with two identical alkyl groups.",
            priority: 1.25
          },
          (mol) => {
            const alkoxyCarbon = neighbors(mol, hetero.id).find(({ atom }) => atom.id !== carbon.id).atom;
            const cyclic = componentIds(mol, alkoxyCarbon.id, [hetero.id, alkoxyCarbon.id]).has(carbon.id);
            if (cyclic) {
              removeBond(mol, carbon.id, hetero.id);
            } else {
              removeSubtreeBeyond(mol, hetero.id, alkoxyCarbon.id);
              removeAtom(mol, hetero.id);
            }
            bondBetween(mol, carbon.id, oxygen.id).order = 1;
            const first = attachAlkyl(mol, carbon.id, option.carbons);
            const second = attachAlkyl(mol, carbon.id, option.carbons);
            return [carbon.id, oxygen.id, first.id, second.id];
          }
        );
      }
    }

    if (kind === "amide" && hetero) {
      add(
        {
          name: "Amide hydrolysis",
          course: "Orgo II",
          reagents: "H3O+, heat (or NaOH, heat; then H3O+)",
          note: "Hydrolysis gives the carboxylic acid and an amine/ammonium salt.",
          priority: 1.05
        },
        (mol) => {
          removeSubtreeBeyond(mol, carbon.id, hetero.id);
          const oh = attachAtom(mol, carbon.id, "O", 1);
          return [carbon.id, oh.id];
        }
      );
      add(
        {
          name: "Reduce amide to amine",
          course: "Orgo II",
          reagents: "1) LiAlH4  2) H2O",
          note: "The carbonyl carbon becomes CH2 while the C–N bond remains.",
          priority: 1.1
        },
        (mol) => {
          removeAtom(mol, oxygen.id);
          return [carbon.id, hetero.id];
        }
      );
      if (neighbors(input, hetero.id).length === 1) {
        add(
          {
            name: "Dehydrate primary amide to nitrile",
            course: "Orgo II",
            reagents: "P2O5 or SOCl2, heat",
            note: "Dehydration converts CONH2 to C≡N.",
            priority: 1.2
          },
          (mol) => {
            removeAtom(mol, oxygen.id);
            bondBetween(mol, carbon.id, hetero.id).order = 3;
            return [carbon.id, hetero.id];
          }
        );
        add(
          {
            name: "Hofmann rearrangement",
            course: "Orgo II",
            reagents: "Br2, NaOH",
            note: "A primary amide becomes a primary amine with one fewer carbon.",
            priority: 1.45
          },
          (mol) => {
            const rGroup = singleNeighbors.find(({ atom }) => atom.el === "C")?.atom;
            if (rGroup) addBond(mol, rGroup.id, hetero.id, 1);
            removeAtom(mol, oxygen.id);
            removeAtom(mol, carbon.id);
            return [hetero.id, rGroup?.id].filter(Boolean);
          }
        );
      }
    }

    // Enolate alpha functionalization and alpha halogenation
    if (["aldehyde", "ketone", "ester"].includes(kind)) {
      for (const alpha of alphaCarbons(input, carbon)) {
        for (const halogen of ["Br", "Cl"]) {
          add(
            {
              name: `Alpha-${halogen === "Br" ? "bromination" : "chlorination"}`,
              course: "Orgo II",
              reagents: halogen === "Br" ? "Br2, AcOH" : "Cl2, AcOH",
              note: "Enol chemistry functionalizes the alpha carbon.",
              caution: "Polyhalogenation and regioselectivity must be checked.",
              priority: 1.35
            },
            (mol) => {
              const added = attachAtom(mol, alpha.id, halogen, 1);
              return [alpha.id, added.id];
            }
          );
        }
        for (const option of ALKYL_OPTIONS) {
          add(
            {
              name: `Enolate alpha-${option.name}ation`,
              course: "Orgo II",
              reagents: `1) LDA, THF, −78 °C  2) ${option.halide}`,
              note: "Kinetic enolate formation followed by SN2 alkylation extends the alpha position.",
              caution: "Direct alkylation can compete with O-alkylation and multiple alkylation.",
              priority: 1.3
            },
            (mol) => {
              const first = attachAlkyl(mol, alpha.id, option.carbons);
              return [alpha.id, first.id];
            }
          );
        }
      }
    }

    // Haloform reaction for methyl ketones
    if (kind === "ketone") {
      const methyl = singleNeighbors
        .map(({ atom }) => atom)
        .find((atom) => atom.el === "C" && neighbors(input, atom.id).length === 1);
      if (methyl) {
        add(
          {
            name: "Haloform reaction",
            course: "Orgo II",
            reagents: "1) I2, NaOH  2) H3O+",
            note: "A methyl ketone is cleaved to a carboxylic acid with one fewer carbon.",
            priority: 1.5
          },
          (mol) => {
            removeAtom(mol, methyl.id);
            const oh = attachAtom(mol, carbon.id, "O", 1);
            return [carbon.id, oh.id];
          }
        );
      }
      for (const side of singleNeighbors.map(({ atom }) => atom).filter((atom) => atom.el === "C")) {
        add(
          {
            name: "Baeyer–Villiger oxidation",
            course: "Orgo II",
            reagents: "mCPBA",
            note: "Oxygen insertion beside the ketone gives an ester; migratory aptitude controls regioselectivity.",
            caution: "More substituted/aryl groups usually migrate preferentially.",
            priority: 1.55
          },
          (mol) => {
            removeBond(mol, carbon.id, side.id);
            const inserted = addAtom(mol, "O", (carbon.x + side.x) / 2, (carbon.y + side.y) / 2 - 28);
            addBond(mol, carbon.id, inserted.id, 1);
            addBond(mol, inserted.id, side.id, 1);
            return [carbon.id, inserted.id, side.id];
          }
        );
      }
    }
  }

  // Acetal hydrolysis
  for (const atom of input.atoms) {
    if (atom.el !== "C" || atom.aromatic || isCarbonylCarbon(input, atom)) continue;
    const oxygens = neighbors(input, atom.id).filter(
      ({ atom: other, bond }) => other.el === "O" && bond.order === 1
    );
    if (oxygens.length < 2) continue;
    add(
      {
        name: "Acetal/ketal hydrolysis",
        course: "Orgo II",
        reagents: "H3O+",
        note: "Aqueous acid removes the protecting group and restores the carbonyl.",
        priority: 1
      },
      (mol) => {
        const removeIds = new Set();
        for (const { atom: oxygen } of oxygens) {
          const stack = [oxygen.id];
          while (stack.length) {
            const id = stack.pop();
            if (id === atom.id || removeIds.has(id)) continue;
            removeIds.add(id);
            for (const { atom: neighbor } of neighbors(mol, id)) {
              if (neighbor.id !== atom.id && !removeIds.has(neighbor.id)) stack.push(neighbor.id);
            }
          }
        }
        mol.atoms = mol.atoms.filter((item) => !removeIds.has(item.id));
        mol.bonds = mol.bonds.filter((bond) => !removeIds.has(bond.a) && !removeIds.has(bond.b));
        const carbonylOxygen = attachAtom(mol, atom.id, "O", 2);
        return [atom.id, carbonylOxygen.id];
      }
    );
  }

  // Nitrile transformations
  for (const { carbon, nitrogen } of nitrileSites(input)) {
    add(
      {
        name: "Partial nitrile hydrolysis to amide",
        course: "Orgo II",
        reagents: "H2O2, NaOH (or controlled aqueous acid)",
        note: "Hydration of the nitrile stops at the primary amide.",
        priority: 1.15
      },
      (mol) => {
        bondBetween(mol, carbon.id, nitrogen.id).order = 1;
        const oxygen = attachAtom(mol, carbon.id, "O", 2);
        return [carbon.id, nitrogen.id, oxygen.id];
      }
    );
    add(
      {
        name: "Nitrile hydrolysis to carboxylic acid",
        course: "Orgo II",
        reagents: "H3O+, heat",
        note: "Full hydrolysis converts C≡N to CO2H.",
        priority: 1
      },
      (mol) => {
        const nitrogenAtom = atomById(mol, nitrogen.id);
        nitrogenAtom.el = "O";
        bondBetween(mol, carbon.id, nitrogen.id).order = 2;
        const oh = attachAtom(mol, carbon.id, "O", 1);
        return [carbon.id, nitrogen.id, oh.id];
      }
    );
    add(
      {
        name: "Reduce nitrile to primary amine",
        course: "Orgo II",
        reagents: "1) LiAlH4  2) H2O (or H2, Raney Ni)",
        note: "The nitrile carbon becomes CH2NH2.",
        priority: 1.05
      },
      (mol) => {
        bondBetween(mol, carbon.id, nitrogen.id).order = 1;
        return [carbon.id, nitrogen.id];
      }
    );
    for (const option of ALKYL_OPTIONS) {
      add(
        {
          name: `Grignard addition to nitrile (${option.name} ketone)`,
          course: "Orgo II",
          reagents: `1) ${option.grignard}  2) H3O+`,
          note: "Addition to the nitrile and imine hydrolysis give a ketone.",
          priority: 1.3
        },
        (mol) => {
          const nitrogenAtom = atomById(mol, nitrogen.id);
          nitrogenAtom.el = "O";
          bondBetween(mol, carbon.id, nitrogen.id).order = 2;
          const first = attachAlkyl(mol, carbon.id, option.carbons);
          return [carbon.id, nitrogen.id, first.id];
        }
      );
    }
    for (const alpha of neighbors(input, carbon.id)
      .map(({ atom }) => atom)
      .filter((atom) => atom.el === "C" && implicitHydrogens(input, atom) > 0)) {
      for (const option of ALKYL_OPTIONS) {
        add(
          {
            name: `Nitrile alpha-${option.name}ation`,
            course: "Orgo II",
            reagents: `1) LDA  2) ${option.halide}`,
            note: "The stabilized alpha carbanion is alkylated.",
            priority: 1.45
          },
          (mol) => {
            const first = attachAlkyl(mol, alpha.id, option.carbons);
            return [alpha.id, first.id];
          }
        );
      }
    }
  }

  // Amine and aniline transformations
  for (const nitrogen of amineSites(input)) {
    const attached = neighbors(input, nitrogen.id).map(({ atom }) => atom);
    const isAniline = attached.some((atom) => atom.aromatic);
    add(
      {
        name: isAniline ? "Acetylate aniline" : "Acetylate amine",
        course: "Orgo II",
        reagents: "acetic anhydride or acetyl chloride, pyridine",
        note: "Acylation gives the acetamide and moderates amine/aniline reactivity.",
        priority: 1.2
      },
      (mol) => {
        const first = attachGroup(mol, nitrogen.id, "COCH3");
        return [nitrogen.id, first.id];
      }
    );
    if (!isAniline && neighbors(input, nitrogen.id).length === 1) {
      for (const option of ALKYL_OPTIONS) {
        add(
          {
            name: `Amine ${option.name}ation`,
            course: "Orgo II",
            reagents: option.halide,
            note: "SN2 alkylation increases amine substitution.",
            caution: "Overalkylation to secondary/tertiary amines and ammonium salts is common.",
            priority: 1.55
          },
          (mol) => {
            const first = attachAlkyl(mol, nitrogen.id, option.carbons);
            return [nitrogen.id, first.id];
          }
        );
      }
    }
    if (isAniline && neighbors(input, nitrogen.id).length === 1) {
      const ringCarbon = attached.find((atom) => atom.aromatic);
      const diazoProducts = [
        { name: "phenol", reagents: "1) NaNO2, HCl, 0 °C  2) H2O, heat", apply: (mol) => { atomById(mol, nitrogen.id).el = "O"; return [nitrogen.id]; } },
        { name: "aryl chloride", reagents: "1) NaNO2, HCl, 0 °C  2) CuCl", apply: (mol) => { atomById(mol, nitrogen.id).el = "Cl"; return [nitrogen.id]; } },
        { name: "aryl bromide", reagents: "1) NaNO2, HBr, 0 °C  2) CuBr", apply: (mol) => { atomById(mol, nitrogen.id).el = "Br"; return [nitrogen.id]; } },
        {
          name: "benzonitrile derivative",
          reagents: "1) NaNO2, HCl, 0 °C  2) CuCN",
          apply: (mol) => {
            const atom = atomById(mol, nitrogen.id);
            atom.el = "C";
            const nitrileN = attachAtom(mol, atom.id, "N", 3);
            return [atom.id, nitrileN.id];
          }
        },
        {
          name: "aryl iodide",
          reagents: "1) NaNO2, HCl, 0 °C  2) KI",
          apply: (mol) => { atomById(mol, nitrogen.id).el = "I"; return [nitrogen.id]; }
        },
        {
          name: "arene (deamination)",
          reagents: "1) NaNO2, HCl, 0 °C  2) H3PO2",
          apply: (mol) => { removeAtom(mol, nitrogen.id); return [ringCarbon.id]; }
        }
      ];
      for (const product of diazoProducts) {
        add(
          {
            name: `Diazotization / Sandmeyer route to ${product.name}`,
            course: "Orgo II",
            reagents: product.reagents,
            note: "The amino group is converted through a diazonium salt, a versatile aryl substitution handle.",
            caution: "Keep diazonium salts cold and in solution; do not isolate dry.",
            priority: 1.05
          },
          product.apply
        );
      }
    }
  }

  // Nitro reduction
  for (const nitrogen of input.atoms.filter((atom) => atom.el === "N")) {
    const oxygens = neighbors(input, nitrogen.id).filter(({ atom }) => atom.el === "O");
    if (oxygens.length < 2) continue;
    add(
      {
        name: "Reduce nitro group to amine",
        course: "Orgo II",
        reagents: "Sn, HCl then NaOH (or H2, Pd/C; Fe, AcOH)",
        note: "Nitro reduction reveals the primary amine/aniline.",
        priority: 0.85
      },
      (mol) => {
        for (const { atom } of oxygens) removeAtom(mol, atom.id);
        const atom = atomById(mol, nitrogen.id);
        atom.charge = 0;
        return [nitrogen.id];
      }
    );
  }

  // Electrophilic aromatic substitution and side-chain oxidation
  const aromaticCarbons = input.atoms.filter((atom) => atom.aromatic && atom.el === "C");
  const openAromaticPositions = aromaticCarbons.filter(
    (atom) => neighbors(input, atom.id).length === 2
  );
  const hasStrongActivator = phenolSites(input).length || amineSites(input).some((atom) =>
    neighbors(input, atom.id).some(({ atom: other }) => other.aromatic)
  );
  for (const position of openAromaticPositions) {
    const eas = [
      {
        name: "Aromatic nitration",
        reagents: "HNO3, H2SO4",
        note: "Nitronium ion substitution installs NO2 on the ring.",
        apply: (mol) => attachGroup(mol, position.id, "NO2")
      },
      {
        name: "Aromatic bromination",
        reagents: "Br2, FeBr3",
        note: "Lewis-acid activation generates the brominating electrophile.",
        apply: (mol) => attachAtom(mol, position.id, "Br", 1)
      },
      {
        name: "Aromatic chlorination",
        reagents: "Cl2, FeCl3",
        note: "Lewis-acid activation generates the chlorinating electrophile.",
        apply: (mol) => attachAtom(mol, position.id, "Cl", 1)
      },
      {
        name: "Aromatic sulfonation",
        reagents: "SO3, H2SO4 (fuming)",
        note: "Sulfonation installs SO3H and is reversible under hot aqueous acid.",
        apply: (mol) => attachGroup(mol, position.id, "SO3H")
      }
    ];
    for (const reaction of eas) {
      add(
        {
          name: reaction.name,
          course: "Orgo II",
          reagents: reaction.reagents,
          note: reaction.note,
          caution: aromaticCarbons.length && openAromaticPositions.length < 6
            ? "Check directing effects and activation/deactivation for the actual regioisomer."
            : "",
          priority: hasStrongActivator ? 1.35 : 1.05
        },
        (mol) => {
          const first = reaction.apply(mol);
          return [position.id, first.id];
        }
      );
    }
    for (const option of ALKYL_OPTIONS) {
      add(
        {
          name: `Friedel–Crafts ${option.name}ation`,
          course: "Orgo II",
          reagents: option.carbons === 1 ? "CH3Cl, AlCl3" : "CH3CH2Cl, AlCl3",
          note: "Electrophilic aromatic substitution installs an alkyl group.",
          caution: "Polyalkylation and carbocation rearrangement are limitations; strongly deactivated rings fail.",
          priority: 1.2
        },
        (mol) => {
          const first = attachAlkyl(mol, position.id, option.carbons);
          return [position.id, first.id];
        }
      );
    }
    add(
      {
        name: "Friedel–Crafts acetylation",
        course: "Orgo II",
        reagents: "CH3COCl, AlCl3",
        note: "Acylium-ion substitution installs an acetyl group without rearrangement.",
        caution: "Strongly deactivated rings and free aniline/phenol require care.",
        priority: 1.05
      },
      (mol) => {
        const first = attachGroup(mol, position.id, "COCH3");
        return [position.id, first.id];
      }
    );
  }

  // Benzylic side chains: oxidation to benzoic acid derivatives
  for (const atom of input.atoms) {
    if (!isSaturatedCarbon(input, atom)) continue;
    const aromaticNeighbor = neighbors(input, atom.id).find(({ atom: other }) => other.aromatic);
    if (!aromaticNeighbor || implicitHydrogens(input, atom) === 0) continue;
    add(
      {
        name: "Benzylic oxidation to carboxylic acid",
        course: "Orgo II",
        reagents: "KMnO4, heat; then H3O+",
        note: "An alkylbenzene with benzylic hydrogens is oxidized to the benzoic acid derivative.",
        caution: "The entire side chain is cleaved to CO2H.",
        priority: 1
      },
      (mol) => {
        const sideChain = componentIds(mol, atom.id, [aromaticNeighbor.atom.id, atom.id]);
        mol.atoms = mol.atoms.filter((item) => !sideChain.has(item.id));
        mol.bonds = mol.bonds.filter((bond) => !sideChain.has(bond.a) && !sideChain.has(bond.b));
        const first = attachGroup(mol, aromaticNeighbor.atom.id, "CO2H");
        return [aromaticNeighbor.atom.id, first.id];
      }
    );
  }

  // Conjugate addition to enones
  for (const bond of alkeneBonds(input)) {
    const a = atomById(input, bond.a);
    const b = atomById(input, bond.b);
    const alpha = [a, b].find((atom) =>
      neighbors(input, atom.id).some(({ atom: other }) => isCarbonylCarbon(input, other))
    );
    if (!alpha) continue;
    const beta = alpha.id === a.id ? b : a;
    for (const option of ALKYL_OPTIONS) {
      add(
        {
          name: `Conjugate (Michael) addition of ${option.name} group`,
          course: "Orgo II",
          reagents: option.cuprate,
          note: "Organocuprates favor 1,4-addition to enones rather than direct carbonyl addition.",
          priority: 1.35
        },
        (mol) => {
          bondBetween(mol, a.id, b.id).order = 1;
          const first = attachAlkyl(mol, beta.id, option.carbons);
          return [beta.id, first.id];
        }
      );
    }
  }

  // Beta-keto acid decarboxylation
  for (const { carbon, kind } of carbonylSites(input)) {
    if (kind !== "carboxylic acid") continue;
    const alpha = neighbors(input, carbon.id)
      .map(({ atom }) => atom)
      .find(
        (atom) =>
          atom.el === "C" &&
          neighbors(input, atom.id).some(
            ({ atom: other }) => other.id !== carbon.id && isCarbonylCarbon(input, other)
          )
      );
    if (!alpha) continue;
    add(
      {
        name: "Beta-keto acid decarboxylation",
        course: "Orgo II",
        reagents: "heat",
        note: "Loss of CO2 through a cyclic transition state gives the ketone after tautomerization.",
        priority: 1.3
      },
      (mol) => {
        removeSubtreeBeyond(mol, alpha.id, carbon.id);
        return [alpha.id];
      }
    );
  }

  return results.sort((x, y) => x.priority - y.priority);
}

export const REACTION_LIBRARY = [
  { course: "Orgo I", topic: "Alkenes", reactions: ["Hydrogenation", "Markovnikov HX/hydration", "Hydroboration–oxidation", "Halogenation", "Halohydrin formation", "Epoxidation", "Dihydroxylation", "Ozonolysis", "Cyclopropanation"] },
  { course: "Orgo I", topic: "Alkynes", reactions: ["Lindlar semihydrogenation", "Acetylide alkylation", "Hg-catalyzed hydration", "Hydroboration to aldehyde"] },
  { course: "Orgo I", topic: "Substitution & elimination", reactions: ["SN1/SN2 hydrolysis", "Williamson ether synthesis", "Nitrile homologation", "E2 elimination", "Gabriel/azide amine routes"] },
  { course: "Orgo I", topic: "Alcohols, ethers & epoxides", reactions: ["SOCl2/PBr3 activation", "PCC oxidation", "Dehydration", "Ether cleavage", "Epoxide opening", "Grignard carboxylation"] },
  { course: "Orgo II", topic: "Aldehydes & ketones", reactions: ["NaBH4 reduction", "Grignard addition", "Wittig olefination", "Cyanohydrin formation", "Acetal protection", "Alpha halogenation/alkylation", "Haloform reaction", "Baeyer–Villiger oxidation"] },
  { course: "Orgo II", topic: "Carboxylic derivatives", reactions: ["Fischer esterification", "Acid chloride formation", "Ester/amide/nitrile hydrolysis", "LiAlH4 reductions", "Gilman ketone synthesis", "Hofmann rearrangement"] },
  { course: "Orgo II", topic: "Aromatic chemistry", reactions: ["Nitration", "Halogenation", "Sulfonation", "Friedel–Crafts alkylation/acylation", "Benzylic bromination/oxidation", "Nitro reduction", "Diazotization/Sandmeyer", "Kolbe–Schmitt", "Reimer–Tiemann"] },
  { course: "Orgo II", topic: "Enolates & conjugate addition", reactions: ["LDA alpha-alkylation", "Nitrile alpha-alkylation", "Michael addition", "Beta-keto acid decarboxylation"] }
];

class MinHeap {
  constructor() {
    this.items = [];
  }
  get size() {
    return this.items.length;
  }
  push(item) {
    this.items.push(item);
    let index = this.items.length - 1;
    while (index > 0) {
      const parent = Math.floor((index - 1) / 2);
      if (this.items[parent].score <= this.items[index].score) break;
      [this.items[parent], this.items[index]] = [this.items[index], this.items[parent]];
      index = parent;
    }
  }
  pop() {
    const top = this.items[0];
    const last = this.items.pop();
    if (this.items.length) {
      this.items[0] = last;
      let index = 0;
      while (true) {
        const left = index * 2 + 1;
        const right = left + 1;
        let smallest = index;
        if (left < this.items.length && this.items[left].score < this.items[smallest].score) smallest = left;
        if (right < this.items.length && this.items[right].score < this.items[smallest].score) smallest = right;
        if (smallest === index) break;
        [this.items[smallest], this.items[index]] = [this.items[index], this.items[smallest]];
        index = smallest;
      }
    }
    return top;
  }
}

export function findSynthesisRoutes(start, target, options = {}) {
  const maxDepth = options.maxDepth ?? 6;
  const maxExpansions = options.maxExpansions ?? 3500;
  const maxRoutes = options.maxRoutes ?? 3;
  const started = performance.now();
  const routes = [];
  const routeKeys = new Set();
  const heap = new MinHeap();
  const bestDepth = new Map();
  let expansions = 0;
  let closest = null;
  const deadline = started + (options.timeLimitMs ?? 7000);
  let alternativeDeadline = Infinity;
  let alternativeExpansionLimit = Infinity;

  const initial = {
    molecule: cloneMolecule(start),
    steps: [],
    depth: 0,
    score: moleculeSimilarity(start, target)
  };
  heap.push(initial);
  bestDepth.set(canonicalKey(start), 0);
  closest = initial;

  while (heap.size && expansions < maxExpansions && routes.length < maxRoutes) {
    if (performance.now() > deadline) break;
    if (routes.length && (performance.now() > alternativeDeadline || expansions > alternativeExpansionLimit)) break;
    const node = heap.pop();
    if (routes.length && node.depth > routes[0].length + 1) break;
    const similarity = moleculeSimilarity(node.molecule, target);
    if (!closest || similarity < moleculeSimilarity(closest.molecule, target)) closest = node;

    if (isIsomorphic(node.molecule, target)) {
      const key = node.steps.map((step) => step.name).join(">");
      if (!routeKeys.has(key)) {
        routeKeys.add(key);
        routes.push(node.steps);
        if (routes.length === 1 && maxRoutes > 1) {
          alternativeDeadline = Math.min(deadline, performance.now() + (options.alternativeTimeMs ?? 900));
          alternativeExpansionLimit = expansions + (options.alternativeExpansions ?? 350);
        }
      }
      continue;
    }
    if (node.depth >= maxDepth) continue;
    expansions += 1;

    const transformations = generateTransformations(node.molecule)
      .map((step) => ({
        step,
        similarity: moleculeSimilarity(step.molecule, target)
      }))
      .sort((a, b) => a.similarity + a.step.priority * 0.35 - (b.similarity + b.step.priority * 0.35))
      .slice(0, options.branchingLimit ?? 42);

    for (const { step, similarity: nextSimilarity } of transformations) {
      const depth = node.depth + 1;
      const key = canonicalKey(step.molecule);
      const knownDepth = bestDepth.get(key);
      if (knownDepth !== undefined && knownDepth < depth) continue;
      if (knownDepth === undefined || depth < knownDepth) bestDepth.set(key, depth);
      heap.push({
        molecule: step.molecule,
        steps: [...node.steps, step],
        depth,
        score: depth * 2.15 + nextSimilarity + step.priority * 0.22
      });
    }
  }

  routes.sort((a, b) => a.length - b.length);
  return {
    routes,
    expansions,
    elapsedMs: Math.round(performance.now() - started),
    closest: closest
      ? {
          molecule: closest.molecule,
          steps: closest.steps,
          similarity: moleculeSimilarity(closest.molecule, target)
        }
      : null,
    exhausted: heap.size === 0,
    maxDepth
  };
}

export function describeDifference(start, target) {
  const startCounts = formulaCounts(start);
  const targetCounts = formulaCounts(target);
  const elements = [...new Set([...Object.keys(startCounts), ...Object.keys(targetCounts)])]
    .filter((el) => el !== "H")
    .sort();
  const formulaChanges = elements
    .map((el) => ({ el, delta: (targetCounts[el] ?? 0) - (startCounts[el] ?? 0) }))
    .filter(({ delta }) => delta !== 0);
  const startGroups = new Set(detectFunctionalGroups(start));
  const targetGroups = new Set(detectFunctionalGroups(target));
  return {
    formulaChanges,
    gainedGroups: [...targetGroups].filter((group) => !startGroups.has(group)),
    lostGroups: [...startGroups].filter((group) => !targetGroups.has(group)),
    carbonDelta: (targetCounts.C ?? 0) - (startCounts.C ?? 0)
  };
}
