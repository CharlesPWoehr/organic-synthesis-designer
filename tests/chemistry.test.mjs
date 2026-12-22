import test from "node:test";
import assert from "node:assert/strict";
import {
  EXAMPLE_ROUTES,
  PRESETS,
  detectFunctionalGroups,
  findSynthesisRoutes,
  formulaString,
  generateTransformations,
  isIsomorphic,
  presetById,
  valenceIssues
} from "../docs/chemistry.js";

test("all presets are connected and valence-valid", () => {
  for (const preset of PRESETS) {
    const molecule = preset.build();
    assert.deepEqual(valenceIssues(molecule), [], preset.name);
    assert.ok(formulaString(molecule).length > 0, preset.name);
  }
});

test("functional-group detection recognizes representative compounds", () => {
  assert.ok(detectFunctionalGroups(presetById("butan-1-ol")).includes("alcohol"));
  assert.ok(detectFunctionalGroups(presetById("butanoic-acid")).includes("carboxylic acid"));
  assert.ok(detectFunctionalGroups(presetById("benzene")).includes("arene"));
  assert.ok(detectFunctionalGroups(presetById("aniline")).includes("aniline"));
  assert.ok(detectFunctionalGroups(presetById("ethyl-acetate")).includes("ester"));
});

test("every featured example reaches the exact target graph", () => {
  for (const example of EXAMPLE_ROUTES) {
    const start = presetById(example.start);
    const target = presetById(example.target);
    const result = findSynthesisRoutes(start, target, { maxDepth: 6, maxRoutes: 1 });
    assert.equal(result.routes.length, 1, example.title);
    const final = result.routes[0].at(-1)?.molecule ?? start;
    assert.ok(isIsomorphic(final, target), example.title);
    for (const step of result.routes[0]) {
      assert.match(step.course, /^Orgo (I|II)$/);
      assert.ok(step.reagents.length > 0);
      assert.ok(step.note.length > 0);
    }
  }
});

test("planner can build a longer aromatic route", () => {
  const result = findSynthesisRoutes(presetById("benzene"), presetById("benzoic-acid"), {
    maxDepth: 6,
    maxRoutes: 1
  });
  assert.equal(result.routes.length, 1);
  assert.ok(result.routes[0].length <= 4);
});

test("transformation generator exposes a broad Orgo I/II library", () => {
  const names = new Set();
  for (const preset of PRESETS) {
    for (const step of generateTransformations(preset.build())) names.add(step.name);
  }
  assert.ok(names.size >= 55, `only found ${names.size} named transformations`);
});
