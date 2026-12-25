# OrgoPath Studio

**Draw the start. Draw the target. Find the path.**

OrgoPath Studio is a desktop-first organic synthesis designer built by Charles Woehr. It combines a simple click-and-drag structure editor with a transparent Orgo I/II reaction-path planner.

**Live demo:** https://charlespwoehr.github.io/organic-synthesis-designer/

## What it does

- Draw starting and target compounds on two large side-by-side canvases — no side panels, one toolbar.
- Atoms snap to the corners of a hexagonal background grid. Click a + handle around an atom (or click in a direction) to add the next atom and keep clicking to grow the chain; dragging previews and adds one atom only, never a whole chain by accident.
- Pick an element (or press C/O/N/S/P/F/I/B/L) and click an atom to replace it; click a bond to cycle its order; stamp rings and attach common functional groups; right-click to delete. Terminal groups are inferred in the drawing: an oxygen on a carbon reads –OH, an amine reads –NH₂, a carbonyl oxygen stays O.
- Load 40+ preset compounds from the dropdown under either canvas, or copy the starting compound to the target and edit what changes.
- See formula, molecular weight, degrees of unsaturation, detected functional groups, and valence warnings update live.
- Search for a synthesis route using only named Orgo I and Orgo II transformations.
- Inspect each intermediate with reagents, course level, rationale, and selectivity cautions.
- Compare up to three routes, copy a text summary, or download route JSON.

## How the planner works

Molecules are represented as graphs: atoms are nodes and bonds carry order/aromaticity. The planner:

1. Detects functional groups and reactive sites.
2. Generates products from explicit undergraduate reaction rules.
3. Uses best-first search guided by formula, carbon count, functional groups, bond orders, and graph similarity.
4. Accepts a route only when the final intermediate is graph-isomorphic to the target.
5. Returns the named reaction, reagents, rationale, and cautions for every step.

The implemented library covers alkene/alkyne additions, substitution and elimination, alcohols/ethers/epoxides, Grignard and Gilman chemistry, carbonyl additions, Wittig olefination, carboxylic-acid derivatives, enolate alpha-functionalization, Michael addition, electrophilic aromatic substitution, benzylic chemistry, nitro reduction, and diazonium/Sandmeyer routes.

## Run locally

No build step or dependencies are required.

```bash
python3 -m http.server 8000 --directory docs
```

Then open `http://localhost:8000`.

Run the chemistry tests with Node.js:

```bash
node --test tests/chemistry.test.mjs
```

## Project structure

```text
docs/
  index.html      Application shell
  styles.css      Responsive single-column interface
  app.js          Structure editor, presets, route rendering
  chemistry.js    Molecular graph, reaction rules, route search
tests/
  chemistry.test.mjs
```

## Current limitations

- Stereochemistry (wedge/dash, E/Z, R/S) is not encoded yet.
- Carbon-building steps focus on common methyl/ethyl homologation and addition patterns.
- Regioselectivity is explained with cautions, but directing effects are not a full predictive model.
- The planner is for learning and synthesis design, not a substitute for a checked experimental procedure, hazard assessment, or institutional safety review.

## Author

Charles Woehr — Penn State Chemical Engineering  
Portfolio: https://charlespwoehr.github.io/  
LinkedIn: https://www.linkedin.com/in/charleswoehr

## License

MIT
