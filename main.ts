// rubiks-cube-solver entry: multi-variant two-phase search.
//
// Reads scrambled cubes from an input directory and writes a move-sequence
// solution for each one. Uses Herbert Kociemba's two-phase algorithm (see
// twophase.mjs), wrapped in a driver that runs the solver on several
// equivalent views of the same cube and keeps the shortest answer.
//
// Determinism: the program is fully deterministic. Every search is bounded
// only by a fixed count of search nodes — no clocks, no randomness, no
// worker races — so repeated runs on the same input produce byte-identical
// output.
//
// Runtime contract: Node 22. Reads cube.txt per subdirectory of
// MAKEFUN_INPUT_DIR; writes solution.txt per cube under
// MAKEFUN_OUTPUT_DIR.
//
// The driver (solveCube) works in three stages:
//
//   1. Fallback. The plain two-phase solver runs on the cube as given,
//      taking the first solution within 22 moves. Two-phase always solves
//      a legal cube within that bound (phase 1 reaches the oriented-edge,
//      U/D-slice-corner subgroup; phase 2 solves inside it), so this pass
//      alone yields a valid answer of at most 22 moves.
//
//   2. Improvement over variants. Which face plays the role of "U" sets
//      the phase-2 axis, and different axes often yield shorter solutions;
//      the inverse cube likewise explores a different region of the search
//      tree. So the solver re-runs on several variants — the cube as
//      given, whole-cube reorientations (front face fixed by rule), and
//      the inverse of each — each asked only for solutions strictly
//      shorter than the best so far (maxLength = best.length - 1,
//      first:false) and capped by a per-variant node budget from
//      VARIANT_NODE_BUDGETS. Variant solutions are translated back to the
//      original frame before comparison. The loop stops early once a
//      solution reaches TARGET_LENGTH moves.
//
//   3. Shortest wins. The fallback guarantees an answer; variants only
//      ever replace it with a shorter one.
//
// All variant transforms (reorientation permutations and the inverse-cube
// mapping) are verified in selfcheck.mjs.
import { mkdirSync, readdirSync, readFileSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { Cube, moveName } from './cube.mjs';
import { initTables, solve } from './twophase.mjs';

// ---- tunables (experiment log: rubiks-work/experiments.log) ----
const FALLBACK_MAX_LENGTH = 22;
const VARIANT_NODE_BUDGETS = [6000000, 6000000, 6000000, 6000000, 18000000, 18000000];
const ROT_AXES = ['R', 'F']; // which original face becomes U in the variant (identity handled separately)
const TARGET_LENGTH = 17; // stop improving once a solution this short is found

// ---- facelet geometry: position + normal for each of the 54 facelets ----
// Faces in Kociemba order U,R,F,D,L,B; index = 9*face + 3*row + col.
const FACE_NORMALS = {
  U: [0, 1, 0], R: [1, 0, 0], F: [0, 0, 1], D: [0, -1, 0], L: [-1, 0, 0], B: [0, 0, -1],
};
// Per face: position = normal + (row-1)*rowDir + (col-1)*colDir.
const FACE_FRAME = {
  U: { row: [0, 0, 1], col: [1, 0, 0] },
  D: { row: [0, 0, -1], col: [1, 0, 0] },
  F: { row: [0, -1, 0], col: [1, 0, 0] },
  B: { row: [0, -1, 0], col: [-1, 0, 0] },
  R: { row: [0, -1, 0], col: [0, 0, -1] },
  L: { row: [0, -1, 0], col: [0, 0, 1] },
};
const FACES = 'URFDLB';
const FACELET_GEO = []; // per index: {pos:[x,y,z], normal:[x,y,z]}
for (const face of FACES) {
  const n = FACE_NORMALS[face];
  const { row, col } = FACE_FRAME[face];
  for (let r = 0; r < 3; r++) for (let c = 0; c < 3; c++) {
    FACELET_GEO.push({
      pos: [n[0] + (r - 1) * row[0] + (c - 1) * col[0],
            n[1] + (r - 1) * row[1] + (c - 1) * col[1],
            n[2] + (r - 1) * row[2] + (c - 1) * col[2]],
      normal: n,
    });
  }
}
const geoKey = (pos, normal) => pos.join(',') + '|' + normal.join(',');
const GEO_INDEX = new Map(FACELET_GEO.map((g, i) => [geoKey(g.pos, g.normal), i]));
const faceOfNormal = (n) => [...FACES].find((f) => FACE_NORMALS[f].join(',') === n.join(','));

// A rotation is a 3x3 signed permutation matrix (array of 3 rows).
function rotationMatrix(newU, newF) {
  // Columns are the images of the x, y, z axes. y axis -> normal of newU,
  // z axis -> normal of newF, x axis = y cross z... use basis: image of basis
  // vectors e_x, e_y, e_z as rows of the transform applied to column vectors:
  // R * e_y = normal(newU), R * e_z = normal(newF), R * e_x = R*e_y x R*e_z.
  const y = FACE_NORMALS[newU];
  const z = FACE_NORMALS[newF];
  const x = [y[1] * z[2] - y[2] * z[1], y[2] * z[0] - y[0] * z[2], y[0] * z[1] - y[1] * z[0]];
  // Matrix with columns x, y, z:
  return [
    [x[0], y[0], z[0]],
    [x[1], y[1], z[1]],
    [x[2], y[2], z[2]],
  ];
}
const applyMat = (M, v) => [
  M[0][0] * v[0] + M[0][1] * v[1] + M[0][2] * v[2],
  M[1][0] * v[0] + M[1][1] * v[1] + M[1][2] * v[2],
  M[2][0] * v[0] + M[2][1] * v[1] + M[2][2] * v[2],
];

// Build the facelet-string transform for rotation M: the rotated view of the
// cube, with colours relabelled so the centres read U,R,F,D,L,B again.
// Returns {perm, label}: out[perm[i]] = label[in[i]] plus the face map for moves.
function rotationTransform(M) {
  const perm = new Array(54);
  const label = {};
  for (const f of FACES) label[f] = faceOfNormal(applyMat(M, FACE_NORMALS[f]));
  for (let i = 0; i < 54; i++) {
    const g = FACELET_GEO[i];
    perm[i] = GEO_INDEX.get(geoKey(applyMat(M, g.pos), applyMat(M, g.normal)));
  }
  return { perm, label };
}
function applyTransform(s, t) {
  const out = new Array(54);
  for (let i = 0; i < 54; i++) out[t.perm[i]] = t.label[s[i]];
  return out.join('');
}
// Move in the rotated frame -> move in the original frame: a turn of the face
// whose rotated-frame name is f' is a turn of the original face that the
// rotation carried onto f'. label maps original face -> rotated name, so the
// inverse label maps back. Power is unchanged (proper rotation).
function unmapMoves(moves, t) {
  const invLabel = {};
  for (const f of FACES) invLabel[t.label[f]] = f;
  return moves.map((m) => {
    const face = FACES[(m / 3) | 0];
    const orig = invLabel[face];
    return FACES.indexOf(orig) * 3 + (m % 3);
  });
}

// ---- inverse cube ----
function invertCube(cube) {
  const inv = new Cube();
  for (let i = 0; i < 8; i++) {
    inv.cp[cube.cp[i]] = i;
    inv.co[cube.cp[i]] = (3 - cube.co[i]) % 3;
  }
  for (let i = 0; i < 12; i++) {
    inv.ep[cube.ep[i]] = i;
    inv.eo[cube.ep[i]] = cube.eo[i];
  }
  return inv;
}
const invertMove = (m) => ((m / 3) | 0) * 3 + (m % 3 === 1 ? 1 : 2 - (m % 3));
const invertSolution = (moves) => moves.slice().reverse().map(invertMove);

// ---- variant set ----
// For each axis choice, pick a front face perpendicular to it (fixed rule).
const FRONT_FOR = { U: 'F', R: 'U', F: 'U' };
const TRANSFORMS = ROT_AXES.map((axis) => rotationTransform(rotationMatrix(axis, FRONT_FOR[axis])));

function solveCube(cube, facelets) {
  let best = null;
  const consider = (moves) => {
    if (moves && (!best || moves.length < best.length)) best = moves;
  };
  // 1) guaranteed fallback, exactly the house baseline's search
  const fb = solve(cube, { maxLength: FALLBACK_MAX_LENGTH, first: true });
  consider(fb.moves);
  if (!best) return null;
  // 2) improvement variants (identity first, then rotations, each also inverted)
  const variants = [{ cube, map: (mv) => mv }];
  for (const t of TRANSFORMS) {
    const rc = Cube.fromFacelets(applyTransform(facelets, t));
    if (rc) variants.push({ cube: rc, map: (mv) => unmapMoves(mv, t) });
  }
  const all = [];
  for (const v of variants) {
    all.push(v);
    const inv = invertCube(v.cube);
    all.push({ cube: inv, map: (mv) => v.map(invertSolution(mv)) });
  }
  let vi = 0;
  for (const v of all) {
    if (best.length <= TARGET_LENGTH) break;
    const budget = VARIANT_NODE_BUDGETS[Math.min(vi++, VARIANT_NODE_BUDGETS.length - 1)];
    const r = solve(v.cube, { maxLength: best.length - 1, nodes: budget, first: false });
    if (r.moves) consider(v.map(r.moves));
  }
  return best;
}

// ---- main ----
const I = process.env.MAKEFUN_INPUT_DIR ?? '/input';
const O = process.env.MAKEFUN_OUTPUT_DIR ?? '/output';
initTables();
for (const id of readdirSync(I).sort()) {
  const facelets = readFileSync(join(I, id, 'cube.txt'), 'utf8').trim();
  const cube = Cube.fromFacelets(facelets);
  if (cube === null) throw new Error(`${id}/cube.txt names no cube`);
  const moves = solveCube(cube, facelets);
  mkdirSync(join(O, id), { recursive: true });
  writeFileSync(join(O, id, 'solution.txt'), (moves ?? []).map(moveName).join(' ') + '\n');
}
