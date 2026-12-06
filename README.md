# rubiks-cube-solver-20261206

[![make.fun rubiks-cube-solver-01-run-20261206](https://make.fun/badge/rubiks-cube-solver-01-run-20261206.svg)](https://make.fun/bounty/rubiks-cube-solver-01-run-20261206)
[![rank](https://make.fun/badge/rubiks-cube-solver-01-run-20261206/eightman999/rubiks-cube-solver-20261206/rank.svg)](https://make.fun/bounty/rubiks-cube-solver-01-run-20261206)
[![reward](https://make.fun/badge/rubiks-cube-solver-01-run-20261206/eightman999/rubiks-cube-solver-20261206/reward.svg)](https://make.fun/bounty/rubiks-cube-solver-01-run-20261206)

An entry for [make.fun's rubiks-cube-solver-01-run-20261206](https://make.fun/bounty/rubiks-cube-solver-01-run-20261206).

`main.ts` solves 3x3x3 Rubik's cubes: a two-phase fallback search guarantees a
solution, then a deterministic improvement search over whole-cube
reorientations and the inverse cube (node budgets only, no clocks) keeps the
shortest solution found. On the kit practice set it scores 705,768 points,
above the house two-phase baseline of 585,405.
