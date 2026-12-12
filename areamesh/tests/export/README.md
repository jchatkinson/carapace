# Exporting the parity fixtures from PySees

The fixtures in `../fixtures/` are `withAutoMesh` calls recorded from PySees (`3e18bbb`, 2026-12-10): the input as
an `AreaMeshInput` and the TypeScript result in indices. To record them again (for example after a deliberate change
to PySees' `autoMesh.ts`, before phase 2 deletes it):

1. Copy `areaMeshFixtures.ts` and `areaMeshExtra.test.ts` into PySees' `src/app/lib/`.
2. In `autoMesh.ts`, import `dumpAreaMesh` from `./areaMeshFixtures` and call
   `if (process.env.AREAMESH_DUMP) dumpAreaMesh(model, frames, areas)` in `withAutoMesh` after `out` is built.
3. Run `AREAMESH_DUMP=<dir> npx vitest run` in PySees. Each file is `<test file>--<test name>--<hash>.json`; copies
   of one call made by several tests share the hash, so keep one per hash.
4. Remove the two files and the hook from PySees.

PySees now calls `meshAreas` instead (phase 2), so re-recording these needs the TypeScript from PySees' history
(`src/app/lib/autoMesh.ts` before the switch).

## Shell subdivision (`subdivide_shells`)

`../shell_fixtures/` are `meshShells` calls (Edit › Mesh shells) recorded from PySees (2026-12-11; `meshShells.ts` as
of `3e18bbb`): its test suite plus `shellMeshExtra.test.ts` here. To record them again:

1. Copy `shellMeshFixtures.ts` and `shellMeshExtra.test.ts` into PySees' `src/app/lib/editor/`.
2. In `meshShells.ts`, import `dumpShellMesh` from `./shellMeshFixtures` and, at the end, build the result as `res`,
   call `if (process.env.SHELLMESH_DUMP) dumpShellMesh(model, elementIds, opt, res)` and return `res`.
3. Run `SHELLMESH_DUMP=<dir> npx vitest run src/app/lib/editor` in PySees; keep one file per hash.
4. Remove the two files and the hook from PySees.

Areas PySees rejects itself (a missing node, fewer than three corners, not an `ElasticMembranePlateSection`) are not
passed to the mesher, and their problems are not in the expected output.
