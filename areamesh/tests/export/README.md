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

Areas PySees rejects itself (a missing node, fewer than three corners, not an `ElasticMembranePlateSection`) are not
passed to the mesher, and their problems are not in the expected output.
