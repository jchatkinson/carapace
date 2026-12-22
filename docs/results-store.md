# Results store (store version 1)

What a run writes for a frontend to read back by step, by column and by stage summary. Every host writes the same format:

- native runs write it to a directory: `carapace run --store <dir>` (`DirSink`);
- the wasm session writes it through a JS sink (`attachStore`; in PySees, OPFS sync access handles);
- tests write it to memory (`MemorySink`).

Code: `input/src/store/`. The writer (`StoreWriter`) takes each `Session::advance` outcome and hands byte ranges to a `StoreSink`; it does no
I/O of its own. Readers: `StoreReader` (Rust, any `StoreSource`) and PySees' `lib/resultsStore/reader.ts`.

All integers and floats are little-endian. Values are f32 (default) or f64 (`precision`). Pseudo-time and summaries are always f64.

## Files

| File | Written | Content |
|---|---|---|
| `manifest.json` | replaced at each checkpoint and at the end | layout, channels, stages, summary entries, counts, status |
| `steps.dat` | appended, one record per engine sample | 32-byte step records |
| `frames.dat` / `frames.idx` | appended per chunk | row chunks (`samples × columns`, row-major) and their index |
| `tiles.dat` / `tiles.idx` | appended per tile group | column tiles (`columns × samples`, column-major, 64 columns) and their index |
| `summary.dat` | one block per stage, rewritten while the stage runs | per-column initial, last, min, max, argmin, argmax |
| `modal.json` | at the end | modal stages' frequencies, mass ratios, participation and mode shapes (a stage with `shapesFrom` shares the shapes of the stage with that `stageIndex`) |
| `attempts.jsonl` | appended per failed attempt | one JSON object per line: `AttemptDetail` plus `stage` (`input-format.md`); absent on a clean run |
| `events.jsonl` | appended per transient step, `high` only | one JSON object per line: `StepEventDetail` plus `stage` |

A sink receives files by number: their position in the table above (`StoreFile::ALL`, wasm `storeFiles()`).

### `manifest.json`

```
format "carapace-results", storeVersion 1, schemaVersion, engineVersion, ndm, inputHash, precision "f32"|"f64", codec "raw",
columns C, chunkSamples, tileSamples, tileColumns 64,
channels: [{ recorder, kind, column, width, rows?, points?, components? }],   // a recorder's values are columns column..column+width
stages:   [{ index, id, kind, plannedSteps, recordEvery }],
summaries: [{ stage, block, complete }],                                      // block = index into summary.dat
engineSamples, recordedSamples, status "running"|"complete"|"failed"|"cancelled", error?, modal,
diagnostics? "normal"|"high",
convergence?: [{ stage, recoveredSteps, failedAttempts, deepestHalving, verdicts: [5],   // by verdict code 1..5
                 algorithms: [{ algorithm, attempts, converged, secondsConverged, secondsFailed }] }],
installState?: [{ node, stage, partner? }],                                    // modelOutput().installState
warnings?: [{ kind, message, nodes, elements, materials }]                     // modelOutput().warnings (pre-flight)
```

`convergence` has an entry per transient stage that made attempts: its recovery totals and, per algorithm, what it cost in
seconds converged and seconds failed (which fallback earns its keep). The two `.jsonl` files and these fields are optional:
a reader that doesn't know them ignores them, and a store without them reads as before (no `storeVersion` change).

Readers refuse a `storeVersion` they don't know. A reader may see a manifest while it is being replaced: retry a parse failure.

### `steps.dat` (32 bytes per engine sample)

`u32 stage, u32 flags, f64 time, i32 recorded, u16 iterations, u16 factorizations, u16 retries, u16 recoveryDetail, f32 elapsed`

- flags: 1 = recorded (it has a row), 2 = cutback (a `loadControlCutbacks` halving, or a transient step that
  `recovery` took; `retries` counts the failed attempts), 4 = initial (`recordInitial`'s sample before the stage's first step);
  bits 8–10 = the verdict on the step's last failed attempt (1 diverging, 2 oscillating, 3 stalling, 4 slow, 5 singular;
  0 when none failed); bit 11 (2048) = carried: the step went on in the previous step's pieces;
- `recorded` is the row index in frames/tiles, −1 when the sample was not kept;
- `recoveryDetail` (a step `recovery` took, else 0): bits 0–4 the deepest halving, 5–9 the halving it ended at (the piece
  size carried into the next step), 10–15 the ladder rung of the attempt that converged last;
- `elapsed` is the run's seconds when the step finished (with a host clock, each step's own finish time, so differences between
  consecutive records are step costs; without one, the finish time of the `advance()` call that took it).

Every engine sample has a step record, so convergence and timing histories are complete whatever the recording interval.

### Recording interval

A stage's `recordEvery` n keeps every nth sample's row, and always its first and last. The last sample of a stage is held until the stage
closes, so it is never dropped. Summaries are taken over every engine sample, kept or not.

### `frames.idx` / `tiles.idx` (32 bytes per record)

- frames: `u32 firstSample, u32 count, u32 stage, u32 crc, u64 offset, u64 length`. A chunk never spans two stages.
- tiles: `u32 firstColumn, u32 columns, u32 firstSample, u32 count, u64 offset, u32 length, u32 crc`. Tiles are written when the buffered rows
  reach `tileSamples` (at most 16 384) or a stage closes.

`firstSample` and `count` count recorded rows. CRC is CRC-32 (IEEE) of the bytes the record points at.

### `summary.dat`

One block per summary entry, `16 + 6 × 8 × C` bytes:

- a header: `u32 stage, u32 complete, u32 samples, u32 firstSample`;
- six f64 arrays of length C, in order: initial, last, min, max, argmin, argmax. argmin/argmax are engine sample numbers.

While the stage runs, the block is rewritten at each checkpoint with `complete` 0.

## Writing and reading while running

The writer buffers rows (64 MB by default) and writes a chunk every 8 MB. A host calls `checkpoint` every few seconds: it writes the
pending chunk, the running summary and the manifest, then flushes. A reader then sees every sample up to `recordedSamples`. `finish(status,
error)` closes the last stage, writes `modal.json` and the final manifest.

The manifest is written last at each checkpoint, so everything it counts is already on disk.

## CLI

```
carapace run model.json --store <dir> [--precision f32|f64] [--record-every n] [--input-hash h]
carapace store info <dir>
```

`--input-hash` defaults to the SHA-256 of the model file's bytes. PySees records the same hash for the JSON it exports (File › Export input),
so it can open such a store with the current model's layout (Results › Runs › Open results folder).

## Progress

A progress record (`store::ProgressRecord`, `ProgressTracker`): native `run --progress` prints one JSON line on stderr at most
every 250 ms and at each stage end; the wasm session returns one from `progress()` (call it as often as the display refreshes).

```
{ stageIndex, stageId, kind, stageCount, stageStep, stepsPlanned, pseudoTime, steps,
  iterations: { last, mean, max }, factorizations, cutbacks, elapsed, stepsPerSecond, done, recordedSamples, storeBytes,
  inStep?, recovered, lastFailure?: { stageId, stageStep, time, verdict?, failedAttempts, deepestHalving },
  worst?: { stageId, stageStep, time, seconds }, pieceHalvings }
```

`inStep` is the transient step under way between the attempts of its recovery (`StepOutcome.inStep`), so the record moves
during a long step; `recovered` counts the steps recovery took, `lastFailure` is the last step with a failed attempt,
`worst` the costliest step so far and `pieceHalvings` the recovery piece size being carried.

`iterations.mean/max`, `factorizations`, `cutbacks` and `stepsPerSecond` cover the steps since the previous record. Static and
transient stages report iterations and factorizations (`StepOutcome.stepDiagnostics`, also written to `steps.dat`); `stepsPlanned` is
0 for a stage that doesn't plan steps (modal).
