export function loadCarapace(dir?: URL): Promise<typeof import("../pkg/carapace_wasm.js")>;
export interface UnpackedRecorderBatch { recorderIndex: number; stageIndex: number; firstSample: number; samples: [number, number][] }
export function recorderBatches(outcome: { recorderSamples: import("../pkg/carapace_wasm.js").RecorderSamples }): UnpackedRecorderBatch[];
